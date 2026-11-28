use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::Arc;

use anyhow::{bail, Context};
use clap::{Args, ValueEnum};
use indicatif::MultiProgress;
use itertools::Itertools;
use log::{debug, error, info};
use rayon::prelude::*;
use rustc_hash::FxHashMap;

use modkit_logging::init_logging;

use crate::command_utils::parse_per_mod_thresholds;
use crate::entropy::writers::{EntropyWriter, RegionsWriter, WindowsWriter};
use crate::entropy::{
    process_entropy_window, CallEncoding, PoolingPrecision, SlidingWindows,
};
use crate::mod_base_code::DnaBase;
use crate::monoid::Moniod;
use crate::motifs::motif_bed::RegexMotif;
use crate::reads_sampler::sampling_schedule::{
    IdxStats, ReferenceSequencesLookup,
};
use crate::threshold_mod_caller::MultipleThresholdModCaller;
use crate::thresholds::{
    calculate_threshold_with_fallback, get_modbase_probs_from_bam,
    log_calculated_thresholds,
};
use crate::util::{
    format_errors_table, get_master_progress_bar, get_ticker, MutOpMax,
};

#[derive(Clone, Copy, PartialEq, Eq, ValueEnum)]
enum EntropyMode {
    /// Use the original Modkit modification calls.
    Standard,
    /// Group 5hmC with canonical C.
    #[value(name = "5mc")]
    FiveMc,
    /// Group 5mC and 5hmC together.
    Combined,
    /// Write all three encodings to an output directory.
    All,
}

impl EntropyMode {
    fn encodings(self) -> &'static [CallEncoding] {
        use CallEncoding::{Combined, FiveMc, Standard};
        match self {
            Self::Standard => &[Standard],
            Self::FiveMc => &[FiveMc],
            Self::Combined => &[Combined],
            Self::All => &[Standard, FiveMc, Combined],
        }
    }
}

#[derive(Args)]
#[command(arg_required_else_help = true)]
pub struct MethylationEntropy {
    /// Input mod-BAM, may be repeated multiple times to calculate entropy
    /// across all input mod-BAMs.
    #[arg(short = 's', long = "in-bam", required = true)]
    in_bams: Vec<PathBuf>,
    /// Output BED file. Use a directory for --regions or --entropy-mode all.
    #[clap(help_heading = "Output Options")]
    #[arg(short = 'o', long, required_if_eq("entropy_mode", "all"))]
    out_bed: Option<PathBuf>,
    /// Select the cytosine states used for read-pattern entropy. By default,
    /// group the original confidence-filtered calls.
    #[arg(long, value_enum, default_value = "standard")]
    entropy_mode: EntropyMode,
    /// Sum probabilities before confidence calling in the grouped modes.
    /// Combined uses P(5mC) + P(5hmC), and 5mc groups P(5hmC) with P(C).
    /// Use the original BAM's thresholds. Coverage can vary across modes.
    #[clap(help_heading = "Filtering Options")]
    #[arg(long, value_enum, num_args = 0..=1, default_missing_value = "exact", value_name = "PRECISION")]
    pool_before_calling: Option<PoolingPrecision>,
    /// Only used with `--regions`, prefix files in output directory with this
    /// string.
    #[clap(help_heading = "Output Options")]
    #[arg(long, requires = "regions_fp")]
    prefix: Option<String>,
    /// Number of modified positions to consider at a time
    #[arg(short = 'n', long, default_value_t = 4)]
    num_positions: usize,
    /// Maximum length interval that "num_positions" modified bases can occur
    /// in. The maximum window size decides how dense the positions are
    /// packed. For example, consider that the num_positions is equal to 4, the
    /// motif is CpG, and the window_size is equal to 8, this configuration
    /// would require that the modified positions are immediately adjacent
    /// to each other, "CGCGCGCG". On the other hand, if the window_size
    /// was set to 12, then multiple sequences with various patterns of
    /// other bases can be used CGACGATCGGCG.
    #[arg(short = 'w', long, default_value_t = 50)]
    window_size: usize,
    /// Do not perform any filtering, include all mod base calls in output.
    #[clap(help_heading = "Filtering Options")]
    #[arg(group = "thresholds", long, default_value_t = false)]
    no_filtering: bool,
    /// Sample this many reads when estimating the filtering threshold. Reads
    /// will be sampled evenly across aligned genome. If a region is
    /// specified, either with the --region option or the --sample-region
    /// option, then reads will be sampled evenly across the region given.
    /// This option is useful for large BAM files. In practice, 10-50
    /// thousand reads is sufficient to estimate the model output
    /// distribution and determine the filtering threshold.
    #[clap(help_heading = "Sampling Options")]
    #[arg(long, default_value_t = 10_042)]
    num_reads: usize,
    /// Filter out modified base calls where the probability of the predicted
    /// variant is below this confidence percentile. For example, 0.1 will
    /// filter out the 10% lowest confidence modification calls.
    #[clap(help_heading = "Filtering Options")]
    #[arg(
        group = "thresholds",
        short = 'p',
        long,
        default_value_t = 0.1,
        hide_short_help = true
    )]
    filter_percentile: f32,
    /// Specify the filter threshold globally or for the canonical calls.
    /// When specified, base modification call probabilities will be required
    /// to be greater than or equal to this number. If `--mod-threshold`
    /// is also specified, _this_ value will be used for canonical calls.
    #[clap(help_heading = "Filtering Options")]
    #[arg(
        long,
        group = "thresholds",
        action = clap::ArgAction::Append,
        alias = "pass_threshold"
    )]
    filter_threshold: Option<f32>,
    /// Specify a passing threshold to use for a base modification, independent
    /// of the threshold for the primary sequence base or the default. For
    /// example, to set the pass threshold for 5hmC to 0.8 use
    /// `--mod-threshold h:0.8`. The pass threshold will still be estimated
    /// as usual and used for canonical cytosine and other modifications
    /// unless the `--filter-threshold` option is also passed.
    /// See the online documentation for more details.
    #[clap(help_heading = "Filtering Options")]
    #[arg(
        long = "mod-threshold",
        alias = "mod-thresholds",
        action = clap::ArgAction::Append
    )]
    mod_thresholds: Option<Vec<String>>,
    /// Number of threads to use.
    #[clap(help_heading = "Compute Options")]
    #[arg(short = 't', long, default_value_t = 4)]
    threads: usize,
    /// Number of BAM-reading threads to use.
    #[clap(help_heading = "Compute Options")]
    #[arg(long, hide_short_help = true)]
    io_threads: Option<usize>,
    /// Reference sequence in FASTA format.
    #[arg(long = "ref", alias = "reference")]
    reference_fasta: PathBuf,
    /// Respect soft masking in the reference FASTA.
    #[arg(long, requires = "reference_fasta", default_value_t = false)]
    mask: bool,
    /// Motif to use for entropy calculation, multiple motifs can be used by
    /// repeating this option. When multiple motifs are used that specify
    /// different modified primary bases, all modification possibilities
    /// will be used in the calculation.
    #[arg(long, num_args = 2, action = clap::ArgAction::Append)]
    motif: Option<Vec<String>>,
    /// Use CpG motifs. Short hand for --motif CG 0 --combine-strands
    #[arg(long, default_value_t = false)]
    cpg: bool,
    /// Primary sequence base to calculate modification entropy on.
    #[arg(long, conflicts_with="cpg", action = clap::ArgAction::Append)]
    base: Option<Vec<DnaBase>>,
    /// Regions over which to calculate descriptive statistics
    #[arg(long = "regions")]
    regions_fp: Option<PathBuf>,
    /// Combine modification counts on the positive and negative strands and
    /// report entropy on just the positive strand.
    #[arg(long, conflicts_with_all=["base", "cpg"], default_value_t=false)]
    combine_strands: bool,
    /// Minimum coverage required at each position in the window. Windows
    /// without at least this many valid reads will be skipped, but
    /// positions within the window with enough coverage can be used by
    /// neighboring windows.
    #[arg(long = "min-coverage", default_value_t = 3)]
    min_valid_coverage: u32,
    /// Send debug logs to this file, setting this file is recommended.
    #[clap(help_heading = "Logging Options")]
    #[arg(long, alias = "log")]
    log_filepath: Option<PathBuf>,
    /// Log regions that have zero or insufficient coverage. Requires log file.
    #[clap(help_heading = "Logging Options")]
    #[arg(
        long = "verbose-logging",
        requires = "log_filepath",
        default_value_t = false
    )]
    verbose: bool,
    /// Hide progress bars
    #[clap(help_heading = "Logging Options")]
    #[arg(long, hide_short_help = true, default_value_t = false)]
    suppress_progress: bool,
    /// Force overwrite output
    #[clap(help_heading = "Output Options")]
    #[arg(long, default_value_t = false)]
    force: bool,
    /// Write a header line
    #[clap(help_heading = "Output Options")]
    #[arg(long, alias = "with-header", default_value_t = false)]
    header: bool,
    /// Omit windows with zero entropy
    #[clap(help_heading = "Output Options")]
    #[arg(long, default_value_t = false)]
    drop_zeros: bool,
    /// Maximum number of filtered positions a read is allowed to have in a
    /// window, more than this number and the read will be discarded. Default
    /// will be 50% of `num_positions`.
    #[arg(long)]
    max_filtered_positions: Option<usize>,
}

impl MethylationEntropy {
    pub fn run(&self) -> anyhow::Result<()> {
        let _handle = init_logging(self.log_filepath.as_ref());
        if self.num_positions == 0 {
            bail!("num-positions must be at least 1")
        }
        if self.min_valid_coverage < 1 {
            bail!("min-valid-coverage must be at least 1")
        }
        for bam_fp in self.in_bams.iter() {
            IdxStats::check_any_mapped_reads(&bam_fp, None, None)
                .with_context(|| {
                    format!(
                        "did not find any mapped reads in {bam_fp:?}, perform \
                         alignment first"
                    )
                })?;
        }

        let encodings = self.entropy_mode.encodings();
        let pool_before_calling = self.pool_before_calling;
        if let Some(precision) = pool_before_calling
            .filter(|_| self.entropy_mode != EntropyMode::Standard)
        {
            let precision = match precision {
                PoolingPrecision::Exact => "exact sums",
                PoolingPrecision::Bam => "BAM ML precision",
            };
            info!(
                "pooling original cytosine probabilities in memory using \
                 {precision} before calling"
            );
        }

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()?;
        let multi_pb = MultiProgress::new();
        if self.suppress_progress {
            multi_pb.set_draw_target(indicatif::ProgressDrawTarget::hidden());
        }

        let (motifs, combine_strands) =
            match (self.cpg, self.motif.as_ref(), self.base.as_ref()) {
                (true, _, _) => {
                    info!("using CpG motif and combining strands");
                    (vec![RegexMotif::parse_string("CG", 0).unwrap()], true)
                }
                (false, Some(raw_motif_parts), maybe_bases) => {
                    if maybe_bases.is_some() && self.combine_strands {
                        bail!(
                            "cannot combine strands with single base \
                             modifications"
                        )
                    }
                    assert_eq!(
                        raw_motif_parts.len() % 2,
                        0,
                        "illegal number of motif options {raw_motif_parts:?}"
                    );
                    let mut motifs =
                        RegexMotif::from_raw_parts(raw_motif_parts, false)?;
                    if self.combine_strands {
                        if !motifs.iter().all(|m| m.is_palendrome()) {
                            bail!(
                                "motifs must be palindromic to combine strands"
                            )
                        }
                    }
                    if let Some(bases) = maybe_bases {
                        let base_motifs = bases
                            .iter()
                            .map(|b| {
                                RegexMotif::parse_string(&format!("{b}"), 0)
                            })
                            .collect::<anyhow::Result<Vec<RegexMotif>>>()?;
                        motifs.extend(base_motifs);
                    }
                    info!("parsed motifs {motifs:?}");
                    (motifs, self.combine_strands)
                }
                (false, None, Some(bases)) => {
                    if self.combine_strands {
                        bail!(
                            "cannot combine strands with single base \
                             modifications"
                        )
                    }
                    let motifs = bases
                        .iter()
                        .map(|b| RegexMotif::parse_string(&format!("{b}"), 0))
                        .collect::<anyhow::Result<Vec<RegexMotif>>>()?;
                    (motifs, false)
                }
                _ => bail!(
                    "invalid input options, must provide --motif, --base, or \
                     specify --cpg"
                ),
            };

        let mut writers = self.make_writers(encodings)?;
        let batch_size = (self.threads as f32 * 1.5f32).floor() as usize;
        let window_size = self.window_size;

        if combine_strands {
            info!("combining (+)-strand and (-)-strand modification calls");
        }

        let reference_sequence_lookup = ReferenceSequencesLookup::new(
            &self.in_bams,
            &self.reference_fasta,
            self.mask,
            &multi_pb,
        )?;
        let chrom_id_to_name =
            reference_sequence_lookup.get_chrom_id_to_name_lookup();

        let sliding_windows = pool.install(|| {
            if let Some(regions_fp) = self.regions_fp.as_ref() {
                SlidingWindows::new_with_regions(
                    reference_sequence_lookup,
                    regions_fp,
                    motifs,
                    combine_strands,
                    self.num_positions,
                    window_size,
                    batch_size,
                )
            } else {
                SlidingWindows::new(
                    reference_sequence_lookup,
                    motifs,
                    combine_strands,
                    self.num_positions,
                    window_size,
                    batch_size,
                )
            }
        })?;

        let threshold_caller =
            self.get_threshold_caller(&pool).map(|c| Arc::new(c))?;

        let (snd, rcv) = crossbeam::channel::bounded(10_000);

        let bam_fps = self.in_bams.clone();
        let min_coverage = self.min_valid_coverage;
        let threads = self.threads;
        let io_threads = self.io_threads.unwrap_or(threads);
        let max_filtered = self.max_filtered_positions.unwrap_or_else(|| {
            let max_filt_pos =
                (self.num_positions as f32 * 0.5f32).floor() as usize;
            info!("setting maximum filtered positions to {max_filt_pos}");
            max_filt_pos
        });

        let genome_prog = multi_pb
            .add(get_master_progress_bar(sliding_windows.total_length()));
        let rows_written = multi_pb.add(get_ticker());
        let windows_failed = multi_pb.add(get_ticker());
        let batches_failed = multi_pb.add(get_ticker());

        let what =
            if self.regions_fp.is_some() { "regions" } else { "windows" };

        genome_prog.set_message("genome positions processed");
        rows_written.set_message("rows written");
        windows_failed.set_message(format!("{what} failed"));
        batches_failed.set_message("batches failed");

        pool.spawn(move || {
            for batch in sliding_windows {
                let n_pos = batch
                    .iter()
                    .map(|gw| {
                        let r = gw.get_range();
                        r.end - r.start
                    })
                    .sum::<u64>();
                let mut results = Vec::new();
                let (entropies, _) = rayon::join(
                    || {
                        let rs = batch
                            .into_par_iter()
                            .map(|window| {
                                process_entropy_window(
                                    window,
                                    min_coverage,
                                    max_filtered,
                                    io_threads,
                                    threshold_caller.clone(),
                                    &bam_fps,
                                    encodings,
                                    pool_before_calling,
                                )
                            })
                            .collect::<Vec<_>>();
                        genome_prog.inc(n_pos);
                        rs
                    },
                    || {
                        results.into_iter().for_each(|entropy| {
                            match snd.send(entropy) {
                                Ok(_) => {}
                                Err(e) => {
                                    error!("failed to send on channel, {e}");
                                }
                            }
                        })
                    },
                );
                results = entropies;
                results.into_iter().for_each(|entropy| {
                    match snd.send(entropy) {
                        Ok(_) => {}
                        Err(e) => {
                            error!("failed to send on channel, {e}");
                        }
                    }
                });
            }
        });

        let mut failure_reasons = FxHashMap::default();
        for batch_result in rcv.iter() {
            match batch_result {
                Ok(calculations) => {
                    for (writer, calculation) in
                        writers.iter_mut().zip_eq(calculations)
                    {
                        writer.write(
                            calculation,
                            &chrom_id_to_name,
                            self.drop_zeros,
                            &rows_written,
                            &windows_failed,
                            &mut failure_reasons,
                        )?;
                    }
                }
                Err(e) => {
                    debug!("batch failed, {e}");
                    batches_failed.inc(1);
                }
            }
        }

        for writer in &mut writers {
            writer.flush()?;
        }
        multi_pb.clear()?;
        if self.entropy_mode == EntropyMode::All {
            info!(
                "finished, {} rows written and {} failed output records \
                 across the three encodings",
                rows_written.position(),
                windows_failed.position()
            );
        } else {
            info!(
                "finished, {} {what} processed successfully, {} windows failed",
                rows_written.position(),
                windows_failed.position()
            );
        }

        if !failure_reasons.is_empty() {
            let error_table = format_errors_table(&failure_reasons);
            info!("error/skip counts:\n{error_table}");
        }

        Ok(())
    }

    fn make_writers(
        &self,
        encodings: &[CallEncoding],
    ) -> anyhow::Result<Vec<Box<dyn EntropyWriter>>> {
        let all = self.entropy_mode == EntropyMode::All;
        let regions = self.regions_fp.is_some();
        if !all && !regions {
            let writer: Box<dyn EntropyWriter> = match &self.out_bed {
                Some(path) => Box::new(WindowsWriter::new_file(
                    path,
                    self.header,
                    self.verbose,
                    false,
                )?),
                None => Box::new(WindowsWriter::new_stdout(
                    self.header,
                    self.verbose,
                )?),
            };
            return Ok(vec![writer]);
        }

        let dir = self.out_bed.as_ref().context(
            "provide an output directory with --regions or --entropy-mode all",
        )?;
        std::fs::create_dir_all(dir).with_context(|| {
            format!("output must be a directory: {}", dir.display())
        })?;
        let paths = encodings
            .iter()
            .map(|encoding| {
                let mut prefix = self
                    .prefix
                    .as_ref()
                    .map(|p| format!("{p}_"))
                    .unwrap_or_default();
                if all {
                    prefix.push_str(encoding.name());
                    prefix.push('_');
                }
                (
                    dir.join(format!("{prefix}windows.bedgraph")),
                    regions.then(|| dir.join(format!("{prefix}regions.bed"))),
                )
            })
            .collect::<Vec<_>>();

        // Check the entire set before opening the first output.
        let create_new = all && !self.force;
        for (windows, region) in &paths {
            for path in std::iter::once(windows).chain(region) {
                if path.is_dir() {
                    bail!("output path is a directory: {}", path.display())
                }
                if create_new && path.try_exists()? {
                    bail!(
                        "output already exists: {} (use --force to overwrite)",
                        path.display()
                    )
                }
            }
        }
        paths
            .into_iter()
            .map(
                |(windows, region)| -> anyhow::Result<Box<dyn EntropyWriter>> {
                    match region {
                        Some(region) => Ok(Box::new(RegionsWriter::new(
                            &windows,
                            &region,
                            self.header,
                            self.verbose,
                            create_new,
                        )?)),
                        None => Ok(Box::new(WindowsWriter::new_file(
                            &windows,
                            self.header,
                            self.verbose,
                            create_new,
                        )?)),
                    }
                },
            )
            .collect()
    }

    fn get_threshold_caller(
        &self,
        pool: &rayon::ThreadPool,
    ) -> anyhow::Result<MultipleThresholdModCaller> {
        let per_mod_thresholds = self
            .mod_thresholds
            .as_ref()
            .map(|raw_per_mod_thresholds| {
                parse_per_mod_thresholds(raw_per_mod_thresholds)
            })
            .transpose()?;
        if let Some(base_threshold) = self.filter_threshold {
            info!("using threshold {base_threshold}");
            if let Some(mod_thresholds) = per_mod_thresholds.as_ref() {
                mod_thresholds.iter().for_each(|(code, val)| {
                    info!("using threshold value {val} for mod-code {code}")
                });
            }
            Ok(MultipleThresholdModCaller::new(
                HashMap::new(),
                per_mod_thresholds.unwrap_or(HashMap::new()),
                base_threshold,
            ))
        } else {
            pool.install(|| {
                let num_reads = self.num_reads / self.in_bams.len();
                let mut base_to_probs = HashMap::new();
                let mut explicit_canonical_probs_agg =
                    HashMap::<DnaBase, f32>::new();
                for in_bam in self.in_bams.iter() {
                    let (per_base_thresholds, explicit_canonical_probs) =
                        get_modbase_probs_from_bam(
                            in_bam,
                            self.threads,
                            1_000_000,
                            None,
                            Some(num_reads),
                            None,
                            None,
                            None,
                            None,
                            None,
                            true,
                            self.suppress_progress,
                        )?;
                    base_to_probs.op_mut(per_base_thresholds);
                    explicit_canonical_probs_agg
                        .op_max_mut(explicit_canonical_probs);
                }
                // todo may want a caller per BAM?
                let per_base_thresholds = calculate_threshold_with_fallback(
                    base_to_probs,
                    &explicit_canonical_probs_agg,
                    self.filter_percentile,
                )?;
                log_calculated_thresholds(&per_base_thresholds);
                Ok(MultipleThresholdModCaller::new(
                    per_base_thresholds,
                    per_mod_thresholds.unwrap_or(HashMap::new()),
                    0f32,
                ))
            })
        }
    }
}
