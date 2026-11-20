use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::ops::Add;

use anyhow::anyhow;
use clap::Args;
use indicatif::{MultiProgress, ProgressIterator};
use itertools::Itertools;
use linear_map::LinearMap;
use log::warn;
use rust_htslib::bam::{self, HeaderView};
use rustc_hash::FxHashMap;

use crate::mod_base_code::{
    DnaBase, ModCodeRepr, ModifiedBasesOptions, RNA_CODES_TO_MODOMICS_NAMES,
};
use crate::util::get_ticker;
use crate::writers::{bedrmod_bedmethyl_header, bedrmod_bedmethyl_header_wide};

#[derive(Args, Clone, Debug)]
pub(crate) struct BedRModArgs {
    /// Output BedRModV2 header counts based on V2 Specification.
    /// Details can be found at https://dieterich-lab.github.io/euf-specs/bedRModv2.pdf
    #[clap(help_heading = "Output Options")]
    #[arg(long, conflicts_with_all = ["with_header", "combine_strands", "combine_mods", "phased"], requires = "modified_bases", hide_short_help = true)]
    bedrmod: bool,
    /// NCBI Taxonomic identifier, details at: https://doi.org/10.1093/database/baaa062
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", default_value_t = String::from("unknown"), hide_short_help = true)]
    organism: String,
    /// A valid RNA type
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", default_value_t = String::from("RNA"), hide_short_help = true)]
    modification_type: String,
    /// Genome assembly
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", default_value_t = String::from("unknown"), hide_short_help = true)]
    assembly: String,
    /// Annotation source
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", default_value_t = String::from("unknown"), hide_short_help = true)]
    annotation_source: String,
    /// Annotation version
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", default_value_t = String::from("unknown"), hide_short_help = true)]
    annotation_version: String,
    /// Sequencing platform
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", default_value_t = String::from("ont"), hide_short_help = true)]
    sequencing_platform: String,
    /// Basecalling model, override model set in BAM header.
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", hide_short_help = true)]
    basecalling: Option<String>,
    /// Link to bioinformatics workflow; program name, version, and/or call;
    /// information relevant to score, coverage, or frequency calculation; etc.
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", hide_short_help = true)]
    bioinformatics_workflow: Option<String>,
    /// Information about or link to experimental protocol and design
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", hide_short_help = true)]
    experiment: Option<String>,
    /// Databank:ID of data
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", hide_short_help = true)]
    external_source: Option<String>,
    /// User-specified code, format: <Code> <MODOMICS Short Name> <Primary
    /// Base>. <Code> is the base modification code described in the
    /// SAMtags or a numeric ChEBI code present in the BAM file. For example 'a
    /// m6A A' would be for <Code> 'a', <MODOMICS Short Name> m6A, and
    /// <Primary Base> A.
    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, action = clap::ArgAction::Append, num_args = 3, requires = "bedrmod", hide_short_help = true)]
    modomics_code: Option<Vec<String>>,
    #[clap(help_heading = "BedRMod Options")]
    #[arg(
        long,
        requires = "bedrmod",
        hide_short_help = true,
        default_value_t = 0.9f32
    )]
    pub bayes_percentile: f32,

    #[clap(help_heading = "BedRMod Options")]
    #[arg(long, requires = "bedrmod", hide = true, default_value_t = false)]
    pub skip_metadata: bool,
}

impl BedRModArgs {
    pub(crate) fn enabled(&self) -> bool {
        self.bedrmod
    }

    fn parse_user_modomics_codes(
        &self,
    ) -> anyhow::Result<FxHashMap<ModifiedBasesOptions, String>> {
        let mut lu = FxHashMap::default();
        for c in self.modomics_code.as_ref().unwrap_or(&Vec::new()).chunks(3) {
            assert_eq!(c.len(), 3);
            let mod_code = ModCodeRepr::parse(&c[0])?;
            let primary_base = c[2]
                .parse::<char>()
                .map_err(|e| anyhow!("illegal DNA base {e}"))
                .and_then(|c| DnaBase::parse(c).map_err(|e| e.into()))?;
            let modomics_code = c[1].to_owned();
            lu.insert(
                ModifiedBasesOptions::new(mod_code, primary_base),
                modomics_code,
            );
        }
        Ok(lu)
    }

    pub(crate) fn header(
        &self,
        bam_header: &bam::HeaderView,
        modified_base_options: &[ModifiedBasesOptions],
        wide: bool,
    ) -> anyhow::Result<String> {
        if self.skip_metadata {
            return Ok(if wide {
                bedrmod_bedmethyl_header_wide()
            } else {
                bedrmod_bedmethyl_header()
            });
        }
        let user_modomics_codes: FxHashMap<ModifiedBasesOptions, String> =
            self.parse_user_modomics_codes()?;
        let header = bam::Header::from_template(bam_header);
        let tags = header.to_hashmap();
        let basecaller_model = match self.basecalling.as_ref() {
            Some(basecaller) => Some(basecaller.to_owned()),
            None => {
                match tags
                    .get("RG")
                    .and_then(|rg_tag| find_ds_tag(rg_tag))
                    .ok_or_else(|| {
                        anyhow!("failed to find DS in RG record mapping")
                    }) {
                    Ok(ds_record) => {
                        let modbase_models_list =
                            parse_modbase_models(&ds_record)?;
                        let basecaller_model = ds_record
                            .split_whitespace()
                            .find(|x| x.starts_with("basecall_model="))
                            .map(|x| x.replace("basecall_model=", ""))
                            .map(|x| format!("{x},{modbase_models_list}"));
                        basecaller_model
                    }
                    Err(_) => {
                        warn!(
                            "failed to parse DS record from RG header record. \
                             Basecaller not provided so will be empty"
                        );
                        None
                    }
                }
            }
        };
        let modification_names_info = modified_base_options
            .iter()
            .map(|modified_base_option| {
                user_modomics_codes
                    .get(modified_base_option)
                    .map(|x| x.to_string())
                    .or_else(|| {
                        RNA_CODES_TO_MODOMICS_NAMES
                            .get(modified_base_option)
                            .map(|x| x.to_string())
                    })
                    .ok_or_else(|| {
                        anyhow!(
                            "need to provide modomics code for \
                             {modified_base_option:?}"
                        )
                    })
            })
            .collect::<anyhow::Result<Vec<_>>>()?
            .into_iter()
            .zip(modified_base_options.iter())
            .map(|(modomics_name, mbo)| {
                let mod_code = mbo.mod_code;
                let dna_base = mbo.primary_base;
                format!("{mod_code}:{modomics_name}:{dna_base}")
            })
            .join(",");

        let make_header_line =
            |k: &str, v: &str| -> String { format!("#{k}={v}") };

        let empty = "".to_string();
        let command_line = std::env::args().collect::<Vec<String>>().join(" ");
        let mut header_lines = vec![
            make_header_line("fileformat", "bedRModv2"),
            make_header_line("organism", self.organism.as_str()),
            make_header_line(
                "modification_type",
                self.modification_type.as_str(),
            ),
            make_header_line(
                "modification_names",
                modification_names_info.as_str(),
            ),
            make_header_line("assembly", self.assembly.as_str()),
            make_header_line(
                "annotation_source",
                self.annotation_source.as_str(),
            ),
            make_header_line(
                "annotation_version",
                self.annotation_version.as_str(),
            ),
            make_header_line(
                "sequencing_platform",
                self.sequencing_platform.as_str(),
            ),
            make_header_line(
                "basecalling",
                basecaller_model.as_ref().unwrap_or_else(|| &empty).as_str(),
            ),
            make_header_line(
                "bioinformatics_workflow",
                self.bioinformatics_workflow
                    .as_ref()
                    .unwrap_or_else(|| &command_line)
                    .as_str(),
            ),
            make_header_line(
                "experiment",
                self.experiment.as_ref().unwrap_or_else(|| &empty).as_str(),
            ),
            make_header_line(
                "external_source",
                self.external_source
                    .as_ref()
                    .unwrap_or_else(|| &empty)
                    .as_str(),
            ),
        ];
        if wide {
            header_lines.push(bedrmod_bedmethyl_header_wide())
        } else {
            header_lines.push(bedrmod_bedmethyl_header());
        }

        let header = header_lines.join("\n");
        Ok(header)
    }

    pub(crate) fn calculate_final_scores<P: AsRef<std::path::Path>>(
        &self,
        path: P,
        out_path: P,
        bgzf: bool,
        bam_header: &HeaderView,
        modified_base_options: &[ModifiedBasesOptions],
        min_max_coverage: &[u16],
        min_max_max_qual: &[u8],
        master_progress: &MultiProgress,
    ) -> anyhow::Result<()> {
        let mod_codes = modified_base_options
            .iter()
            .map(|x| (x.primary_base, x.mod_code))
            .sorted()
            .map(|(_, c)| c)
            .collect::<Vec<ModCodeRepr>>();
        let min_max_cov_log2 = min_max_coverage
            .iter()
            .map(|x| ((*x) as f32).add(1f32).log2())
            .collect::<Vec<f32>>();
        let min_max_rank = min_max_max_qual
            .iter()
            .map(|q| Self::qual_to_rank(*q) as f64)
            .collect::<Vec<f64>>();

        #[derive(Debug, Clone, serde::Deserialize)]
        struct BedMethylRecord {
            pub chrom: String,
            #[serde(rename = "chromStart")]
            pub chrom_start: u64,
            #[serde(rename = "chromEnd")]
            pub chrom_end: u64,
            /// Modification code: a letter ("m", "h", "a") or a ChEBI number
            /// ("17596")
            pub name: String,
            pub score: u32,
            pub strand: char, // '+', '-', or '.'
            #[serde(rename = "thickStart")]
            pub thick_start: u64,
            #[serde(rename = "thickEnd")]
            pub thick_end: u64,
            /// RGB string such as "255,0,0"
            pub color: String,
            pub coverage: u32,
            pub percent_modified: f64,
            pub count_modified: u32,
            pub count_canonical: u32,
            pub count_other_mod: u32,
            pub count_delete: u32,
            pub count_fail: u32,
            pub count_diff: u32,
            pub count_nocall: u32,
            pub score_bayesian: f64,
            pub score_kl: f64,
            pub max_pred_qual: u32,
        }

        #[derive(Debug, Clone, serde::Serialize)]
        struct WideBedMethylRecord {
            pub chrom: String,
            #[serde(rename = "chromStart")]
            pub chrom_start: u64,
            #[serde(rename = "chromEnd")]
            pub chrom_end: u64,
            /// Modification code: a letter ("m", "h", "a") or a ChEBI number
            /// ("17596")
            pub name: String,
            pub score: u32,
            pub strand: char, // '+', '-', or '.'
            #[serde(rename = "thickStart")]
            pub thick_start: u64,
            #[serde(rename = "thickEnd")]
            pub thick_end: u64,
            /// RGB string such as "255,0,0"
            pub color: String,
            pub coverage: u32,
            pub percent_modified: f64,
            pub count_modified: u32,
            pub count_canonical: u32,
            pub count_other_mod: u32,
            pub count_delete: u32,
            pub count_fail: u32,
            pub count_diff: u32,
            pub count_nocall: u32,
            pub score_bayesian: f64,
            pub score_kl: f64,
            pub score_native: f64,
            pub kl_frequency_delta: f64,
            pub max_pred_qual: u32,
            pub rank: u8,
        }

        let reader = open_maybe_bgzf(path, bgzf)?;
        let mut csv_reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .comment(Some(b'#'))
            .from_reader(reader);
        let bedrmod_header =
            self.header(&bam_header, modified_base_options, true)?;
        let mut writer = BufWriter::new(File::create(out_path)?);
        writer.write(bedrmod_header.as_bytes())?;

        let mut csv_writer = csv::WriterBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_writer(writer);

        let mut mod_idx = 0usize;
        let pb =
            master_progress.add(get_ticker().with_message("finalizing scores"));
        let mut curr_pos = None;
        let mut record_iter =
            csv_reader.deserialize::<BedMethylRecord>().progress_with(pb);
        'records: loop {
            let Some(result) = record_iter.next() else {
                break 'records;
            };
            let record = result?;
            let this_mod = ModCodeRepr::parse(&record.name)?;
            match curr_pos {
                Some((p, strand))
                    if p == record.chrom_start && record.strand == strand =>
                {
                    assert_eq!(
                        mod_codes[mod_idx], this_mod,
                        "modcodes={mod_codes:?}, {p}"
                    );
                    // do nothing, we're at the same position
                }
                Some(_) | None => {
                    curr_pos = Some((record.chrom_start, record.strand));
                    let mod_idx_start =
                        mod_codes.iter().position(|x| *x == this_mod).unwrap();
                    mod_idx = mod_idx_start;
                }
            }
            let min_cov = min_max_cov_log2[mod_idx] as f64;
            let max_cov = min_max_cov_log2[mod_idx + mod_codes.len()] as f64;
            let min_rank = min_max_rank[mod_idx] as f64;
            let max_rank = min_max_rank[mod_idx + mod_codes.len()] as f64;

            let coverage = record.coverage as f64;
            let frequency = record.percent_modified / 100f64;
            let rank = Self::qual_to_rank(record.max_pred_qual as u8);

            let std_coverage =
                Self::min_max_std(coverage.add(1f64).log2(), min_cov, max_cov);
            let std_rank = Self::min_max_std(rank as f64, min_rank, max_rank);
            let score_native = 0.3333f64 * std_coverage.clamp(0f64, 1f64)
                + 0.3333f64 * frequency.clamp(0f64, 1f64)
                + 0.3333f64 * std_rank.clamp(0f64, 1f64);
            let wide_record = WideBedMethylRecord {
                chrom: record.chrom,
                chrom_start: record.chrom_start,
                chrom_end: record.chrom_end,
                name: this_mod.to_string(),
                score: record.score,
                strand: record.strand,
                thick_start: record.thick_start,
                thick_end: record.thick_end,
                color: record.color,
                coverage: record.coverage,
                percent_modified: record.percent_modified,
                count_modified: record.count_modified,
                count_canonical: record.count_canonical,
                count_other_mod: record.count_other_mod,
                count_delete: record.count_delete,
                count_fail: record.count_fail,
                count_diff: record.count_diff,
                count_nocall: record.count_nocall,
                score_bayesian: record.score_bayesian,
                score_kl: record.score_kl,
                score_native,
                kl_frequency_delta: ((record.score_kl / 1000f64) - frequency)
                    * 100f64,
                max_pred_qual: record.max_pred_qual,
                rank,
            };
            csv_writer.serialize(wide_record)?;
            mod_idx = mod_idx.saturating_add(1);
        }
        Ok(())
    }

    fn qual_to_rank(qual: u8) -> u8 {
        if qual < 217u8 {
            0u8
        } else if qual == 217u8 {
            1u8
        } else if qual <= 220u8 {
            2u8
        } else if qual <= 222u8 {
            3u8
        } else if qual <= 225u8 {
            4u8
        } else if qual <= 227u8 {
            5u8
        } else if qual <= 230u8 {
            6u8
        } else if qual <= 232u8 {
            7u8
        } else if qual <= 235u8 {
            8u8
        } else if qual <= 238u8 {
            9u8
        } else if qual <= 240u8 {
            10u8
        } else if qual <= 243u8 {
            11u8
        } else if qual <= 245u8 {
            12u8
        } else if qual <= 248u8 {
            13u8
        } else if qual <= 250u8 {
            14u8
        } else {
            15u8
        }
    }

    fn min_max_std(v: f64, min_val: f64, max_val: f64) -> f64 {
        if min_val == max_val {
            0f64
        } else {
            (v - min_val) / (max_val - min_val)
        }
    }
}

fn open_maybe_bgzf<P: AsRef<std::path::Path>>(
    path: P,
    is_gzip: bool,
) -> std::io::Result<Box<dyn std::io::Read>> {
    let reader = BufReader::new(File::open(path)?);
    if is_gzip {
        Ok(Box::new(gzp::bgzf::BgzfSyncReader::new(reader)))
    } else {
        Ok(Box::new(reader))
    }
}

fn parse_modbase_models(ds_record: &str) -> anyhow::Result<String> {
    ds_record
        .split_whitespace()
        .find(|part| part.starts_with("modbase_models="))
        .map(|x| x.replace("modbase_models=", ""))
        .ok_or_else(|| {
            anyhow!("failed to find modbase_models in DS record {ds_record}")
        })
}

fn find_ds_tag(
    read_group_record: &Vec<LinearMap<String, String>>,
) -> Option<&String> {
    read_group_record
        .iter()
        .flat_map(|kvs| {
            kvs.iter().find_map(|(k, v)| if k == "DS" { Some(v) } else { None })
        })
        .nth(0)
}
