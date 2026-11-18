use std::{
    assert_eq,
    cmp::Ordering,
    collections::HashMap,
    marker::PhantomData,
    ops::{Mul, Range},
    path::PathBuf,
};

use anyhow::{anyhow, bail};
use bitvec::slice::BitSlice;
use common_macros::hash_map;
use itertools::Itertools;
use rustc_hash::{FxHashMap, FxHashSet};
use std::ops::BitOrAssign;

use crate::{
    errs::{MkError, MkResult},
    interval_chunks::{ChromCoordinates, FocusPositions2},
    mod_bam::{
        validate_mn_tag_on_record, BaseModCall, BaseModProbs, EdgeFilter,
        MmTagInfo,
    },
    mod_base_code::{
        DnaBase, ModCodeRepr, ANY_CYTOSINE, HYDROXY_METHYL_CYTOSINE,
        METHYL_CYTOSINE, SIX_METHYL_ADENINE,
    },
    motifs::motif_bed::MotifInfo,
    pileup::{
        base_mods_adapter::{BaseModsAdapter, ModState},
        small_counts::{SmallCounts, SmallNumbersSlice, SmallValue},
        ModBasePileup2, PileupFeatureCounts2, PileupNumericOptions,
    },
    threshold_mod_caller::MultipleThresholdModCaller,
    util::{
        get_haplotype_tag, qual_to_prob, reader_is_cram, record_is_not_primary,
        record_is_primary, SamTag, Strand,
    },
};
use rust_htslib::{
    bam::{
        self, ext::BamRecordExtensions, record::BaseModificationsPositionIter,
        FetchDefinition, Read,
    },
    htslib::{self},
};

pub trait PileupWorker
where
    Self: Send,
{
    fn process(
        &mut self,
        chrom_coordinates: ChromCoordinates,
        pileup_space: ModBasePileup2,
    ) -> anyhow::Result<ModBasePileup2>;
}

pub(super) struct DnaPileupWorker<
    T,
    M,
    const STRANDS: usize,
    const CHECK_DEPTH: bool,
    const MODSCORE: bool = false,
> {
    reader: bam::IndexedReader,
    phased: bool,
    dna_mod_option: DnaModOption,
    combine_mods: bool,
    allow_non_primary: bool,
    filter_thresholds: [f32; 4],
    mod_thresholds: Vec<(ModCodeRepr, f32)>,
    motif_bases: [DnaBase; 4],
    edge_filter_start: usize,
    edge_filter_end: usize,
    matrix: M,
    t: PhantomData<T>,
}

impl<
        T: Send + Sync,
        M: ACountsMatrix<T, STRANDS, CHECK_DEPTH> + Sync + Send,
        const STRANDS: usize,
        const CHECK_DEPTH: bool,
        const MODSCORE: bool,
    > DnaPileupWorker<T, M, STRANDS, CHECK_DEPTH, MODSCORE>
{
    pub(crate) fn new(
        bam_fp: &PathBuf,
        reference_fp: &PathBuf,
        phased: bool,
        filter_thresholds: [f32; 4],
        motif_bases: [DnaBase; 4],
        dna_mod_option: DnaModOption,
        allow_non_primary: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        mod_thresholds: Vec<(ModCodeRepr, f32)>,
        edge_filter: Option<&EdgeFilter>,
        motif_offset: u32,
        max_depth: u16,
        bayes_score_percentile: f32,
    ) -> anyhow::Result<Self> {
        let combine_mods = match dna_mod_option {
            DnaModOption::Combine => true,
            _ => false,
        };
        let mut reader = bam::IndexedReader::from_path(bam_fp)?;
        if reader_is_cram(&reader) {
            reader.set_reference(reference_fp)?;
            reader.set_cram_options(
                htslib::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS,
                htslib::sam_fields_SAM_FLAG
                    | htslib::sam_fields_SAM_RNAME
                    | htslib::sam_fields_SAM_POS
                    | htslib::sam_fields_SAM_MAPQ
                    | htslib::sam_fields_SAM_CIGAR
                    | htslib::sam_fields_SAM_SEQ
                    | htslib::sam_fields_SAM_AUX,
            )?;
        };
        let edge_filter_start =
            edge_filter.map(|ef| ef.edge_filter_start).unwrap_or(0usize);
        let edge_filter_end =
            edge_filter.map(|ef| ef.edge_filter_end).unwrap_or(0usize);
        let matrix = M::new(
            0usize,
            phased,
            mod_codes,
            motif_offset,
            max_depth,
            bayes_score_percentile,
        );

        Ok(Self {
            reader,
            phased,
            dna_mod_option,
            combine_mods,
            allow_non_primary,
            filter_thresholds,
            mod_thresholds,
            edge_filter_start,
            edge_filter_end,
            motif_bases,
            matrix,
            t: PhantomData::<T>,
        })
    }
}

impl<
        T: Send + Sync,
        M: ACountsMatrix<T, STRANDS, CHECK_DEPTH> + Sync + Send,
        const STRANDS: usize,
        const CHECK_DEPTH: bool,
        const MODSCORE: bool,
    > PileupWorker for DnaPileupWorker<T, M, STRANDS, CHECK_DEPTH, MODSCORE>
{
    fn process(
        &mut self,
        item: ChromCoordinates,
        mut pileup_space: ModBasePileup2,
    ) -> anyhow::Result<ModBasePileup2> {
        let mut erred_records = 0usize;
        let chrom_tid = item.chrom_tid;
        let start_pos = item.start_pos;
        let end_pos = item.end_pos;

        let width = end_pos
            .checked_sub(start_pos)
            .ok_or_else(|| anyhow!("interval end before start"))?
            as usize;
        self.matrix.reset(width, self.phased);

        let chrom_name =
            String::from_utf8_lossy(self.reader.header().tid2name(chrom_tid))
                .to_string();

        self.reader.fetch(FetchDefinition::Region(
            chrom_tid as i32,
            start_pos as i64,
            end_pos as i64,
        ))?;
        let records = self
            .reader
            .records()
            .filter_ok(|record| record.tid() >= 0i32)
            .filter_ok(|record| {
                let read_length = record.seq_len();
                !(read_length <= self.edge_filter_start
                    || read_length <= self.edge_filter_end)
            })
            .filter_ok(|record| {
                record_is_primary(record) || self.allow_non_primary
            })
            .filter_map(|res| match res {
                Ok(record) => {
                    if self.phased {
                        let hp =
                            get_haplotype_tag(&record, &HPTAG).unwrap_or(0u8);
                        Some((record, hp))
                    } else {
                        Some((record, 0u8))
                    }
                }
                // TODO: tabulate this error
                Err(_) => None,
            });

        'records: for (record, hp) in records {
            if self.allow_non_primary && record_is_not_primary(&record) {
                if validate_mn_tag_on_record(&record).is_err() {
                    erred_records = erred_records.saturating_add(1);
                    continue 'records;
                }
            }

            let reverse = record.is_reverse();
            let read_length = record.seq_len();
            let Ok(mut modbase_iter) =
                BaseModsAdapter::<16, MODSCORE>::new(&record)
            else {
                erred_records = erred_records.saturating_add(1);
                continue 'records;
            };

            let Ok(mut mod_state) = modbase_iter.next_modified_position(
                self.filter_thresholds,
                &self.mod_thresholds,
                self.matrix.mod_codes(),
            ) else {
                erred_records = erred_records.saturating_add(1);
                continue 'records;
            };

            let aligned_pairs_iter = record
                .aligned_pairs_full()
                // TODO: invalid negative numbers?
                .filter_map(|pair| {
                    let qpos = pair[0].and_then(|x| {
                        if x < 0 {
                            erred_records = erred_records.saturating_add(1);
                            return None;
                        } else {
                            Some(x as usize)
                        }
                    });
                    let r_pos = pair[1];
                    match r_pos {
                        None => None,
                        Some(pos) if pos < 0 => None,
                        Some(pos) => {
                            let pos = pos as u32;
                            if pos >= start_pos && pos < end_pos {
                                Some((
                                    qpos,
                                    pos.checked_sub(start_pos).unwrap(),
                                ))
                            } else {
                                None
                            }
                        }
                    }
                })
                .filter_map(|(qpos, rpos)| match &item.focus_positions {
                    FocusPositions2::MotifMask { mask, num_motifs } => {
                        let st = (rpos * 2 * (*num_motifs as u32))
                            + (*num_motifs * reverse as u8) as u32;
                        let st = st as usize;
                        let end = st + (*num_motifs as usize);
                        let bs = &mask[st..end];
                        debug_assert_eq!(
                            bs.len(),
                            *num_motifs as usize,
                            "bs:{bs:?} st:{st} end:{end} \
                             num_motifs:{num_motifs}"
                        );
                        #[cfg(debug_assertions)]
                        {
                            assert!(bs.count_ones() <= 1);
                        }
                        if bs[0] {
                            Some((qpos, rpos, self.motif_bases[0]))
                        } else if *num_motifs >= 2u8 && bs[1] {
                            Some((qpos, rpos, self.motif_bases[1]))
                        } else if *num_motifs >= 3u8 && bs[2] {
                            Some((qpos, rpos, self.motif_bases[2]))
                        } else if *num_motifs >= 4u8 && bs[3] {
                            Some((qpos, rpos, self.motif_bases[3]))
                        } else {
                            None
                        }
                    }
                    _ => unreachable!(),
                })
                .filter_map(|(qpos, rpos, ref_base)| match qpos {
                    Some(qpos)
                        if qpos >= self.edge_filter_start
                            && qpos < (read_length - self.edge_filter_end) =>
                    {
                        Some((Some(qpos), rpos, ref_base))
                    }
                    Some(_) => None,
                    None => Some((None, rpos, ref_base)),
                });
            'pileup: for (qpos, rpos, ref_base) in aligned_pairs_iter {
                if CHECK_DEPTH {
                    if self.matrix.reached_max_depth(rpos, reverse, hp) {
                        continue 'pileup;
                    }
                }
                match (qpos, mod_state) {
                    // at this aligned position we have a base modification call
                    (Some(q), Some(mp)) if q == mp.mod_position => {
                        self.matrix.incr_call(
                            mp,
                            rpos,
                            ref_base,
                            reverse,
                            hp,
                            self.combine_mods,
                        );

                        if let Ok(next_mod_state) = modbase_iter
                            .next_modified_position(
                                self.filter_thresholds,
                                &self.mod_thresholds,
                                self.matrix.mod_codes(),
                            )
                        {
                            mod_state = next_mod_state;
                        } else {
                            erred_records = erred_records.saturating_add(1);
                            continue 'records;
                        }
                        continue 'pileup;
                    }
                    // at this aligned position, but there is no modification
                    // call
                    (Some(q), Some(mp)) if q < mp.mod_position => {
                        let base = {
                            let Ok(tmp) = DnaBase::try_from(record.seq()[q])
                            else {
                                erred_records = erred_records.saturating_add(1);
                                continue 'records;
                            };
                            if record.is_reverse() {
                                tmp.complement()
                            } else {
                                tmp
                            }
                        };
                        self.matrix
                            .incr_diff_call(rpos, base, ref_base, reverse, hp);
                    }
                    // we're at an aligned pair to the right of the last
                    // modified position
                    (Some(q), Some(mp)) if q > mp.mod_position => {
                        'overran: loop {
                            match modbase_iter.next_modified_position(
                                self.filter_thresholds,
                                &self.mod_thresholds,
                                self.matrix.mod_codes(),
                            ) {
                                Ok(Some(ms)) => {
                                    let pos = ms.mod_position;
                                    if q > pos {
                                        // discard a modification call that is
                                        // not aligned
                                        continue 'overran;
                                    } else {
                                        if q == pos {
                                            self.matrix.incr_call(
                                                ms,
                                                rpos,
                                                ref_base,
                                                reverse,
                                                hp,
                                                self.combine_mods,
                                            );
                                            mod_state = Some(ms);
                                            break 'overran;
                                        } else {
                                            assert!(pos > q);
                                            let base = {
                                                let tmp = DnaBase::try_from(
                                                    record.seq()[q],
                                                )
                                                .unwrap();
                                                if record.is_reverse() {
                                                    tmp.complement()
                                                } else {
                                                    tmp
                                                }
                                            };
                                            self.matrix.incr_diff_call(
                                                rpos, base, ref_base, reverse,
                                                hp,
                                            );
                                            mod_state = Some(ms);
                                            break 'overran;
                                        }
                                    }
                                }
                                Err(_) => {
                                    erred_records =
                                        erred_records.saturating_add(1);
                                    continue 'records;
                                }
                                Ok(None) => {
                                    let base = {
                                        let tmp =
                                            DnaBase::try_from(record.seq()[q])
                                                .unwrap();
                                        if record.is_reverse() {
                                            tmp.complement()
                                        } else {
                                            tmp
                                        }
                                    };
                                    self.matrix.incr_diff_call(
                                        rpos, base, ref_base, reverse, hp,
                                    );
                                    mod_state = None;
                                    break 'overran;
                                }
                            }
                        }
                        continue 'pileup;
                    }
                    (None, _) => {
                        self.matrix.incr_delete(rpos, reverse, hp);
                    }
                    (Some(q), None) => {
                        let base = {
                            let tmp =
                                DnaBase::try_from(record.seq()[q]).unwrap();
                            if record.is_reverse() {
                                tmp.complement()
                            } else {
                                tmp
                            }
                        };
                        self.matrix
                            .incr_diff_call(rpos, base, ref_base, reverse, hp);
                    }
                    (Some(_), Some(_)) => unreachable!(),
                }
            }
        }

        let position_feature_counts =
            self.matrix.decode(start_pos, self.dna_mod_option, self.phased);

        if self.phased {
            let hp_width =
                width * STRANDS * self.matrix.stride(self.dna_mod_option);
            let mut combined = position_feature_counts;
            let mut hp1 = combined.split_off(hp_width);
            let hp2 = hp1.split_off(hp_width);
            debug_assert_eq!(combined.len(), hp1.len());
            debug_assert_eq!(hp2.len(), hp1.len());
            let combined_counts = combined
                .into_iter()
                .zip(hp2.iter())
                .zip(hp1.iter())
                .map(|((mut combined, hp2), hp1)| {
                    combined.add(hp1);
                    combined.add(hp2);
                    combined
                })
                .filter(|x| x.is_valid())
                .collect::<Vec<PileupFeatureCounts2>>();
            let hp1 =
                hp1.into_iter().filter(|x| x.is_valid()).collect::<Vec<_>>();
            let hp2 =
                hp2.into_iter().filter(|x| x.is_valid()).collect::<Vec<_>>();
            pileup_space.chrom_name = chrom_name;
            pileup_space.interval_width = width;
            pileup_space.stride = self.matrix.stride(self.dna_mod_option);
            pileup_space.position_feature_counts = combined_counts;
            pileup_space.phased_feature_counts = [hp1, hp2];
            pileup_space.failed_records = erred_records;
            Ok(pileup_space)
        } else {
            pileup_space.chrom_name = chrom_name;
            pileup_space.interval_width = width;
            pileup_space.stride = self.matrix.stride(self.dna_mod_option);
            pileup_space.position_feature_counts = position_feature_counts
                .into_iter()
                .filter(|x| x.is_valid())
                .collect();
            pileup_space.failed_records = erred_records;
            Ok(pileup_space)
        }
    }
}

#[derive(Debug, Copy, Clone)]
pub(crate) enum DnaModOption {
    Other(ModCodeRepr),
    Single,
    Combine,
}

pub struct GenericPileupWorker {
    reader: bam::IndexedReader,
    motif_bases: Vec<MotifInfo>,
    caller: MultipleThresholdModCaller,
    pileup_numeric_options: PileupNumericOptions,
    combine_strands: bool,
    max_depth: u16,
}

impl GenericPileupWorker {
    pub(crate) fn new(
        in_bam_fp: &PathBuf,
        reference_fp: Option<&PathBuf>,
        motif_bases: Vec<MotifInfo>,
        default_threshold: f32,
        base_thresholds: [f32; 4],
        mod_code_thresholds: &[(ModCodeRepr, f32)],
        pileup_numeric_options: PileupNumericOptions,
        combine_strands: bool,
        max_depth: u16,
    ) -> anyhow::Result<Self> {
        let mut reader = bam::IndexedReader::from_path(in_bam_fp)?;
        if reader_is_cram(&reader) {
            if let Some(reference_fp) = reference_fp {
                reader.set_reference(reference_fp)?;
                reader.set_cram_options(
                    htslib::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS,
                    htslib::sam_fields_SAM_FLAG
                        | htslib::sam_fields_SAM_RNAME
                        | htslib::sam_fields_SAM_POS
                        | htslib::sam_fields_SAM_MAPQ
                        | htslib::sam_fields_SAM_CIGAR
                        | htslib::sam_fields_SAM_SEQ
                        | htslib::sam_fields_SAM_AUX,
                )?;
            } else {
                bail!("CRAM input requires reference")
            }
        };

        let per_base_thresholds = hash_map! {
            DnaBase::A => base_thresholds[DnaBase::A as usize],
            DnaBase::C => base_thresholds[DnaBase::C as usize],
            DnaBase::G => base_thresholds[DnaBase::G as usize],
            DnaBase::T => base_thresholds[DnaBase::T as usize],
        };
        let per_mod_thresholds = mod_code_thresholds
            .iter()
            .copied()
            .collect::<HashMap<ModCodeRepr, f32>>();
        let caller = MultipleThresholdModCaller::new(
            per_base_thresholds,
            per_mod_thresholds,
            default_threshold,
        );
        Ok(Self {
            reader,
            motif_bases,
            caller,
            pileup_numeric_options,
            combine_strands,
            max_depth,
        })
    }
}
impl PileupWorker for GenericPileupWorker {
    fn process(
        &mut self,
        chrom_coordinates: ChromCoordinates,
        mut pileup_space: ModBasePileup2,
    ) -> anyhow::Result<ModBasePileup2> {
        let mut erred_records = 0usize;
        let chrom_tid = chrom_coordinates.chrom_tid;
        let start_pos = chrom_coordinates.start_pos;
        let end_pos = chrom_coordinates.end_pos;

        let width = end_pos
            .checked_sub(start_pos)
            .ok_or_else(|| anyhow!("interval end before start"))?
            as usize;

        let chrom_name =
            String::from_utf8_lossy(self.reader.header().tid2name(chrom_tid))
                .to_string();

        self.reader.fetch(FetchDefinition::Region(
            chrom_tid as i32,
            start_pos as i64,
            end_pos as i64,
        ))?;
        let records = self
            .reader
            .records()
            .filter_ok(|record| record.tid() >= 0i32)
            .filter_ok(|record| record_is_primary(record))
            // TODO: Capture errors here. Also check for partition-tag
            .filter_map(|res| res.ok());

        let mut chrom_features: FxHashMap<PositionStrand, Tally2> =
            FxHashMap::default();
        let mut add_to_tally = |position_strand: PositionStrand,
                                call: Call,
                                motif_info: Option<&MotifInfo>,
                                motif_idxs: u8| {
            let call = match motif_info.map(|x| x.primary_base) {
                Some(x) if call.matches_dna_base(&x) => call,
                Some(_x) => match call {
                    Call::Delete => call,
                    Call::Filtered(primary_base)
                    | Call::NoCall(primary_base)
                    | Call::CanonicalCall { primary_base, .. }
                    | Call::ModifiedCall { primary_base, .. } => {
                        Call::NoCall(primary_base)
                    }
                },
                None => call,
            };
            let position_strand = match motif_info {
                Some(motif_info) if self.combine_strands => {
                    let (rpos, strand) = position_strand;
                    if strand == Strand::Negative {
                        (
                            rpos.saturating_sub(
                                (motif_info.reverse_offset
                                    - motif_info.forward_offset)
                                    as u32,
                            ),
                            Strand::Positive,
                        )
                    } else {
                        position_strand
                    }
                }
                _ => position_strand,
            };

            chrom_features
                .entry(position_strand)
                .or_insert_with(Tally2::default)
                .add_call(call, motif_idxs, self.max_depth);
        };

        let mut mod_pos = Option::<usize>::None;
        let mut canonical_base = Option::<DnaBase>::None;
        let mut pos_base_mod_call = Option::<BaseModCall>::None;
        let mut mod_strand = Option::<Strand>::None;
        'records: for record in records {
            let reverse = record.is_reverse();
            let record_strand = if record.is_reverse() {
                Strand::Negative
            } else {
                Strand::Positive
            };
            let Ok(mut modbase_iter) = record.basemods_position_iter() else {
                erred_records = erred_records.saturating_add(1);
                continue 'records;
            };

            let mm_tag_infos = MmTagInfo::from_record(&record)?;
            let (bases_to_codes, implicit_bases) =
                get_base_codes_and_implicits(&mm_tag_infos);

            let Ok(_) = update_mods_iter2(
                &mut modbase_iter,
                &mut mod_pos,
                &mut canonical_base,
                &mut pos_base_mod_call,
                &mut mod_strand,
                reverse,
                &self.caller,
            ) else {
                erred_records = erred_records.saturating_add(1);
                continue 'records;
            };

            let aligned_pairs_iter = record
                .aligned_pairs_full()
                .filter_map(|pair| {
                    let qpos = pair[0].and_then(|x| {
                        if x < 0 {
                            erred_records = erred_records.saturating_add(1);
                            return None;
                        } else {
                            Some(x as usize)
                        }
                    });
                    let r_pos = pair[1];
                    match r_pos {
                        None => None,
                        Some(pos) if pos < 0 => None,
                        Some(pos) => {
                            let pos = pos as u32;
                            if pos >= start_pos && pos < end_pos {
                                Some((
                                    qpos,
                                    pos.checked_sub(start_pos).unwrap(),
                                ))
                            } else {
                                None
                            }
                        }
                    }
                })
                .filter_map(|(qpos, rpos)| {
                    match &chrom_coordinates.focus_positions {
                        FocusPositions2::MotifMask { mask, num_motifs } => {
                            let st = (rpos * 2 * (*num_motifs as u32))
                                + (*num_motifs * reverse as u8) as u32;
                            let st = st as usize;
                            let end = st + (*num_motifs as usize);
                            let bs = &mask[st..end];
                            debug_assert_eq!(
                                bs.len(),
                                *num_motifs as usize,
                                "bs:{bs:?} st:{st} end:{end} \
                                 num_motifs:{num_motifs}"
                            );
                            bs.first_one().map(|idx| {
                                (
                                    qpos,
                                    rpos,
                                    Some(&self.motif_bases[idx]),
                                    indices_to_byte(bs),
                                )
                            })
                        }
                        FocusPositions2::AllPositions => {
                            Some((qpos, rpos, Option::<&MotifInfo>::None, 0u8))
                        }
                        FocusPositions2::MaskedPositions { mask: _ } => {
                            todo!("unreachable")
                        }
                    }
                });
            'pileup: for (qpos, rpos, ref_base, motif_idxs) in
                aligned_pairs_iter
            {
                match (qpos, mod_pos) {
                    (Some(q), Some(mp)) if q == mp => {
                        debug_assert!(canonical_base.is_some());
                        debug_assert!(pos_base_mod_call.is_some());
                        debug_assert!(mod_strand.is_some());

                        let read_primary_base = canonical_base.unwrap();
                        let call = Call::from_basemodcall(
                            pos_base_mod_call.unwrap(),
                            read_primary_base,
                            &bases_to_codes,
                        );

                        add_to_tally(
                            (rpos, mod_strand.unwrap()),
                            call,
                            ref_base,
                            motif_idxs,
                        );

                        let Ok(_) = update_mods_iter2(
                            &mut modbase_iter,
                            &mut mod_pos,
                            &mut canonical_base,
                            &mut pos_base_mod_call,
                            &mut mod_strand,
                            reverse,
                            &self.caller,
                        ) else {
                            erred_records = erred_records.saturating_add(1);
                            continue 'records;
                        };
                        continue 'pileup;
                    }
                    (Some(q), Some(mp)) if q < mp => {
                        let base = {
                            let Ok(tmp) = DnaBase::try_from(record.seq()[q])
                            else {
                                erred_records = erred_records.saturating_add(1);
                                continue 'records;
                            };
                            if record.is_reverse() {
                                tmp.complement()
                            } else {
                                tmp
                            }
                        };
                        if implicit_bases.contains(&base) {
                            add_to_tally(
                                (rpos, record_strand),
                                Call::CanonicalCall {
                                    primary_base: base,
                                    mod_codes: bases_to_codes
                                        .get(&base)
                                        .cloned()
                                        .unwrap_or_else(Vec::new),
                                },
                                ref_base,
                                motif_idxs,
                            );
                        } else {
                            add_to_tally(
                                (rpos, record_strand),
                                Call::NoCall(base),
                                ref_base,
                                motif_idxs,
                            );
                        }
                    }
                    (Some(q), Some(mp)) if q > mp => {
                        mod_pos = None;
                        canonical_base = None;
                        pos_base_mod_call = None;
                        mod_strand = None;
                        'overran: while let Some(r) = modbase_iter.next() {
                            let Ok((pos, codes)) = r else {
                                erred_records = erred_records.saturating_add(1);
                                continue 'records;
                            };
                            let pos = pos as usize;
                            if q > pos {
                                continue 'overran;
                            } else {
                                let probs = codes
                                    .iter()
                                    .map(|hts_code| {
                                        let mod_code = ModCodeRepr::from(
                                            hts_code.modified_base,
                                        );
                                        let prob = qual_to_prob(hts_code.qual);
                                        (mod_code, prob)
                                    })
                                    .collect();
                                let Ok(can_base) =
                                    DnaBase::try_from(codes[0].canonical_base)
                                else {
                                    erred_records =
                                        erred_records.saturating_add(1);
                                    continue 'records;
                                };
                                let Ok(mod_tag_strand) =
                                    Strand::try_from(codes[0].strand)
                                else {
                                    erred_records =
                                        erred_records.saturating_add(1);
                                    continue 'records;
                                };
                                let can_base = match mod_tag_strand {
                                    Strand::Positive => can_base,
                                    Strand::Negative => can_base.complement(),
                                };
                                let Ok(pos_mod_strand) = duplex_aware_strand(
                                    mod_tag_strand,
                                    reverse,
                                ) else {
                                    erred_records =
                                        erred_records.saturating_add(1);
                                    continue 'records;
                                };
                                let bmp = BaseModProbs::new(probs, false);
                                let call = self.caller.call(&can_base, &bmp);

                                if q == pos {
                                    add_to_tally(
                                        (rpos, pos_mod_strand),
                                        Call::from_basemodcall(
                                            call,
                                            can_base,
                                            &bases_to_codes,
                                        ),
                                        ref_base,
                                        motif_idxs,
                                    );
                                    mod_pos = Some(pos);
                                    canonical_base = Some(can_base);
                                    pos_base_mod_call = Some(call);
                                    mod_strand = Some(pos_mod_strand);
                                    break 'overran;
                                } else {
                                    assert!(pos > q);
                                    let base = {
                                        let tmp =
                                            DnaBase::try_from(record.seq()[q])
                                                .unwrap();
                                        if record.is_reverse() {
                                            tmp.complement()
                                        } else {
                                            tmp
                                        }
                                    };
                                    if implicit_bases.contains(&base) {
                                        add_to_tally(
                                            (rpos, record_strand),
                                            Call::CanonicalCall {
                                                primary_base: base,
                                                mod_codes: bases_to_codes
                                                    .get(&base)
                                                    .cloned()
                                                    .unwrap(),
                                            },
                                            ref_base,
                                            motif_idxs,
                                        );
                                    } else {
                                        add_to_tally(
                                            (rpos, record_strand),
                                            Call::NoCall(base),
                                            ref_base,
                                            motif_idxs,
                                        );
                                    }
                                    mod_pos = Some(pos);
                                    canonical_base = Some(can_base);
                                    pos_base_mod_call = Some(call);
                                    mod_strand = Some(pos_mod_strand);
                                    break 'overran;
                                }
                            }
                        }
                        continue 'pileup;
                    }
                    (None, _) => {
                        add_to_tally(
                            (rpos, record_strand),
                            Call::Delete,
                            ref_base,
                            motif_idxs,
                        );
                    }
                    (Some(q), None) => {
                        let base = {
                            let tmp =
                                DnaBase::try_from(record.seq()[q]).unwrap();
                            if record.is_reverse() {
                                tmp.complement()
                            } else {
                                tmp
                            }
                        };
                        if implicit_bases.contains(&base) {
                            add_to_tally(
                                (rpos, record_strand),
                                Call::CanonicalCall {
                                    primary_base: base,
                                    mod_codes: bases_to_codes
                                        .get(&base)
                                        .cloned()
                                        .unwrap(),
                                },
                                ref_base,
                                motif_idxs,
                            );
                        } else {
                            add_to_tally(
                                (rpos, record_strand),
                                Call::NoCall(base),
                                ref_base,
                                motif_idxs,
                            );
                        }
                    }
                    (Some(_), Some(_)) => unreachable!(),
                }
            }
        }

        let combine_mods = match self.pileup_numeric_options {
            PileupNumericOptions::Combine => true,
            _ => false,
        };
        let position_feature_counts = chrom_features
            .into_iter()
            .sorted_by(|((x, a), _), ((y, b), _)| match x.cmp(y) {
                Ordering::Equal => a.cmp(b),
                o @ _ => o,
            })
            .flat_map(|((ref_pos, strand), tally)| {
                tally.into_counts(
                    start_pos,
                    ref_pos,
                    combine_mods,
                    if self.combine_strands { '.' } else { strand.to_char() },
                )
            })
            .filter(|x| x.is_valid())
            .collect::<Vec<PileupFeatureCounts2>>();

        pileup_space.chrom_name = chrom_name;
        pileup_space.interval_width = width;
        pileup_space.position_feature_counts = position_feature_counts;
        pileup_space.failed_records = erred_records;
        Ok(pileup_space)
    }
}

pub(super) struct DnaAllContext {}
pub(super) struct DnaCytosineCombine {}
pub(super) struct DnaCpGCombineStrands {}
pub(super) struct Dynamic {}
pub(super) struct DynamicModScore {}
pub(super) struct BayesModScore {}

pub(super) const DNA_N_FEATURES: usize = 10usize;
// G | T counts are offset 0
pub(super) const DELETE_OFFSET: usize = 1usize;
pub(super) const NO_CALL_OFFSET: usize = 2usize;
pub(super) const CAN_C_OFFSET: usize = 3usize;
pub(super) const FILT_C_OFFSET: usize = 4usize;
pub(super) const METH_C_OFFSET: usize = 5usize;
pub(super) const OTHER_C_OFFSET: usize = 6usize;
pub(super) const FILT_A_OFFSET: usize = 7usize;
pub(super) const CAN_A_OFFSET: usize = 8usize;
pub(super) const METH_A_OFFSET: usize = 9usize;
// You don't need a NO_CALL per base since we only count matches to the
// reference. pub(super) const NO_CALL_A_OFFSET: usize = 10usize;

pub(super) const DNA_N_FEATURES_C_COMBINE: usize = 6usize;
pub(super) const DNA_BASES_CYTOSINE_FIRST: [DnaBase; 4] =
    [DnaBase::C, DnaBase::A, DnaBase::T, DnaBase::G];

pub(super) const HPTAG: SamTag = SamTag { inner: [b'H', b'P'] };
const PHASED_OFFSETS: &'static [usize] = &[0usize, 1, 2];
const UNPHASED_OFFSET: &'static [usize] = &[0usize];

// Dyn Offsets
// DIff = 0
// Delete = 1
// NOCall = 2
const DYN_FILTERED: usize = 3usize;
const DYN_CAN_A: usize = 4usize;
const DYN_CAN_C: usize = 5usize;
const DYN_CAN_G: usize = 6usize;
const DYN_CAN_T: usize = 7usize;
const DYN_OTHER_MOD_A: usize = 8usize;
// const DYN_OTHER_MOD_C: usize = 9usize;
// const DYN_OTHER_MOD_G: usize = 10usize;
// const DYN_OTHER_MOD_T: usize = 11usize;
const DYN_N_CONSTANT_COUNTS: usize = 12usize;

pub(super) trait ACountsMatrix<T, const STRANDS: usize, const CHECK_DEPTH: bool>
{
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        bayes_score_percentile: f32,
    ) -> Self;
    fn reset(&mut self, width: usize, phased: bool);
    #[inline]
    fn incr_call(
        &mut self,
        mod_state: ModState,
        rpos: u32,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        if mod_state.primary_base != reference_base {
            self.incr_diff_call(
                rpos,
                mod_state.primary_base,
                reference_base,
                reverse,
                haplotype,
            );
            return;
        }

        if CHECK_DEPTH {
            if self.reached_max_depth(rpos, reverse, haplotype) {
                return;
            }
        }

        if mod_state.filtered {
            self.incr_filtered_count(
                rpos,
                mod_state.primary_base,
                reverse,
                haplotype,
            );
        } else if mod_state.modified {
            debug_assert!(!mod_state.filtered);
            self.incr_modified_count(
                rpos,
                mod_state,
                reverse,
                haplotype,
                combine_mods,
            )
        } else {
            debug_assert!(!mod_state.filtered);
            self.incr_canonical_count(
                rpos,
                mod_state,
                reference_base,
                reverse,
                haplotype,
            );
        }
    }
    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8);
    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    );
    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    );
    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    );
    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    );
    fn stride(&self, dna_mod_option: DnaModOption) -> usize;
    fn strand_width(&self) -> usize;
    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)];
    fn inner(&self) -> &[u16];
    fn reached_max_depth(
        &self,
        rpos: u32,
        reverse: bool,
        haplotype: u8,
    ) -> bool;
    fn decode(
        &self,
        start_pos: u32,
        mod_code_op: DnaModOption,
        phased: bool,
    ) -> Vec<PileupFeatureCounts2> {
        let offsets = if phased { PHASED_OFFSETS } else { UNPHASED_OFFSET };
        offsets
            .iter()
            .flat_map(|&offset| {
                let pos_start = offset * (self.strand_width() * STRANDS);
                let pos_end = pos_start + self.strand_width();
                let neg_start = pos_end;
                let neg_end = neg_start + self.strand_width();
                self.decode_inner(
                    start_pos,
                    mod_code_op,
                    pos_start..pos_end,
                    neg_start..neg_end,
                )
            })
            .collect()
    }

    fn decode_inner(
        &self,
        start_pos: u32,
        mod_code_op: DnaModOption,
        pos_range: Range<usize>,
        neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2>;
}

pub(super) struct CountsMatrix {
    strand_width: usize,
    inner: Vec<u16>,
    mod_codes: Vec<(DnaBase, ModCodeRepr)>,
    motif_offset: u32,
    max_depth: u16,
}

impl ACountsMatrix<DnaAllContext, 2, false> for CountsMatrix {
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        _bayes_score_percentile: f32,
    ) -> Self {
        let strand_width = width * DNA_N_FEATURES;
        let size = if phased {
            strand_width * 2 * 3 // 2 for each strand, x3 for HP1, HP2, unphased
        } else {
            strand_width * 2 // 2 for each strand
        };
        let inner = vec![0u16; size];
        Self { strand_width, inner, mod_codes, motif_offset, max_depth }
    }

    fn reset(&mut self, width: usize, phased: bool) {
        self.inner.iter_mut().for_each(|x| *x = 0u16);
        let strand_width = width * DNA_N_FEATURES;
        let size = if phased {
            strand_width * 2 * 3 // 2 for each strand, x3 for HP1, HP2, unphased
        } else {
            strand_width * 2 // 2 for each strand
        };
        self.strand_width = strand_width;
        self.inner.resize(size, 0u16);
    }

    #[inline]
    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        let offset = calc_offset::<DNA_N_FEATURES, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        self.inner[offset + DELETE_OFFSET] =
            self.inner[offset + DELETE_OFFSET].saturating_add(1);
    }

    #[inline]
    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let base = mod_state.primary_base;
        if base != reference_base {
            return;
        }
        let offset = calc_offset::<DNA_N_FEATURES, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match base {
            DnaBase::A => {
                self.inner[offset + CAN_A_OFFSET] =
                    self.inner[offset + CAN_A_OFFSET].saturating_add(1);
            }
            DnaBase::C => {
                self.inner[offset + CAN_C_OFFSET] =
                    self.inner[offset + CAN_C_OFFSET].saturating_add(1);
            }
            DnaBase::G => {}
            DnaBase::T => {}
        }
    }

    #[inline]
    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        let base = mod_state.primary_base;
        let mod_code_repr = mod_state.mod_code;
        let offset = calc_offset::<DNA_N_FEATURES, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match base {
            DnaBase::A => {
                if combine_mods || mod_code_repr == SIX_METHYL_ADENINE {
                    self.inner[offset + METH_A_OFFSET] =
                        self.inner[offset + METH_A_OFFSET].saturating_add(1);
                } else {
                    self.inner[offset + OTHER_C_OFFSET] =
                        self.inner[offset + OTHER_C_OFFSET].saturating_add(1);
                }
            }
            DnaBase::C => {
                if combine_mods || mod_code_repr == METHYL_CYTOSINE {
                    self.inner[offset + METH_C_OFFSET] =
                        self.inner[offset + METH_C_OFFSET].saturating_add(1);
                } else {
                    self.inner[offset + OTHER_C_OFFSET] =
                        self.inner[offset + OTHER_C_OFFSET].saturating_add(1);
                }
            }
            DnaBase::G => {}
            DnaBase::T => {}
        }
    }

    #[inline]
    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let offset = calc_offset::<DNA_N_FEATURES, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match base {
            DnaBase::A => {
                self.inner[offset + FILT_A_OFFSET] =
                    self.inner[offset + FILT_A_OFFSET].saturating_add(1);
            }
            DnaBase::C => {
                self.inner[offset + FILT_C_OFFSET] =
                    self.inner[offset + FILT_C_OFFSET].saturating_add(1);
            }
            DnaBase::G => {}
            DnaBase::T => {}
        }
    }

    #[inline]
    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let offset = calc_offset::<DNA_N_FEATURES, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        if base == reference_base {
            self.inner[offset + NO_CALL_OFFSET] =
                self.inner[offset + NO_CALL_OFFSET].saturating_add(1);
        } else {
            self.inner[offset] = self.inner[offset].saturating_add(1);
        }
    }

    fn strand_width(&self) -> usize {
        self.strand_width
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        &self.mod_codes
    }

    #[inline]
    fn reached_max_depth(
        &self,
        _rpos: u32,
        _reverse: bool,
        _haplotype: u8,
    ) -> bool {
        todo!("unreachable")
    }

    fn stride(&self, dna_mod_option: DnaModOption) -> usize {
        match dna_mod_option {
            DnaModOption::Other(_) => 3,
            DnaModOption::Combine | DnaModOption::Single => 2,
        }
    }

    #[inline]
    fn decode_inner(
        &self,
        start_pos: u32,
        dna_mod_option: DnaModOption,
        pos_range: Range<usize>,
        neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        let pos_strand = &self.inner[pos_range];
        let neg_strand = &self.inner[neg_range];
        assert_eq!(pos_strand.len(), neg_strand.len());

        let (mod_code_op, methyl_code) = match dna_mod_option {
            DnaModOption::Other(mod_code_repr) => {
                (Some(mod_code_repr), METHYL_CYTOSINE)
            }
            DnaModOption::Combine => (None, ANY_CYTOSINE),
            DnaModOption::Single => (None, METHYL_CYTOSINE),
        };
        slice_to_counts_dna_all_context(
            pos_strand,
            start_pos,
            '+',
            methyl_code,
            mod_code_op,
        )
        .zip(slice_to_counts_dna_all_context(
            neg_strand,
            start_pos,
            '-',
            methyl_code,
            mod_code_op,
        ))
        .flat_map(|(pos, neg)| [pos, neg])
        .collect()
    }
    fn inner(&self) -> &[u16] {
        todo!()
    }
}

impl ACountsMatrix<DnaCytosineCombine, 2, false> for CountsMatrix {
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        _bayes_score_percentile: f32,
    ) -> Self {
        let strand_width = width * DNA_N_FEATURES_C_COMBINE;
        let size = if phased {
            strand_width * 2 * 3 // 2 for each strand, x3 for HP1, HP2, unphased
        } else {
            strand_width * 2 // 2 for each strand
        };
        let inner = vec![0u16; size];
        Self { strand_width, inner, mod_codes, motif_offset, max_depth }
    }

    fn reset(&mut self, width: usize, phased: bool) {
        let strand_width = width * DNA_N_FEATURES_C_COMBINE;
        self.inner.iter_mut().for_each(|x| *x = 0u16);
        let size = if phased {
            strand_width * 2 * 3 // 2 for each strand, x3 for HP1, HP2, unphased
        } else {
            strand_width * 2 // 2 for each strand
        };
        self.strand_width = strand_width;
        self.inner.resize(size, 0u16);
    }

    #[inline]
    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        let offset = calc_offset::<DNA_N_FEATURES_C_COMBINE, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        self.inner[offset + DELETE_OFFSET] =
            self.inner[offset + DELETE_OFFSET].saturating_add(1);
    }

    #[inline]
    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        _reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let base = mod_state.primary_base;
        let offset = calc_offset::<DNA_N_FEATURES_C_COMBINE, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match base {
            DnaBase::C => {
                self.inner[offset + CAN_C_OFFSET] =
                    self.inner[offset + CAN_C_OFFSET].saturating_add(1);
            }
            // Increase diff count
            _ => self.inner[offset] = self.inner[offset].saturating_add(1),
        }
    }

    #[inline]
    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        _combine_mods: bool,
    ) {
        let canonical_base = mod_state.primary_base;
        let mod_code = mod_state.mod_code;
        let offset = calc_offset::<DNA_N_FEATURES_C_COMBINE, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match canonical_base {
            DnaBase::C => {
                if mod_code == METHYL_CYTOSINE
                    || mod_code == HYDROXY_METHYL_CYTOSINE
                {
                    self.inner[offset + METH_C_OFFSET] =
                        self.inner[offset + METH_C_OFFSET].saturating_add(1);
                }
            }
            _ => {}
        }
    }

    #[inline]
    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let offset = calc_offset::<DNA_N_FEATURES_C_COMBINE, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match canonical_base {
            DnaBase::C => {
                self.inner[offset + FILT_C_OFFSET] =
                    self.inner[offset + FILT_C_OFFSET];
            }
            _ => {}
        }
    }

    fn strand_width(&self) -> usize {
        self.strand_width
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        &self.mod_codes
    }

    fn reached_max_depth(
        &self,
        _rpos: u32,
        _reverse: bool,
        _haplotype: u8,
    ) -> bool {
        unreachable!()
    }

    fn stride(&self, _dna_mod_option: DnaModOption) -> usize {
        1
    }

    #[inline]
    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        _ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let offset = calc_offset::<DNA_N_FEATURES_C_COMBINE, 2>(
            rpos,
            self.strand_width,
            reverse,
            haplotype,
        );
        match base {
            DnaBase::C => {
                self.inner[offset + NO_CALL_OFFSET] =
                    self.inner[offset + NO_CALL_OFFSET].saturating_add(1)
            }
            _ => self.inner[offset] = self.inner[offset].saturating_add(1),
        }
    }

    #[inline]
    fn decode_inner(
        &self,
        start_pos: u32,
        _mod_code_op: DnaModOption,
        pos_range: Range<usize>,
        neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        let pos_strand = &self.inner[pos_range];
        let neg_strand = &self.inner[neg_range];
        assert_eq!(pos_strand.len(), neg_strand.len());

        slice_to_counts_dna_c_combine(pos_strand, start_pos, '+')
            .zip(slice_to_counts_dna_c_combine(neg_strand, start_pos, '-'))
            .flat_map(|(pos, neg)| [pos, neg])
            .collect()
    }

    fn inner(&self) -> &[u16] {
        todo!()
    }
}

impl ACountsMatrix<DnaCpGCombineStrands, 1, false> for CountsMatrix {
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        _bayes_score_percentile: f32,
    ) -> Self {
        let strand_width = width * DNA_N_FEATURES;
        let size = if phased {
            strand_width * 3 // 2 for each strand, x3 for HP1, HP2, unphased
        } else {
            strand_width
        };
        let inner = vec![0u16; size];
        Self { strand_width, inner, mod_codes, motif_offset, max_depth }
    }

    fn reset(&mut self, width: usize, phased: bool) {
        self.inner.iter_mut().for_each(|x| *x = 0u16);
        let strand_width = width * DNA_N_FEATURES;
        let size = if phased {
            strand_width * 3 // x3 for HP1, HP2, unphased
        } else {
            strand_width
        };
        self.strand_width = strand_width;
        self.inner.resize(size, 0u16);
    }

    #[inline]
    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        let rpos = if reverse { rpos.saturating_sub(1) } else { rpos };
        let offset = calc_offset::<DNA_N_FEATURES, 1>(
            rpos,
            self.strand_width,
            false,
            haplotype,
        );
        self.inner[offset + DELETE_OFFSET] =
            self.inner[offset + DELETE_OFFSET].saturating_add(1);
    }

    #[inline]
    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        // base: DnaBase,
        _reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let base = mod_state.primary_base;
        let rpos = if reverse { rpos.saturating_sub(1) } else { rpos };
        let offset = calc_offset::<DNA_N_FEATURES, 1>(
            rpos,
            self.strand_width,
            false,
            haplotype,
        );
        match base {
            DnaBase::C => {
                assert!(
                    (offset + METH_C_OFFSET) < self.inner.len(),
                    "[incr_canonical_count] offset: {offset}, rpos: {rpos}, \
                     strand_width: {}, reverse: {reverse}, haplotype: \
                     {haplotype}",
                    self.strand_width
                );
                self.inner[offset + CAN_C_OFFSET] =
                    self.inner[offset + CAN_C_OFFSET].saturating_add(1);
            }
            _ => {}
        }
    }

    #[inline]
    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        let canonical_base = mod_state.primary_base;
        let mod_code = mod_state.mod_code;
        let rpos = if reverse { rpos.saturating_sub(1) } else { rpos };
        let offset = calc_offset::<DNA_N_FEATURES, 1>(
            rpos,
            self.strand_width,
            false,
            haplotype,
        );
        match canonical_base {
            DnaBase::C => {
                if mod_code == METHYL_CYTOSINE || combine_mods {
                    debug_assert!(
                        (offset + METH_C_OFFSET) < self.inner.len(),
                        "[incr_modified_count] offset: {offset}, rpos: \
                         {rpos}, strand_width: {}, reverse: {reverse}, \
                         haplotype: {haplotype}",
                        self.strand_width
                    );
                    self.inner[offset + METH_C_OFFSET] =
                        self.inner[offset + METH_C_OFFSET].saturating_add(1);
                } else {
                    self.inner[offset + OTHER_C_OFFSET] =
                        self.inner[offset + OTHER_C_OFFSET].saturating_add(1);
                }
            }
            _ => {}
        }
    }

    #[inline]
    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let rpos = if reverse { rpos.saturating_sub(1) } else { rpos };
        let offset = calc_offset::<DNA_N_FEATURES, 1>(
            rpos,
            self.strand_width,
            false,
            haplotype,
        );
        match canonical_base {
            DnaBase::C => {
                self.inner[offset + FILT_C_OFFSET] =
                    self.inner[offset + FILT_C_OFFSET].saturating_add(1);
            }
            _ => {}
        }
    }

    #[inline]
    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        _ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let rpos = if reverse { rpos.saturating_sub(1) } else { rpos };
        let offset = calc_offset::<DNA_N_FEATURES, 1>(
            rpos,
            self.strand_width,
            false,
            haplotype,
        );
        match base {
            DnaBase::C => {
                self.inner[offset + NO_CALL_OFFSET] =
                    self.inner[offset + NO_CALL_OFFSET].saturating_add(1);
            }
            _ => {
                self.inner[offset] = self.inner[offset].saturating_add(1);
            }
        }
    }

    fn strand_width(&self) -> usize {
        self.strand_width
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        &self.mod_codes
    }

    fn reached_max_depth(
        &self,
        _rpos: u32,
        _reverse: bool,
        _haplotype: u8,
    ) -> bool {
        unreachable!()
    }

    fn stride(&self, dna_mod_option: DnaModOption) -> usize {
        match dna_mod_option {
            DnaModOption::Other(_) => 3,
            DnaModOption::Combine | DnaModOption::Single => 2,
        }
    }

    #[inline]
    fn decode_inner(
        &self,
        start_pos: u32,
        mod_code_op: DnaModOption,
        pos_range: Range<usize>,
        _neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        let (mod_code_op, methyl_code) = match mod_code_op {
            DnaModOption::Other(mod_code_repr) => {
                (Some(mod_code_repr), METHYL_CYTOSINE)
            }
            DnaModOption::Single => (None, METHYL_CYTOSINE),
            DnaModOption::Combine => (None, ANY_CYTOSINE),
        };
        slice_to_counts_dna_all_context(
            &self.inner[pos_range],
            start_pos,
            '.',
            methyl_code,
            mod_code_op,
        )
        .collect()
    }

    fn inner(&self) -> &[u16] {
        todo!()
    }
}

impl<const STRANDS: usize, const CHECK_DEPTH: bool>
    ACountsMatrix<Dynamic, STRANDS, CHECK_DEPTH> for CountsMatrix
{
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        _bayes_score_percentile: f32,
    ) -> Self {
        // N <- n_modified_bases
        // [N_diff, N_delete, N_nocall, N_canonical{A,C,G,T},
        // N_filtered{A,C,G,T}, N_mod{**mod_codes},
        // N_nocall{len(mod_codes)}]
        let strand_width = (DYN_N_CONSTANT_COUNTS + mod_codes.len()) * width;
        let size = if phased {
            strand_width * STRANDS * 3 // *STRANDS for each strand, x3 for HP1,
                                       // HP2, unphased
        } else {
            strand_width * STRANDS // *STRANDS for each strand
        };
        let inner = vec![0u16; size];
        Self { strand_width, inner, mod_codes, motif_offset, max_depth }
    }

    fn reset(&mut self, width: usize, phased: bool) {
        self.inner.iter_mut().for_each(|x| *x = 0u16);
        let strand_width =
            (DYN_N_CONSTANT_COUNTS + self.mod_codes.len()) * width;
        let size = if phased {
            strand_width * STRANDS * 3 // *STRANDS for each strand, x3 for HP1,
                                       // HP2, unphased
        } else {
            strand_width * STRANDS // *STRANDS for each strand
        };
        self.strand_width = strand_width;
        self.inner.resize(size, 0u16);
    }

    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        if <CountsMatrix as ACountsMatrix<Dynamic, STRANDS, CHECK_DEPTH>>::reached_max_depth(self, rpos, reverse, haplotype) {
            return;
        }

        let offset = calc_offset_dyn::<STRANDS>(
            rpos,
            self.strand_width,
            DYN_N_CONSTANT_COUNTS + self.mod_codes.len(),
            reverse,
            haplotype,
        );
        assert!(offset + DELETE_OFFSET < self.inner.len());
        self.inner[offset + DELETE_OFFSET] =
            self.inner[offset + DELETE_OFFSET].saturating_add(1);
    }

    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let base = mod_state.primary_base;
        if base != reference_base {
            return;
        }
        let rpos =
            if reverse { rpos.saturating_sub(self.motif_offset) } else { rpos };
        let offset = calc_offset_dyn::<STRANDS>(
            rpos,
            self.strand_width,
            DYN_N_CONSTANT_COUNTS + self.mod_codes.len(),
            reverse,
            haplotype,
        );
        let base_offset = match base {
            DnaBase::A => DYN_CAN_A,
            DnaBase::C => DYN_CAN_C,
            DnaBase::G => DYN_CAN_G,
            DnaBase::T => DYN_CAN_T,
        };
        assert!(offset + base_offset < self.inner.len());
        self.inner[offset + base_offset] =
            self.inner[offset + base_offset].saturating_add(1);
    }

    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        let canonical_base = mod_state.primary_base;
        let mod_code = mod_state.mod_code;
        let rpos =
            if reverse { rpos.saturating_sub(self.motif_offset) } else { rpos };
        let offset = calc_offset_dyn::<STRANDS>(
            rpos,
            self.strand_width,
            DYN_N_CONSTANT_COUNTS + self.mod_codes.len(),
            reverse,
            haplotype,
        );
        let mod_offset = if combine_mods {
            canonical_base as usize + DYN_N_CONSTANT_COUNTS
        } else {
            self.mod_codes
                .iter()
                .position(|(_b, c)| c == &mod_code)
                .map(|p| p + DYN_N_CONSTANT_COUNTS)
                .unwrap_or(DYN_OTHER_MOD_A + canonical_base as usize)
        };
        debug_assert!(
            offset + mod_offset < self.inner.len(),
            "STRANDS {STRANDS}"
        );
        self.inner[offset + mod_offset] =
            self.inner[offset + mod_offset].saturating_add(1);
    }

    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        _canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        let offset = calc_offset_dyn::<STRANDS>(
            rpos,
            self.strand_width,
            DYN_N_CONSTANT_COUNTS + self.mod_codes.len(),
            reverse,
            haplotype,
        );
        assert!(offset + DYN_FILTERED < self.inner.len());
        self.inner[offset + DYN_FILTERED] =
            self.inner[offset + DYN_FILTERED].saturating_add(1);
    }

    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        if <CountsMatrix as ACountsMatrix<Dynamic, STRANDS, CHECK_DEPTH>>::reached_max_depth(self, rpos, reverse, haplotype) {
            return;
        }
        let offset = calc_offset_dyn::<STRANDS>(
            rpos,
            self.strand_width,
            DYN_N_CONSTANT_COUNTS + self.mod_codes.len(),
            reverse,
            haplotype,
        );
        if base == ref_base {
            self.inner[offset + NO_CALL_OFFSET] =
                self.inner[offset + NO_CALL_OFFSET].saturating_add(1);
        } else {
            self.inner[offset] = self.inner[offset].saturating_add(1);
        }
    }

    fn strand_width(&self) -> usize {
        self.strand_width
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        &self.mod_codes
    }

    fn reached_max_depth(
        &self,
        rpos: u32,
        reverse: bool,
        haplotype: u8,
    ) -> bool {
        let rpos =
            if reverse { rpos.saturating_sub(self.motif_offset) } else { rpos };
        let offset = calc_offset_dyn::<STRANDS>(
            rpos,
            self.strand_width,
            DYN_N_CONSTANT_COUNTS + self.mod_codes.len(),
            reverse,
            haplotype,
        );
        let coverage = self.inner
            [offset..(offset + DYN_N_CONSTANT_COUNTS + self.mod_codes.len())]
            .iter()
            .copied()
            .reduce(|a, b| a.saturating_add(b))
            .unwrap_or(0u16);
        coverage >= self.max_depth
    }

    fn stride(&self, _dna_mod_option: DnaModOption) -> usize {
        self.mod_codes.len()
    }

    fn decode_inner(
        &self,
        start_pos: u32,
        _mod_code_op: DnaModOption,
        pos_range: Range<usize>,
        neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        if STRANDS == 2 {
            let pos_strand = &self.inner[pos_range];
            let neg_strand = &self.inner[neg_range];
            assert_eq!(pos_strand.len(), neg_strand.len());
            slice_to_counts_dynamic(pos_strand, start_pos, '+', &self.mod_codes)
                .zip(slice_to_counts_dynamic(
                    neg_strand,
                    start_pos,
                    '-',
                    &self.mod_codes,
                ))
                .flat_map(|(pos, neg)| [pos, neg])
                .collect()
        } else {
            let pos_strand = &self.inner[pos_range];
            slice_to_counts_dynamic(pos_strand, start_pos, '.', &self.mod_codes)
                .collect()
        }
    }

    fn inner(&self) -> &[u16] {
        &self.inner
    }
}

pub(crate) struct KlScoreMatrix<M> {
    counts_matrix: M,
    /// per position (total_evidence, per_class_evidence,
    /// per_class_marginal_logprob)
    probs: Vec<half::f16>,
    num_reads: Vec<u16>,
    n_mods_per_base: [usize; 4],
    strand_width: usize,
    mod_codes: Vec<(DnaBase, ModCodeRepr)>,
    n_mods_per_position: SmallCounts,
    max_codes_per_base: usize,
}

// #[inline]
// fn calc_strand_width(width: usize, max_codes_per_base: usize) -> usize {
//     let terms_per_position = max_codes_per_base + 1usize;
//     // per class evidence and marginal logprob and total evidence
//     (terms_per_position * 2 + 1) * width
// }

impl<M> KlScoreMatrix<M> {
    fn calc_strand_width(width: usize, max_codes_per_base: usize) -> usize {
        let terms_per_position = max_codes_per_base + 1usize;
        // per class evidence and marginal logprob and total evidence
        (terms_per_position * 2 + 1) * width
    }

    #[inline]
    fn calc_width(&self) -> usize {
        assert!(self.max_codes_per_base > 0);
        self.strand_width / ((2 * self.max_codes_per_base) + 3)
    }

    fn index_for_code(
        &self,
        mod_code: ModCodeRepr,
        primary_base: DnaBase,
    ) -> usize {
        self.mod_codes
            .iter()
            .filter(|(b, _)| *b == primary_base)
            .enumerate()
            .find_map(|(i, (_, c))| if *c == mod_code { Some(i) } else { None })
            .unwrap()
    }

    fn add_probs(&mut self, rpos: u32, reverse: bool, mod_state: ModState) {
        let terms_per_position = ((self.max_codes_per_base + 1) * 2) + 1;
        let probs_offset = (terms_per_position * (rpos as usize))
            + (self.strand_width * reverse as usize);
        let feature_count_idx =
            rpos as usize + (self.calc_width() * reverse as usize);

        assert!(feature_count_idx <= self.n_mods_per_position.len());
        assert!(probs_offset <= self.probs.len());

        let mod_count = self.n_mods_per_position[feature_count_idx]
            .value()
            .unwrap() as usize;
        assert!(mod_count > 0);
        let prior = 1f32 / (mod_count + 1) as f32;
        let mut wc = 0usize;
        let mut argmax_prob = f32::MIN;
        let mut canonical_qual = 255u8;
        let mut read_kl_term = 0f32;
        if !mod_state.inferred {
            for i in 0..mod_count {
                let mod_code = mod_state.mod_codes[i];
                let mod_qual = mod_state.mod_quals[i];
                canonical_qual = canonical_qual.saturating_sub(mod_qual);
                let p = qual_to_prob(mod_qual);
                let ratio = (p / prior).max(1e-30f32);
                let kl = p * ratio.log2();
                read_kl_term += kl;
                if p > argmax_prob {
                    wc = self.index_for_code(mod_code, mod_state.primary_base)
                        + 1; // since 0 is unmodified
                    argmax_prob = p;
                }
            }
        }
        let canonical_prob = qual_to_prob(canonical_qual);
        let can_ratio = (canonical_prob / prior).max(1e-30);
        let can_kl = canonical_prob * can_ratio.log2();
        read_kl_term += can_kl;

        if canonical_prob > argmax_prob {
            wc = 0;
            argmax_prob = canonical_prob;
        }
        let wc_one_minus_logprob =
            (1f32 - argmax_prob).clamp(1e-30f32, 1f32).log10();
        let wc_one_minus_logprob = half::f16::from_f32(wc_one_minus_logprob);
        let read_kl_term = half::f16::from_f32(read_kl_term);
        // update per class evidence
        let idx_evidence = probs_offset + wc + 1;
        self.probs[idx_evidence] += read_kl_term;
        // update per class marginal logprob
        let idx_logprob = probs_offset + mod_count + 1 + wc;
        self.probs[idx_logprob] += wc_one_minus_logprob;
        // total evidence, index is 0
        self.probs[probs_offset] += read_kl_term;
    }

    fn set_feature_count(
        &mut self,
        rpos: u32,
        reverse: bool,
        reference_base: DnaBase,
    ) {
        let offset = rpos as usize + (self.calc_width() * reverse as usize);
        assert!(
            offset < self.n_mods_per_position.len(),
            "rpos={rpos},reverse={reverse},reference_base={reference_base},\
             offset={offset},strand_width={}",
            self.strand_width
        );
        if self.n_mods_per_position[offset] == SmallValue::Unset {
            assert!(self.n_mods_per_base[reference_base as usize] > 0);
            self.n_mods_per_position
                .set_number(
                    offset,
                    self.n_mods_per_base[reference_base as usize] as u8,
                )
                .unwrap();
            // let xx = self.n_mods_per_position.get(offset).unwrap();
            assert!(self.n_mods_per_position[offset] != SmallValue::Unset);
        }
    }

    fn incr_num_reads(&mut self, rpos: u32, reverse: bool) {
        let offset = rpos as usize + (self.calc_width() * reverse as usize);
        self.num_reads[offset] = self.num_reads[offset].saturating_add(1);
        debug_assert!(self.num_reads[offset] > 0);
    }
}

impl<M: ACountsMatrix<Dynamic, 2, true>> ACountsMatrix<DynamicModScore, 2, true>
    for KlScoreMatrix<M>
{
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        _bayes_score_percentile: f32,
    ) -> Self {
        assert!(!phased);
        let codes_per_base =
            mod_codes.iter().fold(HashMap::new(), |mut agg, (base, _code)| {
                agg.entry(*base)
                    .and_modify(|x| *x = *x + 1usize)
                    .or_insert(1usize);
                agg
            });
        let n_classes = [
            codes_per_base.get(&DnaBase::A).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::C).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::G).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::T).copied().unwrap_or(0usize),
        ];
        for x in n_classes.iter() {
            assert!(*x <= 4);
        }
        let max_codes_per_base = n_classes.iter().max().copied().unwrap();
        let counts_matrix = M::new(
            width,
            false,
            mod_codes.clone(),
            motif_offset,
            max_depth,
            0f32,
        );

        let strand_width = Self::calc_strand_width(width, max_codes_per_base);
        let size = strand_width * 2; // two strands
        let probs = vec![half::f16::ZERO; size];
        let feature_counts = SmallCounts::with_len(width * 2); // 2 strands
        let num_reads = vec![0u16; width * 2];

        let this = Self {
            counts_matrix,
            probs,
            num_reads,
            n_mods_per_base: n_classes,
            strand_width,
            mod_codes,
            n_mods_per_position: feature_counts,
            max_codes_per_base,
        };
        assert_eq!(
            this.calc_width(),
            width,
            "max_codes_per_base={max_codes_per_base}, \
             strand_width={strand_width}, width={width}, \
             this.strand_width()={}",
            this.strand_width
        );
        this
    }

    fn reset(&mut self, width: usize, _phased: bool) {
        self.counts_matrix.reset(width, false);
        // reset all parts
        let strand_width =
            Self::calc_strand_width(width, self.max_codes_per_base);
        self.strand_width = strand_width;
        let size = strand_width * 2;
        self.probs.iter_mut().for_each(|x| *x = half::f16::ZERO);
        self.probs.resize(size, half::f16::ZERO);
        self.num_reads.iter_mut().for_each(|x| *x = 0u16);
        self.num_reads.resize(width * 2, 0u16);
        self.n_mods_per_position.reset(width * 2);
    }

    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        self.counts_matrix.incr_delete(rpos, reverse, haplotype);
    }

    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        // let base = mod_state.primary_base;
        // if base != reference_base {
        //     return;
        // }
        self.counts_matrix.incr_canonical_count(
            rpos,
            mod_state,
            reference_base,
            reverse,
            haplotype,
        );
        self.set_feature_count(rpos, reverse, reference_base);
        self.incr_num_reads(rpos, reverse);
        self.add_probs(rpos, reverse, mod_state);
    }

    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        self.counts_matrix.incr_modified_count(
            rpos,
            mod_state,
            reverse,
            haplotype,
            combine_mods,
        );
        self.set_feature_count(rpos, reverse, mod_state.primary_base);
        self.incr_num_reads(rpos, reverse);
        self.add_probs(rpos, reverse, mod_state);
    }

    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix.incr_filtered_count(
            rpos,
            canonical_base,
            reverse,
            haplotype,
        );
        self.incr_num_reads(rpos, reverse);
    }

    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix
            .incr_diff_call(rpos, base, ref_base, reverse, haplotype);
    }

    fn stride(&self, dna_mod_option: DnaModOption) -> usize {
        self.counts_matrix.stride(dna_mod_option)
    }

    fn strand_width(&self) -> usize {
        self.strand_width
    }

    fn reached_max_depth(
        &self,
        rpos: u32,
        reverse: bool,
        haplotype: u8,
    ) -> bool {
        self.counts_matrix.reached_max_depth(rpos, reverse, haplotype)
    }

    fn decode(
        &self,
        start_pos: u32,
        _mod_code_op: DnaModOption,
        _phased: bool,
    ) -> Vec<PileupFeatureCounts2> {
        let width = self.calc_width();
        assert_eq!(
            self.n_mods_per_position.len(),
            width * 2,
            "n_mods_per_position incorrect length"
        );
        assert_eq!(
            self.num_reads.len(),
            width * 2,
            "num reads incrorrect length"
        );
        assert_eq!(self.probs.len(), self.strand_width * 2);
        let pos_counts =
            &self.counts_matrix.inner()[0..(self.counts_matrix.strand_width())];
        let neg_counts =
            &self.counts_matrix.inner()[self.counts_matrix.strand_width()
                ..(self.counts_matrix.strand_width() * 2)];
        let pos_pfcs = slice_to_counts_dynamic(
            pos_counts,
            start_pos,
            '+',
            &self.mod_codes,
        );
        let pos_scored = AddsKlModScores::new(
            start_pos,
            self.max_codes_per_base,
            &self.probs[..self.strand_width],
            self.n_mods_per_position.slice(..width),
            &self.num_reads[..width],
            pos_pfcs,
        );
        let neg_pfcs = slice_to_counts_dynamic(
            neg_counts,
            start_pos,
            '-',
            &self.mod_codes,
        );
        let neg_scored = AddsKlModScores::new(
            start_pos,
            self.max_codes_per_base,
            &self.probs[self.strand_width..],
            self.n_mods_per_position.slice(width..),
            &self.num_reads[width..],
            neg_pfcs,
        );
        pos_scored
            .into_iter()
            .zip(neg_scored.into_iter())
            .flat_map(|(p, n)| [p, n])
            .collect()
    }

    fn decode_inner(
        &self,
        _start_pos: u32,
        _mod_code_op: DnaModOption,
        _pos_range: Range<usize>,
        _neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        todo!()
    }

    fn inner(&self) -> &[u16] {
        todo!()
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        &self.mod_codes
    }
}

fn slice_to_counts_dynamic<'a>(
    sl: &'a [u16],
    start_pos: u32,
    strand: char,
    mod_codes: &'a [(DnaBase, ModCodeRepr)],
) -> impl Iterator<Item = PileupFeatureCounts2> + 'a {
    sl.chunks_exact(DYN_N_CONSTANT_COUNTS + mod_codes.len())
        .enumerate()
        .flat_map(move |(i, chunk)| {
            let position = (i as u32).saturating_add(start_pos);
            let n_diff = chunk[0];
            let n_delete = chunk[DELETE_OFFSET];
            let n_nocall = chunk[NO_CALL_OFFSET];
            let n_filtered = chunk[DYN_FILTERED];
            mod_codes.iter().enumerate().map(
                move |(j, (primary_base, code))| {
                    let n_modified = chunk[DYN_N_CONSTANT_COUNTS + j];
                    let n_canonical = chunk[DYN_CAN_A + *primary_base as usize];
                    let n_anon_modified =
                        chunk[DYN_OTHER_MOD_A + *primary_base as usize];
                    let n_other_modified = mod_codes
                        .iter()
                        .enumerate()
                        .map(|(k, (b, _))| {
                            if b == primary_base {
                                chunk[DYN_N_CONSTANT_COUNTS + k]
                            } else {
                                0
                            }
                        })
                        .reduce(|a, b| a.saturating_add(b))
                        .unwrap_or(0u16)
                        .saturating_sub(n_modified)
                        .saturating_add(n_anon_modified);
                    let filtered_coverage = n_modified
                        .saturating_add(n_canonical)
                        .saturating_add(n_other_modified);
                    PileupFeatureCounts2::new(
                        position,
                        strand,
                        filtered_coverage,
                        filtered_coverage,
                        *code,
                        n_canonical,
                        n_modified,
                        n_other_modified,
                        n_delete,
                        n_filtered,
                        n_diff,
                        n_nocall,
                        0u8,
                        0u16,
                        0u8,
                    )
                },
            )
        })
}

fn slice_to_counts_dna_all_context(
    sl: &[u16],
    start_pos: u32,
    strand: char,
    methyl_code: ModCodeRepr,
    mod_code_op: Option<ModCodeRepr>,
) -> impl Iterator<Item = PileupFeatureCounts2> + '_ {
    sl.chunks_exact(DNA_N_FEATURES).enumerate().flat_map(move |(i, chunk)| {
        let position = (i as u32).saturating_add(start_pos);
        let filtered_coverage_a =
            chunk[CAN_A_OFFSET].saturating_add(chunk[METH_A_OFFSET]);
        let filtered_coverage_c = chunk[CAN_C_OFFSET]
            .saturating_add(chunk[METH_C_OFFSET])
            .saturating_add(chunk[OTHER_C_OFFSET]);
        let a_rec = PileupFeatureCounts2::new(
            position,
            strand,
            filtered_coverage_a,
            filtered_coverage_a,
            SIX_METHYL_ADENINE,
            chunk[CAN_A_OFFSET],
            chunk[METH_A_OFFSET],
            0,
            chunk[DELETE_OFFSET],
            chunk[FILT_A_OFFSET],
            chunk[0]
                .saturating_add(chunk[FILT_C_OFFSET])
                .saturating_add(chunk[CAN_C_OFFSET])
                .saturating_add(chunk[METH_C_OFFSET])
                .saturating_add(chunk[OTHER_C_OFFSET]),
            chunk[NO_CALL_OFFSET],
            0u8,
            0u16,
            0u8,
        );

        let n_not_c = chunk[0]
            .saturating_add(chunk[FILT_A_OFFSET])
            .saturating_add(chunk[CAN_A_OFFSET])
            .saturating_add(chunk[METH_A_OFFSET]);
        let meth_c_record = PileupFeatureCounts2::new(
            position,
            strand,
            filtered_coverage_c,
            filtered_coverage_c,
            methyl_code,
            chunk[CAN_C_OFFSET],
            chunk[METH_C_OFFSET],
            chunk[OTHER_C_OFFSET],
            chunk[DELETE_OFFSET],
            chunk[FILT_C_OFFSET],
            n_not_c,
            chunk[NO_CALL_OFFSET],
            0u8,
            0u16,
            0u8,
        );
        if let Some(code) = mod_code_op {
            let third_mod_c_record = PileupFeatureCounts2::new(
                position,
                strand,
                filtered_coverage_c,
                filtered_coverage_c,
                code,
                chunk[CAN_C_OFFSET],
                chunk[OTHER_C_OFFSET],
                chunk[METH_C_OFFSET],
                chunk[DELETE_OFFSET],
                chunk[FILT_C_OFFSET],
                n_not_c,
                chunk[NO_CALL_OFFSET],
                0u8,
                0u16,
                0u8,
            );
            vec![a_rec, third_mod_c_record, meth_c_record]
        } else {
            vec![a_rec, meth_c_record]
        }
    })
}

fn slice_to_counts_dna_c_combine(
    sl: &[u16],
    start_pos: u32,
    strand: char,
) -> impl Iterator<Item = PileupFeatureCounts2> + '_ {
    sl.chunks_exact(DNA_N_FEATURES_C_COMBINE).enumerate().map(
        move |(idx, chunk)| {
            let filtered_coverage_c =
                chunk[CAN_C_OFFSET].saturating_add(chunk[METH_C_OFFSET]);
            let n_not_c = chunk[0];
            let position = start_pos.saturating_add(idx as u32);

            let meth_c_record = PileupFeatureCounts2::new(
                position,
                strand,
                filtered_coverage_c,
                filtered_coverage_c,
                ANY_CYTOSINE,
                chunk[CAN_C_OFFSET],
                chunk[METH_C_OFFSET],
                0,
                chunk[DELETE_OFFSET],
                chunk[FILT_C_OFFSET],
                n_not_c,
                chunk[NO_CALL_OFFSET],
                0u8,
                0u16,
                0u8,
            );
            meth_c_record
        },
    )
}

#[inline]
fn calc_offset<const DIM: usize, const STRANDS: usize>(
    rpos: u32,
    strand_width: usize,
    reverse: bool,
    haplotype: u8,
) -> usize {
    if reverse {
        rpos as usize * DIM
            + strand_width
            // TODO: should this be STRANDS here?
            + (strand_width * 2 * haplotype as usize)
    } else {
        rpos as usize * DIM + (strand_width * STRANDS * haplotype as usize)
    }
}

#[inline]
fn calc_offset_dyn<const STRANDS: usize>(
    rpos: u32,
    strand_width: usize,
    dim: usize,
    reverse: bool,
    haplotype: u8,
) -> usize {
    if reverse && STRANDS > 1 {
        rpos as usize * dim
            + strand_width
            // TODO: should this be STRANDS here?
            + (strand_width * 2 * haplotype as usize)
    } else {
        rpos as usize * dim + (strand_width * STRANDS * haplotype as usize)
    }
}

struct AddsKlModScores<'a, I> {
    scores: &'a [half::f16],
    feature_counts: SmallNumbersSlice<'a>,
    num_reads: &'a [u16],
    pfcs: I,
    curr_mod: usize,
    mods_at_position: usize,
    mod_scores: [u16; 4],
    curr_idx: usize,
    start_pos: u32,
    max_codes_per_base: usize,
}

impl<'a, I: Iterator<Item = PileupFeatureCounts2>> AddsKlModScores<'a, I> {
    fn new(
        start_pos: u32,
        max_codes_per_base: usize,
        scores: &'a [half::f16],
        feature_counts: SmallNumbersSlice<'a>,
        num_reads: &'a [u16],
        pfcs: I,
    ) -> Self {
        let mut this = Self {
            scores,
            max_codes_per_base,
            feature_counts,
            num_reads,
            pfcs,
            curr_mod: 0,
            mods_at_position: 0,
            mod_scores: [0u16; 4],
            curr_idx: 0,
            start_pos,
        };
        if !feature_counts.is_empty() {
            this.set_state(this.curr_idx);
        }

        this
    }

    fn calc_scores(&mut self) {
        assert!(self.feature_counts.len() > 0);
        let Some(mod_count) = self
            .feature_counts
            .get(self.curr_idx)
            .expect(&format!("should have elem at {}", self.curr_idx))
            .value()
        else {
            self.mod_scores.iter_mut().for_each(|x| *x = 0);
            self.mods_at_position = 0usize;
            return;
        };
        let mod_count = mod_count as usize;
        self.mods_at_position = mod_count;
        let n_classes = mod_count + 1;

        let terms_per_position = ((self.max_codes_per_base + 1) * 2) + 1;
        let probs_offset = terms_per_position * self.curr_idx;
        let feature_count_idx = self.curr_idx;

        let total_evidence = self.scores[probs_offset].to_f32() + 1e-30f32;
        let num_reads = self.num_reads[feature_count_idx] as f32;
        for k in 0..n_classes {
            assert!(k < 4);
            let evidence = self.scores[probs_offset + 1 + k].to_f32();
            let logsum_prob =
                self.scores[probs_offset + 1 + n_classes + k].to_f32();
            let stioch = evidence / total_evidence;
            let exp = (logsum_prob / num_reads)
                * (1f32 + 10f32.powf(2f32 * (stioch - 1f32)));
            let score = 1f32 - 10f32.powf(exp);
            // debug!(
            //     "score={score},evidence={evidence}, \
            //      logsum_prob={logsum_prob}, total_evidence={total_evidence},
            // \      exp={exp}, num_reads={num_reads},
            // mod_count={mod_count}, \      n_classes={n_classes},
            // k={k}" );
            assert!(
                !score.is_nan(),
                "NaN score. evidence={evidence}, logsum_prob={logsum_prob}, \
                 total_evidence={total_evidence}, exp={exp}, \
                 num_reads={num_reads}, mod_count={mod_count}, \
                 n_classes={n_classes},k={k}"
            );
            let score = Self::score_half(score);
            self.mod_scores[k] = score;
        }
    }

    fn score_half(score: f32) -> u16 {
        if !score.is_finite() {
            panic!("score must be finite, got {}", score);
        }

        let score = score.clamp(0.0, 1.0).mul(1000f32);
        half::f16::from_f32(score).to_bits()
    }

    fn score_bin(score: f32) -> u16 {
        const DIGITIZATION: f32 = 1000.0f32;

        if !score.is_finite() {
            panic!("score must be finite, got {}", score);
        }

        let score = score.clamp(0.0, 1.0);
        (score * DIGITIZATION).ceil() as u16
    }

    fn set_state(&mut self, idx: usize) {
        self.curr_idx = idx;
        self.curr_mod = 0;
        assert!(self.feature_counts.len() > 0);
        assert!(self.scores.len() > 0);
        assert!(self.num_reads.len() > 0);
        self.calc_scores();
        // debug!("set num_mods to {} at {idx}", self.mods_at_position);
    }

    fn get_mod_score(&self) -> u16 {
        assert!(
            self.curr_mod < self.mod_scores.len(),
            "can't get mod at index {}",
            self.curr_mod
        );
        self.mod_scores[self.curr_mod]
    }
}

impl<'a, I: Iterator<Item = PileupFeatureCounts2>> Iterator
    for AddsKlModScores<'a, I>
{
    type Item = PileupFeatureCounts2;

    fn next(&mut self) -> Option<Self::Item> {
        let Some(mut pfc) = self.pfcs.next() else {
            return None;
        };
        if self.feature_counts.len() == 0 {
            return Some(pfc);
        }
        let idx = pfc
            .position
            .checked_sub(self.start_pos)
            .expect("position should be more than start_pos")
            as usize;
        if idx > self.curr_idx {
            self.set_state(idx);
        }
        if !pfc.is_valid() || self.mods_at_position == 0 {
            return Some(pfc);
        } else {
            let score = self.get_mod_score();
            pfc.score = score;
            self.curr_mod += 1;
            return Some(pfc);
        }
        // if self.curr_mod >= self.mods_at_position {
        //     self.move_forward();
        // }

        // if pfc.is_valid() {
        //     let score = self.get_mod_score();
        //     pfc.score = score;
        //     self.curr_mod += 1;
        //     Some(pfc)
        // } else {
        //     self.curr_mod += 1;
        //     Some(pfc)
        // }
    }
}

type CodePosQual = (ModCodeRepr, u32, u8);

pub(crate) struct BayesScoreMatrix<M> {
    counts_matrix: M,
    n_mods_per_base: [usize; 4],
    pos_strand_probs: Vec<CodePosQual>,
    neg_strand_probs: Vec<CodePosQual>,
    percentile: f32,
    mod_codes: Vec<(DnaBase, ModCodeRepr)>,
}

impl<M> BayesScoreMatrix<M> {
    #[inline]
    fn iter_flag(flags: u8) -> impl Iterator<Item = bool> {
        (0..4).map(move |i| (flags & (1 << i)) != 0)
    }

    fn update_probs(
        &mut self,
        reference_base: DnaBase,
        reverse: bool,
        rpos: u32,
        mod_state: ModState,
    ) {
        let arr = if reverse {
            &mut self.neg_strand_probs
        } else {
            &mut self.pos_strand_probs
        };

        let n_mod_codes = self.n_mods_per_base[reference_base as usize];
        assert!(n_mod_codes <= 4);
        if mod_state.inferred {
            self.mod_codes
                .iter()
                .filter_map(|(b, c)| {
                    if *b == mod_state.primary_base {
                        Some(*c)
                    } else {
                        None
                    }
                })
                .for_each(|code| {
                    let elem = (code, rpos, 0u8);
                    arr.push(elem);
                });
        } else {
            for (i, b) in Self::iter_flag(mod_state.mod_flags).enumerate() {
                if b {
                    let elem =
                        (mod_state.mod_codes[i], rpos, mod_state.mod_quals[i]);
                    arr.push(elem);
                }
            }
        }
    }
}

impl<M: ACountsMatrix<Dynamic, 2, true>> ACountsMatrix<BayesModScore, 2, true>
    for BayesScoreMatrix<M>
{
    fn new(
        width: usize,
        _phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        bayes_score_percentile: f32,
    ) -> Self {
        let codes_per_base =
            mod_codes.iter().fold(HashMap::new(), |mut agg, (base, _code)| {
                agg.entry(*base)
                    .and_modify(|x| *x = *x + 1usize)
                    .or_insert(1usize);
                agg
            });
        let n_mods_per_base = [
            codes_per_base.get(&DnaBase::A).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::C).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::G).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::T).copied().unwrap_or(0usize),
        ];
        for x in n_mods_per_base.iter() {
            assert!(*x <= 4);
        }
        let counts_matrix = M::new(
            width,
            false,
            mod_codes.clone(),
            motif_offset,
            max_depth,
            bayes_score_percentile,
        );

        Self {
            counts_matrix,
            pos_strand_probs: Vec::with_capacity(width * 30),
            neg_strand_probs: Vec::with_capacity(width * 30),
            n_mods_per_base,
            percentile: bayes_score_percentile,
            mod_codes,
        }
    }

    fn reset(&mut self, width: usize, _phased: bool) {
        self.counts_matrix.reset(width, false);
        // reset all parts
        self.pos_strand_probs.clear();
        self.neg_strand_probs.clear();
    }

    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        self.counts_matrix.incr_delete(rpos, reverse, haplotype);
    }

    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        // let base = mod_state.primary_base;
        // if base != reference_base {
        //     return;
        // }
        self.counts_matrix.incr_canonical_count(
            rpos,
            mod_state,
            reference_base,
            reverse,
            haplotype,
        );
        self.update_probs(reference_base, reverse, rpos, mod_state);
    }

    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        self.counts_matrix.incr_modified_count(
            rpos,
            mod_state,
            reverse,
            haplotype,
            combine_mods,
        );
        self.update_probs(mod_state.primary_base, reverse, rpos, mod_state);
    }

    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix.incr_filtered_count(
            rpos,
            canonical_base,
            reverse,
            haplotype,
        );
    }

    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix
            .incr_diff_call(rpos, base, ref_base, reverse, haplotype);
    }

    fn stride(&self, dna_mod_option: DnaModOption) -> usize {
        self.counts_matrix.stride(dna_mod_option)
    }

    fn strand_width(&self) -> usize {
        todo!()
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        self.counts_matrix.mod_codes()
    }

    fn inner(&self) -> &[u16] {
        todo!()
    }

    fn reached_max_depth(
        &self,
        rpos: u32,
        reverse: bool,
        haplotype: u8,
    ) -> bool {
        self.counts_matrix.reached_max_depth(rpos, reverse, haplotype)
    }

    fn decode(
        &self,
        start_pos: u32,
        _mod_code_op: DnaModOption,
        _phased: bool,
    ) -> Vec<PileupFeatureCounts2> {
        let pos_counts =
            &self.counts_matrix.inner()[0..(self.counts_matrix.strand_width())];
        let pos_pfcs = slice_to_counts_dynamic(
            pos_counts,
            start_pos,
            '+',
            self.counts_matrix.mod_codes(),
        );
        let pos_mod_quals_sorted = self.pos_strand_probs.iter().sorted_by(
            |(a_code, a_pos, _), (b_code, b_pos, _)| {
                if a_pos == b_pos {
                    let rank_a = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == a_code)
                        .expect(&format!("didn't find {a_code}"));
                    let rank_b = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == b_code)
                        .unwrap();
                    rank_a.cmp(&rank_b)
                } else {
                    a_pos.cmp(b_pos)
                }
            },
        );
        // let pos_mod_quals_sorted = pos_mod_quals_sorted.collect::<Vec<_>>();
        // debug!("pos_mod_quals_sorted={pos_mod_quals_sorted:?}");

        let pos_strand_scored = BayesScoreAdder::new(
            pos_pfcs,
            pos_mod_quals_sorted,
            self.percentile,
            start_pos,
        );
        let neg_counts =
            &self.counts_matrix.inner()[self.counts_matrix.strand_width()
                ..(self.counts_matrix.strand_width() * 2)];
        let neg_pfcs = slice_to_counts_dynamic(
            neg_counts,
            start_pos,
            '-',
            self.counts_matrix.mod_codes(),
        );
        let neg_probs_sorted = self.neg_strand_probs.iter().sorted_by(
            |(a_code, a_pos, _), (b_code, b_pos, _)| {
                if a_pos == b_pos {
                    let rank_a = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == a_code)
                        .unwrap();
                    let rank_b = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == b_code)
                        .unwrap();
                    rank_a.cmp(&rank_b)
                } else {
                    a_pos.cmp(b_pos)
                }
            },
        );
        let neg_strand_scored = BayesScoreAdder::new(
            neg_pfcs,
            neg_probs_sorted,
            self.percentile,
            start_pos,
        );
        pos_strand_scored
            .into_iter()
            .zip(neg_strand_scored.into_iter())
            .flat_map(|(p, n)| [p, n])
            .collect()
    }

    fn decode_inner(
        &self,
        start_pos: u32,
        mod_code_op: DnaModOption,
        pos_range: Range<usize>,
        neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        todo!()
    }
}

struct BayesScoreAdder<I, C> {
    pfcs: I,
    mod_quals: C,
    next_code_pos_qual: Option<CodePosQual>,
    quals: [u16; 256],
    start_pos: u32,
    percentile: f32,
}

impl<
        'a,
        I: Iterator<Item = PileupFeatureCounts2>,
        C: Iterator<Item = &'a CodePosQual>,
    > BayesScoreAdder<I, C>
{
    fn new(pfcs: I, mut mod_quals: C, percentile: f32, start_pos: u32) -> Self {
        let next_code_pos_qual = mod_quals.next().copied();
        let quals = [0u16; 256];

        Self {
            pfcs,
            mod_quals,
            next_code_pos_qual,
            quals,
            start_pos,
            percentile,
        }
    }

    fn get_next_score(
        &mut self,
        percentile: f32,
    ) -> (ModCodeRepr, u32, u16, u8) {
        self.quals.iter_mut().for_each(|x| *x = 0u16);
        let (code, position, first_qual) = self.next_code_pos_qual.unwrap();
        self.quals[first_qual as usize] =
            self.quals[first_qual as usize].saturating_add(1);
        let mut total = 1usize;
        let mut max_mod_prob_qual = 0u8;
        loop {
            if let Some((c, p, q)) = self.mod_quals.next().copied() {
                if c == code && position == p {
                    self.quals[q as usize] =
                        self.quals[q as usize].saturating_add(1);
                    total = total.saturating_add(1);
                    max_mod_prob_qual = std::cmp::max(q, max_mod_prob_qual);
                } else {
                    self.next_code_pos_qual = Some((c, p, q));
                    break;
                }
            } else {
                break;
            }
        }
        assert!(total > 0);
        let target = ((total - 1usize) as f32 * percentile).round() as u64;
        let threshold_qual = match self.quals.iter().enumerate().try_fold(
            (0usize, 0u64),
            |(_, mut cumulative), (idx, &count)| {
                cumulative = cumulative.saturating_add(count as u64);
                if cumulative > target {
                    std::ops::ControlFlow::Break((idx, cumulative))
                } else {
                    std::ops::ControlFlow::Continue((0usize, cumulative))
                }
            },
        ) {
            std::ops::ControlFlow::Continue((t, _)) => t,
            std::ops::ControlFlow::Break((t, _)) => t,
        };
        // trace!("calculated threshold qual {threshold_qual} (p={}) at
        // {position} for {code}", qual_to_prob(threshold_qual));

        let mut mod_stats = ModProbsStats::default();
        let mut unmod_stats = ModProbsStats::default();

        for (q, p) in QualToProbIter::new(&self.quals) {
            if q < threshold_qual {
                unmod_stats.update(p);
            } else {
                mod_stats.update(p);
            }
        }

        let (mean_modified, std_modified) = if mod_stats.count == 0 {
            (mod_stats.mean(), 1.0f32)
        } else {
            (mod_stats.mean(), mod_stats.population_std())
        };

        let std_unmodified = if unmod_stats.count == 0 {
            0f32
        } else {
            unmod_stats.population_std()
        };

        let effective_coverage = total.max(5usize) as f32;

        let p_score = 0.6 * mean_modified
            + 0.2 * (1.0 - std_modified)
            + 0.2 * (1.0 - std_unmodified);

        assert!(p_score.is_finite());
        assert!(p_score > 0.0);
        let alpha =
            ((effective_coverage + 1.0f32).log10() * p_score).max(1.0f32);
        let beta = effective_coverage / p_score;
        assert!(alpha.is_finite());
        assert!(beta.is_finite());
        let denominator = alpha + beta + 1.0f32;
        let denominator = denominator as f64;
        assert!(denominator.is_finite());
        assert!(denominator > 0f64);
        let log_prob_none = QualToProbIter::new(&self.quals)
            .map(|(_, p)| {
                let p = p as f64;
                let alpha = alpha as f64;
                let shrunk_probability = (alpha + p) / denominator;
                (-shrunk_probability).ln_1p()
            })
            .sum::<f64>();
        let existence_probability = (-log_prob_none.exp_m1()).clamp(0.0, 1.0);
        let score =
            half::f16::from_f64(existence_probability.mul(1000f64)).to_bits();

        (code, position, score, max_mod_prob_qual)
    }
}

impl<
        'a,
        I: Iterator<Item = PileupFeatureCounts2>,
        C: Iterator<Item = &'a CodePosQual>,
    > Iterator for BayesScoreAdder<I, C>
{
    type Item = PileupFeatureCounts2;

    fn next(&mut self) -> Option<Self::Item> {
        let mut pfc = self.pfcs.next()?;
        if pfc.is_valid() {
            let (check, check_pos, score, max_mod_prob_qual) =
                self.get_next_score(self.percentile);
            assert_eq!(check_pos + self.start_pos, pfc.position, "{pfc:?}");
            assert_eq!(check, pfc.mod_code);
            pfc.bayes_score = score;
            pfc.max_prob_qual = max_mod_prob_qual;
            Some(pfc)
        } else {
            Some(pfc)
        }
    }
}

pub(crate) struct ModScoreWideMatrix<M> {
    // common parts
    counts_matrix: M,
    n_mods_per_base: [usize; 4],
    mod_codes: Vec<(DnaBase, ModCodeRepr)>,

    // Bayes parts
    pos_strand_probs: Vec<CodePosQual>,
    neg_strand_probs: Vec<CodePosQual>,
    percentile: f32,
    /// KL score parts
    /// per position (total_evidence, per_class_evidence,
    /// per_class_marginal_logprob)
    probs: Vec<half::f16>,
    num_reads: Vec<u16>,
    strand_width: usize,
    n_mods_per_position: SmallCounts,
    max_codes_per_base: usize,
}

impl<M> ModScoreWideMatrix<M> {
    fn calc_strand_width(width: usize, max_codes_per_base: usize) -> usize {
        let terms_per_position = max_codes_per_base + 1usize;
        // per class evidence and marginal logprob and total evidence
        (terms_per_position * 2 + 1) * width
    }

    fn calc_width(&self) -> usize {
        assert!(self.max_codes_per_base > 0);
        self.strand_width / ((2 * self.max_codes_per_base) + 3)
    }

    fn index_for_code(
        &self,
        mod_code: ModCodeRepr,
        primary_base: DnaBase,
    ) -> usize {
        self.mod_codes
            .iter()
            .filter(|(b, _)| *b == primary_base)
            .enumerate()
            .find_map(|(i, (_, c))| if *c == mod_code { Some(i) } else { None })
            .unwrap()
    }

    fn set_feature_count(
        &mut self,
        rpos: u32,
        reverse: bool,
        reference_base: DnaBase,
    ) {
        let offset = rpos as usize + (self.calc_width() * reverse as usize);
        assert!(
            offset < self.n_mods_per_position.len(),
            "rpos={rpos},reverse={reverse},reference_base={reference_base},\
             offset={offset},strand_width={}",
            self.strand_width
        );
        if self.n_mods_per_position[offset] == SmallValue::Unset {
            assert!(self.n_mods_per_base[reference_base as usize] > 0);
            self.n_mods_per_position
                .set_number(
                    offset,
                    self.n_mods_per_base[reference_base as usize] as u8,
                )
                .unwrap();
            // let xx = self.n_mods_per_position.get(offset).unwrap();
            assert!(self.n_mods_per_position[offset] != SmallValue::Unset);
        }
    }

    fn incr_num_reads(&mut self, rpos: u32, reverse: bool) {
        let offset = rpos as usize + (self.calc_width() * reverse as usize);
        self.num_reads[offset] = self.num_reads[offset].saturating_add(1);
        debug_assert!(self.num_reads[offset] > 0);
    }

    fn add_probs(&mut self, rpos: u32, reverse: bool, mod_state: ModState) {
        let terms_per_position = ((self.max_codes_per_base + 1) * 2) + 1;
        let probs_offset = (terms_per_position * (rpos as usize))
            + (self.strand_width * reverse as usize);
        let feature_count_idx =
            rpos as usize + (self.calc_width() * reverse as usize);

        assert!(feature_count_idx <= self.n_mods_per_position.len());
        assert!(probs_offset <= self.probs.len());

        let mod_count = self.n_mods_per_position[feature_count_idx]
            .value()
            .unwrap() as usize;
        assert!(mod_count > 0);
        let prior = 1f32 / (mod_count + 1) as f32;
        let mut wc = 0usize;
        let mut argmax_prob = f32::MIN;
        let mut canonical_qual = 255u8;
        let mut read_kl_term = 0f32;
        if !mod_state.inferred {
            for i in 0..mod_count {
                let mod_code = mod_state.mod_codes[i];
                let mod_qual = mod_state.mod_quals[i];
                canonical_qual = canonical_qual.saturating_sub(mod_qual);
                let p = qual_to_prob(mod_qual);
                let ratio = (p / prior).max(1e-30f32);
                let kl = p * ratio.log2();
                read_kl_term += kl;
                if p > argmax_prob {
                    wc = self.index_for_code(mod_code, mod_state.primary_base)
                        + 1; // since 0 is unmodified
                    argmax_prob = p;
                }
            }
        }
        let canonical_prob = qual_to_prob(canonical_qual);
        let can_ratio = (canonical_prob / prior).max(1e-30);
        let can_kl = canonical_prob * can_ratio.log2();
        read_kl_term += can_kl;

        if canonical_prob > argmax_prob {
            wc = 0;
            argmax_prob = canonical_prob;
        }
        let wc_one_minus_logprob =
            (1f32 - argmax_prob).clamp(1e-30f32, 1f32).log10();
        let wc_one_minus_logprob = half::f16::from_f32(wc_one_minus_logprob);
        let read_kl_term = half::f16::from_f32(read_kl_term);
        // update per class evidence
        let idx_evidence = probs_offset + wc + 1;
        self.probs[idx_evidence] += read_kl_term;
        // update per class marginal logprob
        let idx_logprob = probs_offset + mod_count + 1 + wc;
        self.probs[idx_logprob] += wc_one_minus_logprob;
        // total evidence, index is 0
        self.probs[probs_offset] += read_kl_term;
    }

    fn update_probs(
        &mut self,
        reference_base: DnaBase,
        reverse: bool,
        rpos: u32,
        mod_state: ModState,
    ) {
        let arr = if reverse {
            &mut self.neg_strand_probs
        } else {
            &mut self.pos_strand_probs
        };

        let n_mod_codes = self.n_mods_per_base[reference_base as usize];
        assert!(n_mod_codes <= 4);
        if mod_state.inferred {
            self.mod_codes
                .iter()
                .filter_map(|(b, c)| {
                    if *b == mod_state.primary_base {
                        Some(*c)
                    } else {
                        None
                    }
                })
                .for_each(|code| {
                    let elem = (code, rpos, 0u8);
                    arr.push(elem);
                });
        } else {
            for (i, b) in Self::iter_flag(mod_state.mod_flags).enumerate() {
                if b {
                    let elem =
                        (mod_state.mod_codes[i], rpos, mod_state.mod_quals[i]);
                    arr.push(elem);
                }
            }
        }
    }

    #[inline]
    fn iter_flag(flags: u8) -> impl Iterator<Item = bool> {
        (0..4).map(move |i| (flags & (1 << i)) != 0)
    }
}

impl<M: ACountsMatrix<Dynamic, 2, true>> ACountsMatrix<DynamicModScore, 2, true>
    for ModScoreWideMatrix<M>
{
    fn new(
        width: usize,
        phased: bool,
        mod_codes: Vec<(DnaBase, ModCodeRepr)>,
        motif_offset: u32,
        max_depth: u16,
        bayes_score_percentile: f32,
    ) -> Self {
        assert!(!phased, "cannot use modscore/bedRmod with phased");
        let codes_per_base =
            mod_codes.iter().fold(HashMap::new(), |mut agg, (base, _code)| {
                agg.entry(*base)
                    .and_modify(|x| *x = *x + 1usize)
                    .or_insert(1usize);
                agg
            });
        let n_mods_per_base = [
            codes_per_base.get(&DnaBase::A).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::C).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::G).copied().unwrap_or(0usize),
            codes_per_base.get(&DnaBase::T).copied().unwrap_or(0usize),
        ];
        for x in n_mods_per_base.iter() {
            assert!(*x <= 4);
        }
        let max_codes_per_base = n_mods_per_base.iter().max().copied().unwrap();
        let counts_matrix = M::new(
            width,
            false,
            mod_codes.clone(),
            motif_offset,
            max_depth,
            0f32,
        );

        let strand_width = Self::calc_strand_width(width, max_codes_per_base);
        let size = strand_width * 2usize; // 2 strands
        let probs = vec![half::f16::ZERO; size];
        let n_mods_per_position = SmallCounts::with_len(width * 2);
        let num_reads = vec![0u16; width * 2];

        // TODO: check calc_width here?
        Self {
            counts_matrix,
            n_mods_per_base,
            mod_codes,
            pos_strand_probs: Vec::with_capacity(width * 30),
            neg_strand_probs: Vec::with_capacity(width * 30),
            percentile: bayes_score_percentile,
            probs,
            num_reads,
            strand_width,
            n_mods_per_position,
            max_codes_per_base,
        }
    }

    fn reset(&mut self, width: usize, _phased: bool) {
        self.counts_matrix.reset(width, false);
        let strand_width =
            Self::calc_strand_width(width, self.max_codes_per_base);
        self.strand_width = strand_width;
        let size = strand_width * 2;

        // from KL
        self.probs.iter_mut().for_each(|x| *x = half::f16::ZERO);
        self.probs.resize(size, half::f16::ZERO);
        self.num_reads.iter_mut().for_each(|x| *x = 0u16);
        self.num_reads.resize(width * 2, 0u16);
        self.n_mods_per_position.reset(width * 2);

        // from Bayes
        self.pos_strand_probs.clear();
        self.neg_strand_probs.clear();
    }

    fn incr_delete(&mut self, rpos: u32, reverse: bool, haplotype: u8) {
        self.counts_matrix.incr_delete(rpos, reverse, haplotype);
    }

    fn incr_canonical_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reference_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix.incr_canonical_count(
            rpos,
            mod_state,
            reference_base,
            reverse,
            haplotype,
        );
        self.set_feature_count(rpos, reverse, reference_base);
        self.incr_num_reads(rpos, reverse);
        self.add_probs(rpos, reverse, mod_state);
        self.update_probs(reference_base, reverse, rpos, mod_state);
    }

    fn incr_modified_count(
        &mut self,
        rpos: u32,
        mod_state: ModState,
        reverse: bool,
        haplotype: u8,
        combine_mods: bool,
    ) {
        self.counts_matrix.incr_modified_count(
            rpos,
            mod_state,
            reverse,
            haplotype,
            combine_mods,
        );
        self.set_feature_count(rpos, reverse, mod_state.primary_base);
        self.incr_num_reads(rpos, reverse);
        self.add_probs(rpos, reverse, mod_state);
        self.update_probs(mod_state.primary_base, reverse, rpos, mod_state);
    }

    fn incr_filtered_count(
        &mut self,
        rpos: u32,
        canonical_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix.incr_filtered_count(
            rpos,
            canonical_base,
            reverse,
            haplotype,
        );
        self.incr_num_reads(rpos, reverse);
    }

    fn incr_diff_call(
        &mut self,
        rpos: u32,
        base: DnaBase,
        ref_base: DnaBase,
        reverse: bool,
        haplotype: u8,
    ) {
        self.counts_matrix
            .incr_diff_call(rpos, base, ref_base, reverse, haplotype);
    }

    fn stride(&self, dna_mod_option: DnaModOption) -> usize {
        self.counts_matrix.stride(dna_mod_option)
    }

    fn strand_width(&self) -> usize {
        self.strand_width
    }

    fn mod_codes(&self) -> &[(DnaBase, ModCodeRepr)] {
        &self.mod_codes
    }

    fn inner(&self) -> &[u16] {
        todo!()
    }

    fn reached_max_depth(
        &self,
        rpos: u32,
        reverse: bool,
        haplotype: u8,
    ) -> bool {
        self.counts_matrix.reached_max_depth(rpos, reverse, haplotype)
    }

    fn decode_inner(
        &self,
        _start_pos: u32,
        _mod_code_op: DnaModOption,
        _pos_range: Range<usize>,
        _neg_range: Range<usize>,
    ) -> Vec<PileupFeatureCounts2> {
        todo!()
    }

    fn decode(
        &self,
        start_pos: u32,
        _mod_code_op: DnaModOption,
        _phased: bool,
    ) -> Vec<PileupFeatureCounts2> {
        let width = self.calc_width();
        assert_eq!(
            self.n_mods_per_position.len(),
            width * 2,
            "n_mods_per_position incorrect length"
        );
        assert_eq!(
            self.num_reads.len(),
            width * 2,
            "num reads incrorrect length"
        );
        assert_eq!(self.probs.len(), self.strand_width * 2);
        let pos_counts =
            &self.counts_matrix.inner()[0..(self.counts_matrix.strand_width())];
        let neg_counts =
            &self.counts_matrix.inner()[self.counts_matrix.strand_width()
                ..(self.counts_matrix.strand_width() * 2)];
        let pos_pfcs = slice_to_counts_dynamic(
            pos_counts,
            start_pos,
            '+',
            &self.mod_codes,
        );
        let pos_kl_scored = AddsKlModScores::new(
            start_pos,
            self.max_codes_per_base,
            &self.probs[..self.strand_width],
            self.n_mods_per_position.slice(..width),
            &self.num_reads[..width],
            pos_pfcs,
        );
        let pos_mod_quals_sorted = self.pos_strand_probs.iter().sorted_by(
            |(a_code, a_pos, _), (b_code, b_pos, _)| {
                if a_pos == b_pos {
                    let rank_a = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == a_code)
                        .expect(&format!("didn't find {a_code}"));
                    let rank_b = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == b_code)
                        .unwrap();
                    rank_a.cmp(&rank_b)
                } else {
                    a_pos.cmp(b_pos)
                }
            },
        );
        let pos_strand_dual_scored = BayesScoreAdder::new(
            pos_kl_scored.into_iter(),
            pos_mod_quals_sorted,
            self.percentile,
            start_pos,
        );

        // negative strand
        let neg_pfcs = slice_to_counts_dynamic(
            neg_counts,
            start_pos,
            '-',
            &self.mod_codes,
        );
        let neg_kl_scored = AddsKlModScores::new(
            start_pos,
            self.max_codes_per_base,
            &self.probs[self.strand_width..],
            self.n_mods_per_position.slice(width..),
            &self.num_reads[width..],
            neg_pfcs,
        );
        let neg_probs_sorted = self.neg_strand_probs.iter().sorted_by(
            |(a_code, a_pos, _), (b_code, b_pos, _)| {
                if a_pos == b_pos {
                    let rank_a = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == a_code)
                        .unwrap();
                    let rank_b = self
                        .counts_matrix
                        .mod_codes()
                        .iter()
                        .position(|(_x, y)| y == b_code)
                        .unwrap();
                    rank_a.cmp(&rank_b)
                } else {
                    a_pos.cmp(b_pos)
                }
            },
        );
        let neg_strand_dual_scored = BayesScoreAdder::new(
            neg_kl_scored.into_iter(),
            neg_probs_sorted,
            self.percentile,
            start_pos,
        );

        pos_strand_dual_scored
            .into_iter()
            .zip(neg_strand_dual_scored.into_iter())
            .flat_map(|(p, n)| [p, n])
            .collect()
    }
}

#[derive(Debug, Clone, Copy, Default)]
struct ModProbsStats {
    count: usize,
    mean: f32,
    m2: f32,
    // quals: [u16; 256],
}

impl ModProbsStats {
    // fn reset(&mut self) {
    //     self.count = 0usize;
    //     self.mean = 0f32;
    //     self.m2 = 0f32;
    //     // self.quals.iter_mut().for_each(|x| *x = 0u16);
    // }

    fn update(&mut self, value: f32) {
        // let value = qual_to_prob(qual);
        // self.quals[qual as usize] = self.quals[qual as
        // usize].saturating_add(1);
        self.count += 1;

        let n = self.count as f32;
        let delta = value - self.mean;

        self.mean += delta / n;

        let delta_after_update = value - self.mean;
        self.m2 += delta * delta_after_update;
    }

    fn mean(&self) -> f32 {
        assert!(self.count > 0);
        self.mean
    }

    fn population_std(&self) -> f32 {
        assert!(self.count > 0);
        let variance = self.m2 / self.count as f32;
        variance.max(0.0).sqrt()
    }

    // fn percentile(&self, p: f32) -> f32 {
    //     assert!(self.count > 0);
    //     let target = ((self.count - 1usize) as f32 * p).round() as u64;

    //     let mut cumulative = 0;
    //     for (value, &count) in self.quals.iter().enumerate() {
    //         cumulative = cumulative.saturating_add(count as u64);
    //         if cumulative > target {
    //             return qual_to_prob(value);
    //         }
    //     }
    //     unreachable!()
    // }
}

struct QualToProbIter<'a> {
    quals: &'a [u16],
    curr_index: usize,
    size: usize,
    curr_count: u16,
}

impl<'a> QualToProbIter<'a> {
    fn new(quals: &'a [u16]) -> Self {
        assert!(!quals.is_empty());
        let start_count = quals[0];
        Self {
            quals,
            curr_count: start_count,
            curr_index: 0usize,
            size: quals.len(),
        }
    }
}

impl<'a> Iterator for QualToProbIter<'a> {
    type Item = (usize, f32);

    fn next(&mut self) -> Option<Self::Item> {
        if self.curr_index >= self.size {
            None
        } else {
            if self.curr_count > 0u16 {
                let prob = qual_to_prob(self.curr_index);
                self.curr_count = self.curr_count.saturating_sub(1);
                Some((self.curr_index, prob))
            } else {
                assert_eq!(self.curr_count, 0u16);
                self.curr_index = self.curr_index.saturating_add(1);
                if self.curr_index < self.quals.len() {
                    self.curr_count = self.quals[self.curr_index]
                }
                self.next()
            }
        }
    }
}

#[derive(Clone, Debug)]
pub enum Call {
    Delete,
    Filtered(DnaBase),
    NoCall(DnaBase),
    CanonicalCall {
        primary_base: DnaBase,
        mod_codes: Vec<ModCodeRepr>,
    },
    ModifiedCall {
        primary_base: DnaBase,
        mod_code: ModCodeRepr,
        mod_codes: Vec<ModCodeRepr>,
    },
}

impl Call {
    fn from_basemodcall(
        base_mod_call: BaseModCall,
        primary_base: DnaBase,
        bases_to_codes: &FxHashMap<DnaBase, Vec<ModCodeRepr>>,
    ) -> Self {
        match base_mod_call {
            BaseModCall::Canonical(_) => Call::CanonicalCall {
                primary_base,
                mod_codes: bases_to_codes
                    .get(&primary_base)
                    .cloned()
                    .unwrap_or_else(Vec::new),
            },
            BaseModCall::Modified(_, mod_code) => Call::ModifiedCall {
                primary_base,
                mod_code,
                mod_codes: bases_to_codes
                    .get(&primary_base)
                    .cloned()
                    .unwrap_or_else(Vec::new),
            },
            BaseModCall::Filtered => Call::Filtered(primary_base),
        }
    }

    fn matches_dna_base(&self, ref_base: &DnaBase) -> bool {
        match self {
            Call::CanonicalCall { primary_base, .. }
            | Call::ModifiedCall { primary_base, .. } => {
                ref_base == primary_base
            }
            _ => true,
        }
    }
}

#[derive(Debug, Hash, Eq, PartialEq)]
enum ModifiedBase {
    UnModified,
    Modified(ModCodeRepr),
}

#[derive(Debug, Default)]
pub(super) struct Tally2 {
    total_cov: u16,
    n_delete: u16,
    n_filtered: [u16; 4],
    basecall_counts: [u16; 4],
    modcall_counts: [FxHashMap<ModifiedBase, u16>; 4],
    motif_idxs: u8,
}

impl Tally2 {
    pub(super) fn add_call(
        &mut self,
        call: Call,
        motif_idxs: u8,
        max_coverage: u16,
    ) {
        self.motif_idxs.bitor_assign(motif_idxs);
        self.total_cov = self.total_cov.saturating_add(1);
        if self.total_cov > max_coverage {
            return;
        }
        match call {
            Call::Delete => {
                self.n_delete = self.n_delete.saturating_add(1);
            }
            Call::Filtered(read_base) => {
                self.n_filtered[read_base as usize] =
                    self.n_filtered[read_base as usize].saturating_add(1);
            }
            Call::NoCall(read_base) => {
                self.basecall_counts[read_base as usize] =
                    self.basecall_counts[read_base as usize].saturating_add(1);
            }
            Call::CanonicalCall { primary_base, mod_codes } => {
                let mod_calls = &mut self.modcall_counts[primary_base as usize];
                mod_calls
                    .entry(ModifiedBase::UnModified)
                    .and_modify(|x| *x = x.saturating_add(1))
                    .or_insert(1);
                for mod_code in mod_codes {
                    mod_calls
                        .entry(ModifiedBase::Modified(mod_code))
                        .or_insert(0);
                }
            }
            Call::ModifiedCall { primary_base, mod_code, mod_codes } => {
                let mod_calls = &mut self.modcall_counts[primary_base as usize];
                mod_calls
                    .entry(ModifiedBase::Modified(mod_code))
                    .and_modify(|x| *x = x.saturating_add(1))
                    .or_insert(1);
                for mod_code in mod_codes.into_iter().filter(|x| *x != mod_code)
                {
                    mod_calls
                        .entry(ModifiedBase::Modified(mod_code))
                        .or_insert(0);
                }
            }
        }
    }

    pub(super) fn into_counts(
        self,
        start_pos: u32,
        relative_position: u32,
        combine_mods: bool,
        strand: char,
    ) -> Vec<PileupFeatureCounts2> {
        self.modcall_counts
            .into_iter()
            .enumerate()
            .filter_map(|(i, calls)| {
                let valid_coverage = calls
                    .values()
                    .copied()
                    .reduce(|a, b| a.saturating_add(b))
                    .unwrap_or(0u16);
                if valid_coverage == 0 {
                    None
                } else {
                    Some((DnaBase::try_from(i).unwrap(), calls, valid_coverage))
                }
            })
            .flat_map(|(read_base, calls, filtered_coverage)| {
                let n_modified_all = calls
                    .iter()
                    .filter_map(|(mb, c)| match mb {
                        ModifiedBase::UnModified => None,
                        ModifiedBase::Modified(_) => Some(*c),
                    })
                    .reduce(|a, b| a.saturating_add(b))
                    .unwrap_or(0u16);

                let (n_diff, n_nocall) = self
                    .basecall_counts
                    .iter()
                    .zip(&self.n_filtered)
                    .enumerate()
                    .fold((0u16, 0u16), |(n_diff, n_nocall), (b, (c, f))| {
                        if b == (read_base as usize) {
                            (n_diff, n_nocall.saturating_add(*c))
                        } else {
                            (
                                n_diff.saturating_add(*c).saturating_add(*f),
                                n_nocall,
                            )
                        }
                    });

                let n_filt = self.n_filtered[read_base as usize];
                let n_canonical =
                    calls.get(&ModifiedBase::UnModified).copied().unwrap_or(0);
                assert!(filtered_coverage > 0, "{read_base} {calls:?}");
                let calls = if combine_mods {
                    let mut tmp = FxHashMap::default();
                    tmp.insert(
                        ModifiedBase::Modified(ModCodeRepr::Code(
                            read_base.char(),
                        )),
                        n_modified_all,
                    );
                    tmp
                } else {
                    calls
                };
                let counts = calls
                    .into_iter()
                    .filter_map(|(mod_base, count)| match mod_base {
                        ModifiedBase::UnModified => None,
                        ModifiedBase::Modified(mod_code) => {
                            Some(PileupFeatureCounts2::new(
                                relative_position.saturating_add(start_pos),
                                strand,
                                filtered_coverage,
                                filtered_coverage,
                                mod_code,
                                n_canonical,
                                count,
                                n_modified_all.saturating_sub(count),
                                self.n_delete,
                                n_filt,
                                n_diff,
                                n_nocall,
                                self.motif_idxs,
                                0u16,
                                0u8,
                            ))
                        }
                    })
                    .sorted_by(|a, b| a.mod_code.cmp(&b.mod_code))
                    .collect::<Vec<PileupFeatureCounts2>>();
                counts
            })
            .collect()
    }
}

type PositionStrand = (u32, Strand);

fn get_base_codes_and_implicits(
    mm_tag_infos: &[MmTagInfo],
) -> (FxHashMap<DnaBase, Vec<ModCodeRepr>>, FxHashSet<DnaBase>) {
    mm_tag_infos
        .iter()
        .flat_map(|info| {
            info.fundamental_base.expand_bases().iter().map(|primary_base| {
                (*primary_base, info.is_implicit(), &info.mod_base_codes)
            })
        })
        .fold(
            (FxHashMap::default(), FxHashSet::default()),
            |(mut agg, mut bagg), (base, implicit, codes)| {
                agg.entry(base)
                    .or_insert_with(Vec::new)
                    .extend(codes.iter().copied());
                if implicit {
                    bagg.insert(base);
                }
                (agg, bagg)
            },
        )
}

#[inline]
fn duplex_aware_strand(tag_strand: Strand, reverse: bool) -> MkResult<Strand> {
    match (tag_strand, reverse) {
        (Strand::Positive, true) | (Strand::Negative, false) => {
            Ok(Strand::Negative)
        }
        (Strand::Positive, false) | (Strand::Negative, true) => {
            Ok(Strand::Positive)
        }
    }
}

#[inline]
fn update_mods_iter2<'a>(
    modbase_iter: &mut BaseModificationsPositionIter<'a>,
    mod_pos: &mut Option<usize>,
    canonical_base: &mut Option<DnaBase>,
    pos_base_mod_call: &mut Option<BaseModCall>,
    mod_strand: &mut Option<Strand>,
    reverse: bool,
    caller: &MultipleThresholdModCaller,
) -> MkResult<()> {
    if let Some(res) = modbase_iter.next() {
        match res {
            Ok((pos, codes)) => {
                let pos = pos as usize;
                let Ok(can_base) = DnaBase::try_from(codes[0].canonical_base)
                else {
                    return Err(MkError::InvalidMm(
                        "invalid DNA base".to_string(),
                    ));
                };
                let tag_mod_strand = Strand::try_from(codes[0].strand)?;
                let can_base = match tag_mod_strand {
                    Strand::Positive => can_base,
                    Strand::Negative => can_base.complement(),
                };
                let base_mod_probs = codes
                    .iter()
                    .map(|hts_code| {
                        (
                            ModCodeRepr::from(hts_code.modified_base),
                            qual_to_prob(hts_code.qual),
                        )
                    })
                    .collect();
                let base_mod_probs = BaseModProbs::new(base_mod_probs, false);

                *pos_base_mod_call =
                    Some(caller.call(&can_base, &base_mod_probs));
                *mod_pos = Some(pos);
                *canonical_base = Some(can_base);
                let strand = duplex_aware_strand(tag_mod_strand, reverse)?;
                *mod_strand = Some(strand)
            }
            Err(e) => {
                return Err(MkError::HtsLibError(e));
            }
        }
    }
    Ok(())
}

fn indices_to_byte(motif_idxs: &BitSlice) -> u8 {
    let mut agg = 0u8;
    for (i, b) in motif_idxs.iter().enumerate() {
        let b = *b as u8;
        agg |= b << i;
    }
    agg
}
