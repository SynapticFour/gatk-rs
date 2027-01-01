//! GATK 4.4 `ReferenceConfidenceModel`, ported line by line (C19, `docs/parity/rcm_port_plan.md`).
//!
//! One reference-model site per position: alleles `[ref, <NON_REF>]`, hom-ref GT, AD, DP, PL, GQ.
//! PLs are the less confident of the SNP model (`calcGenotypeLikelihoodsOfRefVsAny`, capped by the
//! hom-ref likelihood) and the indel model (`getIndelPLs` over the reads with no plausible indel).

use crate::java_math::JavaLog10 as _;
use std::collections::HashMap;

use rust_htslib::bam::record::Cigar;
use rust_htslib::bam::Record;

use crate::activity_scoring::{
    approximate_log10_sum_log10_pair, qual_to_error_prob_log10_byte, qual_to_prob_log10_byte,
    LOG10_ONE_THIRD,
};
use crate::hc_genotyping_engine::gatk_genotyping::{gls_to_pls, gq_log10_from_likelihoods};
use crate::pileup_element::PileupElementFlags;

/// `ReferenceConfidenceModel.REF_MODEL_DELETION_QUAL` (Illumina).
pub const REF_MODEL_DELETION_QUAL: u8 = 30;
/// `ReferenceConfidenceModel.BASE_QUAL_THRESHOLD`.
pub const BASE_QUAL_THRESHOLD: u8 = 6;
/// `ReferenceConfidenceModel.MAX_N_INDEL_INFORMATIVE_READS`.
pub const MAX_N_INDEL_INFORMATIVE_READS: usize = 40;
/// `HaplotypeCallerArgumentCollection.indelSizeToEliminateInRefModel`.
pub const INDEL_SIZE_TO_ELIMINATE_IN_REF_MODEL: usize = 10;
/// `INDEL_QUAL = round(INDEL_ERROR_RATE * -10)` with `INDEL_ERROR_RATE = -4.5`.
const INDEL_QUAL: u8 = 45;
/// `AlignmentUtils.GAP_CHARACTER`.
const GAP: u8 = b'-';

/// One pileup element as `LocusIteratorByState` hands it to the model.
#[derive(Clone, Copy)]
pub struct RcmElement<'a> {
    pub read: &'a Record,
    /// Identity of the read for the per-read indel-informativeness cache (Java caches a BitSet
    /// on the read as a transient attribute for the duration of one `calculateRefConfidence`).
    pub read_id: usize,
    pub flags: PileupElementFlags,
    /// `getCigarModifiedOffset`: reference-consuming and soft-clip bases before this element
    /// plus the offset inside it (= locus - soft start).
    pub cigar_modified_offset: usize,
}

/// `RefVsAnyResult` plus `ReferenceConfidenceResult` depths.
#[derive(Debug, Clone, PartialEq)]
pub struct RefVsAny {
    pub genotype_likelihoods: Vec<f64>,
    pub ref_depth: i32,
    pub non_ref_depth: i32,
}

impl RefVsAny {
    /// `getGenotypeLikelihoodsCappedByHomRefLikelihood`.
    pub fn capped_by_hom_ref(&self) -> Vec<f64> {
        let h = self.genotype_likelihoods[0];
        self.genotype_likelihoods
            .iter()
            .map(|&g| g.min(h))
            .collect()
    }
}

/// `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, BASE_QUAL_THRESHOLD, null,
/// readsWereRealigned = true)` with `useSoftClippedBases` (the HC default), so no
/// original-soft-clip check.
pub fn calc_genotype_likelihoods_of_ref_vs_any(
    ploidy: usize,
    elements: &[RcmElement<'_>],
    ref_base: u8,
) -> RefVsAny {
    let likelihood_count = ploidy + 1;
    let log10_ploidy = (ploidy as f64).java_log10();
    let mut gl = vec![0.0f64; likelihood_count];
    let (mut ref_depth, mut non_ref_depth) = (0i32, 0i32);
    let mut read_count = 0usize;
    for e in elements {
        let qual = if e.flags.is_deletion {
            REF_MODEL_DELETION_QUAL
        } else {
            e.flags.qual
        };
        if qual <= BASE_QUAL_THRESHOLD && !e.flags.is_deletion {
            continue;
        }
        read_count += 1;
        // isAltAfterAssembly
        let is_alt = e.flags.read_base != ref_base || e.flags.is_deletion;
        let (reference_likelihood, non_ref_likelihood) = if is_alt {
            non_ref_depth += 1;
            (
                qual_to_error_prob_log10_byte(qual) + LOG10_ONE_THIRD,
                qual_to_prob_log10_byte(qual),
            )
        } else {
            ref_depth += 1;
            (
                qual_to_prob_log10_byte(qual),
                qual_to_error_prob_log10_byte(qual) + LOG10_ONE_THIRD,
            )
        };
        gl[0] += reference_likelihood + log10_ploidy;
        gl[likelihood_count - 1] += non_ref_likelihood + log10_ploidy;
        let (mut i, mut j) = (1usize, likelihood_count.saturating_sub(2));
        while i + 1 < likelihood_count {
            gl[i] += approximate_log10_sum_log10_pair(
                reference_likelihood + (j as f64).java_log10(),
                non_ref_likelihood + (i as f64).java_log10(),
            );
            i += 1;
            j = j.saturating_sub(1);
        }
    }
    let denominator = read_count as f64 * log10_ploidy;
    for g in &mut gl {
        *g -= denominator;
    }
    RefVsAny {
        genotype_likelihoods: gl,
        ref_depth,
        non_ref_depth,
    }
}

/// `initializeIndelPLCache(ploidy)[nInformativeReads]` as log10 likelihoods.
pub fn indel_log10_likelihoods(ploidy: usize, n_informative_reads: usize) -> Vec<f64> {
    let n = n_informative_reads.min(MAX_N_INDEL_INFORMATIVE_READS) as f64;
    let mut out = vec![0.0f64; ploidy + 1];
    if n == 0.0 {
        return out;
    }
    let no_indel = qual_to_prob_log10_byte(INDEL_QUAL);
    let indel = qual_to_error_prob_log10_byte(INDEL_QUAL);
    let denominator = -(ploidy as f64).java_log10();
    out[0] = n * no_indel;
    for alt_count in 1..=ploidy {
        let ref_acc = no_indel + ((ploidy - alt_count) as f64).java_log10();
        let alt_acc = indel + (alt_count as f64).java_log10();
        out[alt_count] = n * (approximate_log10_sum_log10_pair(ref_acc, alt_acc) + denominator);
    }
    out
}

/// `getGLwithWorstGQ(gl1, gl2)`: Java returns `gl1` when `GQ(gl1) > GQ(gl2)` with
/// `GQ = getGQLog10FromLikelihoods(HOM_REF, gls)` (a negative log10 error), else `gl2`.
fn gl_with_worst_gq<'a>(gl1: &'a [f64], gl2: &'a [f64]) -> &'a [f64] {
    if gq_log10_from_likelihoods(0, gl1) > gq_log10_from_likelihoods(0, gl2) {
        gl1
    } else {
        gl2
    }
}

/// `GATKVariantContextUtils.calculateGQFromPLs`: second-smallest minus smallest PL.
pub fn calculate_gq_from_pls(pls: &[i32]) -> i32 {
    let (mut first, mut second) = (pls[0], pls[1]);
    if first > second {
        std::mem::swap(&mut first, &mut second);
    }
    for &c in &pls[2..] {
        if c >= second {
            continue;
        }
        if c <= first {
            second = first;
            first = c;
        } else {
            second = c;
        }
    }
    second - first
}

/// htsjdk `Nucleotide.intersect` (IUPAC masks; anything else, the gap included, is empty).
fn nucleotide_mask(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => 0b0001,
        b'C' => 0b0010,
        b'G' => 0b0100,
        b'T' | b'U' => 0b1000,
        b'R' => 0b0101,
        b'Y' => 0b1010,
        b'S' => 0b0110,
        b'W' => 0b1001,
        b'K' => 0b1100,
        b'M' => 0b0011,
        b'B' => 0b1110,
        b'D' => 0b1101,
        b'H' => 0b1011,
        b'V' => 0b0111,
        b'N' | b'X' => 0b1111,
        _ => 0,
    }
}

fn is_mismatch_and_not_an_alignment_gap(read_base: u8, ref_base: u8) -> bool {
    nucleotide_mask(read_base) & nucleotide_mask(ref_base) == 0 && read_base != GAP
}

/// `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne(read, GAP, 0)`, including Java's
/// quirk that soft-clipped bases size the padded arrays but are skipped like insertions.
fn bases_and_quals_aligned_one_to_one(read: &Record) -> (Vec<u8>, Vec<u8>) {
    let bases = read.seq().as_bytes();
    let quals = read.qual().to_vec();
    let cigar = read.cigar();
    if !cigar
        .iter()
        .any(|c| matches!(c, Cigar::Ins(_) | Cigar::Del(_)))
    {
        return (bases, quals);
    }
    let n: usize = cigar
        .iter()
        .map(|c| match c {
            Cigar::Match(l)
            | Cigar::Equal(l)
            | Cigar::Diff(l)
            | Cigar::Del(l)
            | Cigar::RefSkip(l)
            | Cigar::SoftClip(l) => *l as usize,
            _ => 0,
        })
        .sum();
    let mut pb = vec![0u8; n];
    let mut pq = vec![0u8; n];
    let (mut lit, mut pad) = (0usize, 0usize);
    for c in cigar.iter() {
        match c {
            Cigar::Ins(l) | Cigar::SoftClip(l) => lit += *l as usize,
            Cigar::Match(l) | Cigar::Equal(l) | Cigar::Diff(l) => {
                let l = *l as usize;
                pb[pad..pad + l].copy_from_slice(&bases[lit..lit + l]);
                pq[pad..pad + l].copy_from_slice(&quals[lit..lit + l]);
                lit += l;
                pad += l;
            }
            Cigar::Del(l) | Cigar::RefSkip(l) => {
                for _ in 0..*l {
                    pb[pad] = GAP;
                    pq[pad] = 0;
                    pad += 1;
                }
            }
            _ => {}
        }
    }
    (pb, pq)
}

/// Growable `java.util.BitSet` stand-in.
#[derive(Clone, Default)]
struct BitSet(Vec<bool>);

impl BitSet {
    fn set(&mut self, i: usize, v: bool) {
        if i >= self.0.len() {
            if !v {
                return;
            }
            self.0.resize(i + 1, false);
        }
        self.0[i] = v;
    }
    fn get(&self, i: usize) -> bool {
        self.0.get(i).copied().unwrap_or(false)
    }
    fn flip(&mut self, from: usize, to: usize) {
        for i in from..to {
            let v = self.get(i);
            self.set(i, !v);
        }
    }
}

fn calculate_baseline_mm_qualities(
    read_bases: &[u8],
    read_quals: &[u8],
    read_start: usize,
    ref_bases: &[u8],
    ref_start: usize,
) -> Vec<i32> {
    let n = (read_bases.len() - read_start).min(ref_bases.len() - ref_start);
    let mut results = vec![0i32; n];
    let mut sum = 0i32;
    for i in (0..n).rev() {
        if is_mismatch_and_not_an_alignment_gap(
            read_bases[read_start + i],
            ref_bases[ref_start + i],
        ) {
            sum += i32::from(read_quals[read_start + i]);
        }
        results[i] = sum;
    }
    results
}

#[allow(clippy::too_many_arguments)]
fn traverse_end_of_read_for_indel_mismatches(
    informative: &mut BitSet,
    read_start: usize,
    read_bases: &[u8],
    read_quals: &[u8],
    last_read_base_to_mark_as_indel_relevant: i64,
    secondary_read_break_position: i64,
    ref_start: usize,
    ref_bases: &[u8],
    baseline_mm_sums: &[i32],
    indel_size: usize,
    insertion: bool,
) {
    let global_cost = baseline_mm_sums[0];
    let mut base_quality_sum = 0i32;
    let insertion_length = if insertion { indel_size } else { 0 } as i64;
    let deletion_length = if insertion { 0 } else { indel_size } as i64;
    let n_direct = (read_bases.len() as i64 - read_start as i64 - insertion_length)
        .min(ref_bases.len() as i64 - ref_start as i64 - deletion_length);
    let mut read_offset = n_direct + insertion_length - 1;
    let mut ref_offset = n_direct + deletion_length - 1;
    while read_offset >= 0 && ref_offset >= 0 {
        let read_base = read_bases[read_start + read_offset as usize];
        let ref_base = ref_bases[ref_start + ref_offset as usize];
        if is_mismatch_and_not_an_alignment_gap(read_base, ref_base) {
            base_quality_sum += i32::from(read_quals[read_start + read_offset as usize]);
            if base_quality_sum > global_cost {
                break;
            }
        }
        let site = read_offset.min(ref_offset) as usize;
        if read_bases[read_start + site] != GAP
            && ((read_start + site) as i64) < last_read_base_to_mark_as_indel_relevant
            && ((read_start + site) as i64) <= secondary_read_break_position
            && baseline_mm_sums[site] >= base_quality_sum
        {
            informative.set(read_start + site, true);
        }
        read_offset -= 1;
        ref_offset -= 1;
    }
}

/// `readHasNoPlausibleIdealsOfSize` bit computation for one read (cached by the caller).
fn indel_informative_bases(
    read: &Record,
    read_start: usize,
    ref_bases: &[u8],
    ref_start: usize,
    max_indel_size: usize,
) -> BitSet {
    let mut informative = BitSet::default();
    let read_len = read.seq_len();
    if read_len < read_start + max_indel_size || ref_bases.len() < ref_start + max_indel_size {
        return informative;
    }
    let secondary_read_break_position = read_len as i64 - max_indel_size as i64;
    let (read_bases, read_quals) = bases_and_quals_aligned_one_to_one(read);
    if read_bases.len() <= read_start || read_bases.len() - read_start <= max_indel_size {
        return informative;
    }
    let (last_mark, reference_was_shorter) =
        if read_bases.len() < ref_bases.len() - ref_start + read_start + 1 {
            ((read_bases.len() - max_indel_size) as i64, false)
        } else {
            (
                (ref_bases.len() - ref_start + read_start) as i64 - max_indel_size as i64 + 1,
                true,
            )
        };
    let baseline =
        calculate_baseline_mm_qualities(&read_bases, &read_quals, read_start, ref_bases, ref_start);
    for indel_size in 1..=max_indel_size {
        for insertion in [false, true] {
            traverse_end_of_read_for_indel_mismatches(
                &mut informative,
                read_start,
                &read_bases,
                &read_quals,
                last_mark,
                secondary_read_break_position,
                ref_start,
                ref_bases,
                &baseline,
                indel_size,
                insertion,
            );
        }
    }
    if last_mark <= secondary_read_break_position {
        informative.flip(0, last_mark.max(0) as usize);
        if reference_was_shorter && last_mark >= 1 {
            informative.set(last_mark as usize - 1, false);
        }
    } else {
        informative.flip(0, (secondary_read_break_position + 1).max(0) as usize);
    }
    informative
}

/// Per-`calculateRefConfidence` cache of [`indel_informative_bases`] (Java's transient
/// `IDL` attribute: computed at the read's first pileup position, then only read).
#[derive(Default)]
pub struct IndelInformativenessCache(HashMap<usize, BitSet>);

/// `calcNReadsWithNoPlausibleIndelsReads`.
pub fn calc_n_reads_with_no_plausible_indels(
    elements: &[RcmElement<'_>],
    pileup_offset_into_ref: usize,
    ref_bases: &[u8],
    max_indel_size: usize,
    cache: &mut IndelInformativenessCache,
) -> usize {
    let mut n_informative = 0usize;
    for e in elements {
        if e.flags.is_before_deletion_start || e.flags.is_before_insertion || e.flags.is_deletion {
            continue;
        }
        let offset = e.cigar_modified_offset;
        let bits = cache.0.entry(e.read_id).or_insert_with(|| {
            indel_informative_bases(
                e.read,
                offset,
                ref_bases,
                pileup_offset_into_ref,
                max_indel_size,
            )
        });
        if bits.get(offset) {
            n_informative += 1;
            if n_informative > MAX_N_INDEL_INFORMATIVE_READS {
                return MAX_N_INDEL_INFORMATIVE_READS;
            }
        }
    }
    n_informative
}

/// One reference-model site (`makeReferenceConfidenceVariantContext`).
#[derive(Debug, Clone, PartialEq)]
pub struct RefModelSite {
    pub position_1based: u64,
    pub ref_base: u8,
    /// `[refDepth, nonRefDepth]`.
    pub ad: [i32; 2],
    pub dp: i32,
    pub pls: Vec<i32>,
    pub gq: i32,
}

/// `makeReferenceConfidenceVariantContext` + `doIndelRefConfCalc` + `addGenotypeData`.
/// `ref_bases` is the reference haplotype (padded span); `ref_offset` the locus in it.
pub fn make_reference_confidence_site(
    ploidy: usize,
    ref_bases: &[u8],
    ref_offset: usize,
    position_1based: u64,
    elements: &[RcmElement<'_>],
    cache: &mut IndelInformativenessCache,
) -> RefModelSite {
    let ref_base = ref_bases[ref_offset];
    let calc = calc_genotype_likelihoods_of_ref_vs_any(ploidy, elements, ref_base);
    let snp = calc.capped_by_hom_ref();
    let n_indel = calc_n_reads_with_no_plausible_indels(
        elements,
        ref_offset,
        ref_bases,
        INDEL_SIZE_TO_ELIMINATE_IN_REF_MODEL,
        cache,
    );
    let indel = indel_log10_likelihoods(ploidy, n_indel);
    let pls = gls_to_pls(gl_with_worst_gq(&indel, &snp));
    let gq = calculate_gq_from_pls(&pls);
    RefModelSite {
        position_1based,
        ref_base,
        ad: [calc.ref_depth, calc.non_ref_depth],
        dp: calc.ref_depth + calc.non_ref_depth,
        pls,
        gq,
    }
}

/// `AssemblyBasedCallerUtils.getPileupsOverReference`: `LocusIteratorByState` with deletions
/// included and `N` skipped, one (possibly empty) pileup per position of `[start, end]`.
/// LIBS leaves out bases inside the adaptor (`ReadUtils.isBaseInsideAdaptor`).
pub fn pileups_over_reference<'a>(
    reads: &[&'a Record],
    start_1based: u64,
    end_1based: u64,
) -> Vec<Vec<RcmElement<'a>>> {
    let n = (end_1based + 1).saturating_sub(start_1based) as usize;
    let mut pileups: Vec<Vec<RcmElement<'a>>> = (0..n).map(|_| Vec::new()).collect();
    let mut order: Vec<usize> = (0..reads.len()).collect();
    // `reads.sort(new ReadCoordinateComparator(readsHeader))` before LocusIteratorByState.
    order.sort_by(|&a, &b| {
        crate::assembly_region_finalize::java_read_coordinate_compare(reads[a], reads[b]).cmp(&0)
    });
    for read_id in order {
        let read = reads[read_id];
        if read.is_unmapped() {
            continue;
        }
        let cigar: Vec<Cigar> = read.cigar().iter().copied().collect();
        let read_start = read.pos() as u64 + 1;
        let read_end = crate::read_unclip::alignment_end_1based(read).max(0) as u64;
        let soft_start = {
            let mut s = read.pos();
            for c in &cigar {
                match c {
                    Cigar::SoftClip(l) => s -= i64::from(*l),
                    Cigar::HardClip(_) => {}
                    _ => break,
                }
            }
            s + 1
        };
        let lo = read_start.max(start_1based);
        let hi = read_end.min(end_1based);
        let mut pos = lo;
        while pos <= hi {
            if let Some(flags) = crate::pileup_element::pileup_element_flags_at_ref(
                read.pos(),
                &cigar,
                &read.seq().as_bytes(),
                read.qual(),
                pos as i64 - 1,
            ) {
                if !crate::read_unclip::is_base_inside_adaptor(read, pos as i64) {
                    pileups[(pos - start_1based) as usize].push(RcmElement {
                        read,
                        read_id,
                        flags,
                        cigar_modified_offset: (pos as i64 - soft_start) as usize,
                    });
                }
            }
            pos += 1;
        }
    }
    pileups
}

/// One output of [`calculate_ref_confidence`].
#[derive(Debug, Clone, PartialEq)]
pub enum RcmRecord {
    /// The variant call (index into `calls`) that starts at this position.
    Call(usize),
    Site(RefModelSite),
}

/// `calculateRefConfidence`: one record per position of the region span. A position where
/// the overlapping call with the largest start begins there emits that call; every other
/// position (inside a deletion call too) gets a reference-model site.
/// `ref_bases` is the reference haplotype over the padded span starting at `padded_start_1based`;
/// `calls` holds each call's `(start, end)`.
pub fn calculate_ref_confidence(
    ploidy: usize,
    ref_bases: &[u8],
    padded_start_1based: u64,
    span: (u64, u64),
    reads: &[&Record],
    calls: &[(u64, u64)],
) -> Vec<RcmRecord> {
    let pileups = pileups_over_reference(reads, span.0, span.1);
    let mut cache = IndelInformativenessCache::default();
    let mut out = Vec::with_capacity(pileups.len());
    for (i, pileup) in pileups.iter().enumerate() {
        let pos = span.0 + i as u64;
        let overlapping = calls
            .iter()
            .enumerate()
            .filter(|(_, &(s, e))| s <= pos && pos <= e)
            .fold(None::<(usize, u64)>, |best, (k, &(s, _))| match best {
                Some((_, bs)) if s <= bs => best,
                _ => Some((k, s)),
            });
        match overlapping {
            Some((k, s)) if s == pos => out.push(RcmRecord::Call(k)),
            _ => out.push(RcmRecord::Site(make_reference_confidence_site(
                ploidy,
                ref_bases,
                (pos - padded_start_1based) as usize,
                pos,
                pileup,
                &mut cache,
            ))),
        }
    }
    out
}

/// `HaplotypeCallerArgumentCollection.GVCFGQBands` default: 1..=60, 70, 80, 90, 99.
pub fn default_gvcf_gq_bands() -> Vec<i32> {
    let mut v: Vec<i32> = (1..=60).collect();
    v.extend([70, 80, 90, 99]);
    v
}

/// `VCFConstants.MAX_GENOTYPE_QUAL`.
const MAX_GENOTYPE_QUAL: i32 = 99;

/// `HomRefBlock` (without posteriors).
#[derive(Debug, Clone, PartialEq)]
pub struct HomRefBlock {
    pub contig: String,
    pub start: u64,
    pub end: u64,
    pub ref_base: u8,
    pub ploidy: usize,
    band: (i32, i32),
    min_pls: Vec<i32>,
    dps: Vec<i32>,
}

impl HomRefBlock {
    /// `getMinGQ` (= `calculateGQFromPLs(minPLs)`).
    pub fn min_gq(&self) -> i32 {
        calculate_gq_from_pls(&self.min_pls)
    }
    pub fn min_pls(&self) -> &[i32] {
        &self.min_pls
    }
    pub fn min_dp(&self) -> i32 {
        self.dps.iter().copied().min().unwrap_or(0)
    }
    /// `getMedianDP`: `Math.round(MathUtils.median(DPs))`, the mean of the middle two for an
    /// even count.
    pub fn median_dp(&self) -> i32 {
        let mut v = self.dps.clone();
        v.sort_unstable();
        let n = v.len();
        if n == 0 {
            return 0;
        }
        let m = if n % 2 == 1 {
            f64::from(v[n / 2])
        } else {
            (f64::from(v[n / 2 - 1]) + f64::from(v[n / 2])) / 2.0
        };
        crate::java_math::round(m) as i32
    }
}

/// What the combiner emits, in order.
#[derive(Debug, Clone, PartialEq)]
pub enum GvcfOutput<R> {
    Block(HomRefBlock),
    Record(R),
}

/// `GVCFBlockCombiner` (`floorBlocks = false`). Hom-ref sites merge into GQ-band blocks; any
/// other record closes the current block and passes through.
pub struct GvcfBlockCombiner<R> {
    partitions: Vec<(i32, i32)>,
    current: Option<HomRefBlock>,
    next_available_start: Option<(String, u64)>,
    out: Vec<GvcfOutput<R>>,
}

impl<R> GvcfBlockCombiner<R> {
    pub fn new(gq_bands: &[i32]) -> Self {
        let mut partitions = Vec::new();
        let mut last = 0;
        for &v in gq_bands {
            partitions.push((last, v));
            last = v;
        }
        if last <= MAX_GENOTYPE_QUAL {
            partitions.push((last, MAX_GENOTYPE_QUAL + 1));
        }
        Self {
            partitions,
            current: None,
            next_available_start: None,
            out: Vec::new(),
        }
    }

    fn partition_of(&self, gq: i32) -> (i32, i32) {
        *self
            .partitions
            .iter()
            .find(|&&(lo, hi)| gq >= lo && gq < hi)
            .expect("GQ partitions cover 0..=99")
    }

    /// `GVCFBlock.isContiguous`: `vc.withinDistanceOf(block, 1)`.
    fn contiguous(&self, contig: &str, start: u64, end: u64) -> bool {
        self.current
            .as_ref()
            .is_some_and(|b| b.contig == contig && start <= b.end + 1 && end + 1 >= b.start)
    }

    fn emit_current_block(&mut self) {
        if let Some(b) = self.current.take() {
            self.out.push(GvcfOutput::Block(b));
        }
    }

    /// A reference-model site (hom-ref, `[ref, <NON_REF>]`).
    pub fn submit_site(&mut self, contig: &str, site: &RefModelSite, ploidy: usize) {
        let pos = site.position_1based;
        if self.current.is_some() && !self.contiguous(contig, pos, pos) {
            self.emit_current_block();
        }
        // addHomRefSite
        if let Some((c, nas)) = self.next_available_start.clone() {
            if pos <= nas && c == contig && pos <= nas {
                return;
            }
            self.next_available_start = None;
        }
        let gq = site.gq.min(MAX_GENOTYPE_QUAL);
        let mergeable = self.current.as_ref().is_some_and(|b| {
            gq >= b.band.0
                && gq < b.band.1
                && b.ploidy == ploidy
                && b.min_pls.len() == site.pls.len()
        });
        if mergeable {
            let b = self.current.as_mut().expect("current block");
            for (m, &p) in b.min_pls.iter_mut().zip(&site.pls) {
                *m = (*m).min(p);
            }
            b.end = pos;
            b.dps.push(site.dp.max(0));
        } else {
            self.emit_current_block();
            let band = self.partition_of(gq);
            self.current = Some(HomRefBlock {
                contig: contig.to_string(),
                start: pos,
                end: pos,
                ref_base: site.ref_base,
                ploidy,
                band,
                min_pls: site.pls.clone(),
                dps: vec![site.dp.max(0)],
            });
        }
    }

    /// Any other record (a variant call), spanning `[start, end]`.
    pub fn submit_record(&mut self, contig: &str, start: u64, end: u64, record: R) {
        if self.current.is_some() && !self.contiguous(contig, start, end) {
            self.emit_current_block();
        }
        self.emit_current_block();
        self.next_available_start = Some((contig.to_string(), end));
        self.out.push(GvcfOutput::Record(record));
    }

    /// `signalEndOfInput` and drain.
    pub fn finish(mut self) -> Vec<GvcfOutput<R>> {
        self.emit_current_block();
        self.out
    }

    /// Drain what is finalized so far (everything but the open block).
    pub fn take_finalized(&mut self) -> Vec<GvcfOutput<R>> {
        std::mem::take(&mut self.out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indel_cache_zero_reads_is_flat() {
        assert_eq!(indel_log10_likelihoods(2, 0), vec![0.0, 0.0, 0.0]);
        let g = indel_log10_likelihoods(2, 41);
        assert_eq!(g, indel_log10_likelihoods(2, 40));
        assert!(g[0] > g[1] && g[1] > g[2]);
    }

    #[test]
    fn gq_from_pls_is_second_minus_first() {
        assert_eq!(calculate_gq_from_pls(&[0, 30, 450]), 30);
        assert_eq!(calculate_gq_from_pls(&[60, 0, 12]), 12);
    }

    #[test]
    fn iupac_intersection() {
        assert!(!is_mismatch_and_not_an_alignment_gap(b'A', b'A'));
        assert!(is_mismatch_and_not_an_alignment_gap(b'A', b'C'));
        assert!(!is_mismatch_and_not_an_alignment_gap(b'N', b'C'));
        assert!(!is_mismatch_and_not_an_alignment_gap(b'-', b'C'));
    }

    fn site(pos: u64, gq: i32, dp: i32, pls: Vec<i32>) -> RefModelSite {
        RefModelSite {
            position_1based: pos,
            ref_base: b'A',
            ad: [dp, 0],
            dp,
            pls,
            gq,
        }
    }

    #[test]
    fn combiner_bands_blocks_and_skips_sites_under_a_call() {
        let mut c: GvcfBlockCombiner<&str> = GvcfBlockCombiner::new(&default_gvcf_gq_bands());
        c.submit_site("1", &site(10, 99, 30, vec![0, 99, 1000]), 2);
        c.submit_site("1", &site(11, 120, 32, vec![0, 120, 1800]), 2);
        c.submit_site("1", &site(12, 40, 20, vec![0, 40, 600]), 2);
        c.submit_record("1", 13, 15, "del");
        c.submit_site("1", &site(14, 99, 30, vec![0, 99, 990]), 2); // under the deletion: skipped
        c.submit_site("1", &site(16, 99, 31, vec![0, 99, 990]), 2);
        let out = c.finish();
        assert_eq!(out.len(), 4);
        match &out[0] {
            GvcfOutput::Block(b) => {
                assert_eq!(
                    (b.start, b.end, b.min_gq(), b.min_dp(), b.median_dp()),
                    (10, 11, 99, 30, 31)
                );
                assert_eq!(b.min_pls(), &[0, 99, 1000]);
            }
            _ => panic!(),
        }
        assert!(matches!(&out[1], GvcfOutput::Block(b) if b.start == 12 && b.end == 12));
        assert!(matches!(&out[2], GvcfOutput::Record("del")));
        assert!(matches!(&out[3], GvcfOutput::Block(b) if b.start == 16));
    }

    #[test]
    fn bitset_flip_and_set() {
        let mut b = BitSet::default();
        b.set(3, true);
        b.flip(0, 5);
        assert_eq!(
            (0..6).map(|i| b.get(i)).collect::<Vec<_>>(),
            vec![true, true, true, false, true, false]
        );
    }
}
