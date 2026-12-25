//! GATK `HaplotypeCallerGenotypingEngine`: the genotyping itself lives in [`gatk_genotyping`]
//! (faithful port of `assignGenotypeLikelihoods` / `calculateGenotypes`); this module holds the
//! call types the emit path consumes and the genotyping configuration.

mod config;
pub mod gatk_genotyping;
mod semantics;
pub use config::{
    HcGenotypingConfig, DEFAULT_INFORMATIVE_READ_OVERLAP_MARGIN, DEFAULT_STAND_EMIT_CONFIDENCE,
};
pub use semantics::GenotypingSemantics;

use crate::event_map::VariationEvent;
use crate::genotyping::{GenotypeFormatFields, HaplotypeLikelihoodAggregation};
use crate::haplotype::Haplotype;
use crate::region_read_likelihood::RegionReadLikelihood;
use rust_htslib::bam::Record;

/// Why a variation event did not become a [`GenotypedSiteCall`] (P12 trace / A2).
/// # Invariants
/// Mutually exclusive reject categories for diagnostic traces.
/// # Ownership
/// [`Copy`] reason tag.
/// # Mutation
/// Immutable reject label.
/// # Biological assumptions
/// Distinguishes missing hap support / GLs / confidence / GQ failures.
/// # Java equivalence
/// Rust-native reject taxonomy for GATK genotyping emit failures (parity traces).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GenotypeRejectReason {
    NoAltHapSupport,
    NoReadLikelihoods,
    VariantNotConfident,
    LowGq,
}

/// One genotyped variant site from `assignGenotypeLikelihoods` (biallelic).
/// # Invariants
/// `event` is the VCF-ready variation; `genotype` holds PL/GQ/AD and haplotype indices for the site.
/// # Ownership
/// Owns event and genotype result for emit / filtering.
/// # Mutation
/// Immutable after successful genotyping of the site.
/// # Biological assumptions
/// Biallelic (or primary-alt) site successfully assigned a diploid genotype.
/// # Java equivalence
/// GATK `assignGenotypeLikelihoods` per-site call product.
#[derive(Debug, Clone)]
pub struct GenotypedSiteCall {
    pub event: VariationEvent,
    pub genotype: RegionGenotypeResult,
    /// Additional ALTs when this call is a pre-genotype merged site (6R.61). Empty for biallelics.
    pub extra_alt_alleles: Vec<String>,
    /// Unused-ALT subset ran after merged genotyping (6R.62). Reverse-trim (6R.63) may then
    /// rewrite alleles (`TG/CG` → `T/C`); keep this flag so ASM-8 pileup AD cannot replace
    /// the merged-site FORMAT AD/PL.
    pub post_merge_unused_alt_subset: bool,
    /// Java `VariantContext.log10PError` from `AlleleFrequencyCalculator.calculate` on the
    /// pre-subset merged VC. `None` → QUAL from emitted biallelic GLs.
    pub qual_log10_p_error: Option<f64>,
    /// 6R.180: per-variant genotyping `AlleleLikelihoods` after retainEvidence /
    /// cluster-coupled / sparse narrowing (`calculateGLsForThisEvent` input).
    /// Empty → annotations keep the region-wide PairHMM matrix.
    pub annotation_likelihoods: Vec<RegionReadLikelihood>,
    /// Pre-trim reference and kept output alts, set only when reverse trim
    /// changes the emitted representation (`TG/CG` → `T/C`). Annotation allele
    /// selection uses this pair; VCF alleles stay on `event`.
    pub annotation_output_alleles: Option<(String, Vec<String>)>,
    /// `AFCalculationResult.getAlleleCountAtMLE` per output ALT (MLEAC), when known.
    pub mle_ac: Vec<i32>,
    /// Annotation evidence from `gatk_genotyping` (decisions, INFO DP, MQ).
    pub gatk_annotation: Option<gatk_genotyping::GatkCallAnnotationEvidence>,
}

impl GenotypedSiteCall {
    pub fn new(event: VariationEvent, genotype: RegionGenotypeResult) -> Self {
        Self {
            event,
            genotype,
            extra_alt_alleles: Vec::new(),
            post_merge_unused_alt_subset: false,
            qual_log10_p_error: None,
            annotation_likelihoods: Vec::new(),
            mle_ac: Vec::new(),
            gatk_annotation: None,
            annotation_output_alleles: None,
        }
    }
}

/// Genotyping outcome for one active assembly region.
/// # Invariants
/// Haplotype indices refer to the region's haplotype list; GLs/FORMAT are diploid site-shaped.
/// # Ownership
/// Owns aggregation, GL vector, and FORMAT fields.
/// # Mutation
/// Immutable summary for a region or embedded in [`GenotypedSiteCall`].
/// # Biological assumptions
/// Dominant REF/ALT haplotype pair and genotype fields for the region/site.
/// # Java equivalence
/// GATK genotyping engine region/site genotype assignment outputs.
#[derive(Debug, Clone)]
pub struct RegionGenotypeResult {
    pub aggregation: HaplotypeLikelihoodAggregation,
    pub best_haplotype_index: usize,
    pub ref_haplotype_index: usize,
    pub alt_haplotype_index: usize,
    pub genotype_log10_likelihoods: Vec<f64>,
    pub format: GenotypeFormatFields,
}

/// Pick REF and dominant ALT haplotype indices (G.1.1 allele-subsetting lite).
pub fn subset_biallelic_haplotype_indices(
    aggregation: &HaplotypeLikelihoodAggregation,
    haplotypes: &[Haplotype],
) -> (usize, usize) {
    if haplotypes.is_empty() || aggregation.haplotype_log10_sums.is_empty() {
        return (0, 0);
    }
    let ref_idx = haplotypes.iter().position(|h| h.is_reference).unwrap_or(0);
    let alt_idx = haplotypes
        .iter()
        .enumerate()
        .filter(|(i, h)| {
            *i != ref_idx && !h.is_reference && aggregation.haplotype_log10_sums.get(*i).is_some()
        })
        .max_by(|a, b| {
            aggregation.haplotype_log10_sums[a.0].total_cmp(&aggregation.haplotype_log10_sums[b.0])
        })
        .map(|(i, _)| i)
        .unwrap_or(ref_idx);
    (ref_idx, alt_idx)
}

/// GATK default HC (non-BQD): `variantCallingRelevantOverlap.overlaps(read)` on alignment coords.
pub fn java_alignment_read_overlaps_interval(
    rec: &Record,
    start_1based: u64,
    end_1based: u64,
    margin: i32,
) -> bool {
    let read_start = (rec.pos() + 1).max(1);
    let read_end = crate::read_unclip::alignment_end_1based(rec).max(1) as i64;
    let m = margin.max(0) as i64;
    let var_start = start_1based as i64;
    let var_end = end_1based as i64;
    var_start - m <= read_end && read_start <= var_end + m
}
