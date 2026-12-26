//! Genotyping implementation

use crate::activity_scoring::normalize_from_log10_to_linear_space;
use gatk_common::{GatkError, GatkResult};

/// One read's log10 likelihoods across candidate haplotypes.
/// # Invariants
/// `haplotype_log10_likelihoods.len` is identical across rows in an aggregation batch.
/// # Ownership
/// Owns read id and likelihood vector.
/// # Mutation
/// Immutable input to [`aggregate_haplotype_log10_likelihoods`].
/// # Biological assumptions
/// Per-read haplotype likelihoods already in log10 space (PairHMM or test fixture).
/// # Java equivalence
/// GATK `ReadLikelihoods` row slice (genotyping aggregation primitive).
#[derive(Debug, Clone, PartialEq)]
pub struct ReadLikelihoodRow {
    /// Dense likelihood-matrix row index (production reshape fills this).
    pub read_index: usize,
    /// Diagnostic / fixture id. Production `region_likelihoods_to_rows` leaves this
    /// empty to avoid per-read `format!` in the genotype hot path.
    pub read_id: String,
    pub haplotype_log10_likelihoods: Vec<f64>,
}

impl ReadLikelihoodRow {}

/// Aggregated log10 likelihood sums over all reads for each haplotype.
/// # Invariants
/// `haplotype_log10_sums.len` equals haplotype width; non-finite likelihoods skipped in the sum.
/// `read_count` is the number of input rows (including rows with all −∞).
/// # Ownership
/// Owns sum vector; returned from aggregation.
/// # Mutation
/// Immutable aggregation result.
/// # Biological assumptions
/// Sums approximate joint support for each haplotype across independent reads (log space).
/// # Java equivalence
/// Rust-native aggregation over GATK-style read×haplotype likelihood matrices.
#[derive(Debug, Clone, PartialEq)]
pub struct HaplotypeLikelihoodAggregation {
    pub haplotype_log10_sums: Vec<f64>,
    pub read_count: usize,
}

/// Aggregate read-level haplotype likelihood vectors into per-haplotype sums.
/// This is the first genotyping core primitive: we keep likelihoods in log10 space
/// and perform deterministic per-haplotype accumulation across reads.
pub fn aggregate_haplotype_log10_likelihoods(
    rows: &[ReadLikelihoodRow],
) -> GatkResult<HaplotypeLikelihoodAggregation> {
    if rows.is_empty() {
        return Ok(HaplotypeLikelihoodAggregation {
            haplotype_log10_sums: Vec::new(),
            read_count: 0,
        });
    }

    let hap_count = rows[0].haplotype_log10_likelihoods.len();
    if hap_count == 0 {
        return Err(GatkError::argument(
            "genotyping aggregation requires at least one haplotype likelihood per read",
        ));
    }

    let mut sums = vec![0.0_f64; hap_count];
    for row in rows {
        if row.haplotype_log10_likelihoods.len() != hap_count {
            return Err(GatkError::argument(format!(
                "genotyping aggregation haplotype width mismatch for read {}: got {} expected {}",
                row.read_id,
                row.haplotype_log10_likelihoods.len(),
                hap_count
            )));
        }
        for (idx, ll) in row.haplotype_log10_likelihoods.iter().copied().enumerate() {
            if !ll.is_finite() || ll == f64::NEG_INFINITY {
                continue;
            }
            sums[idx] += ll;
        }
    }

    Ok(HaplotypeLikelihoodAggregation {
        haplotype_log10_sums: sums,
        read_count: rows.len(),
    })
}

/// Pick the maximum-likelihood haplotype index from aggregated log10 sums.
/// Ties are resolved deterministically by the first (lowest index) haplotype.
pub fn best_haplotype_index(
    aggregation: &HaplotypeLikelihoodAggregation,
) -> Option<crate::bio_ids::HaplotypeIndex> {
    aggregation
        .haplotype_log10_sums
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(idx, _)| crate::bio_ids::HaplotypeIndex::new(idx))
}

/// Simple biallelic diploid prior model for genotype states [0/0, 0/1, 1/1].
/// # Invariants
/// `het_prior` and `hom_var_prior` ∈ \[0,1\] and leave positive mass for hom-ref.
/// # Ownership
/// [`Copy`] prior parameters (also nested in [`HcGenotypingConfig`](crate::hc_genotyping_engine::HcGenotypingConfig)).
/// # Mutation
/// Immutable per genotyping call.
/// # Biological assumptions
/// Diploid biallelic site with fixed het / hom-var priors (hom-ref is the remainder).
/// # Java equivalence
/// GATK genotype prior slice used with biallelic diploid PL calculation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BiallelicDiploidPriorModel {
    pub het_prior: f64,
    pub hom_var_prior: f64,
}

impl Default for BiallelicDiploidPriorModel {
    fn default() -> Self {
        Self {
            het_prior: 1e-3,
            hom_var_prior: 5e-4,
        }
    }
}

pub fn biallelic_diploid_log10_priors(model: BiallelicDiploidPriorModel) -> GatkResult<[f64; 3]> {
    if !(0.0..=1.0).contains(&model.het_prior) || !(0.0..=1.0).contains(&model.hom_var_prior) {
        return Err(GatkError::argument(
            "genotype prior model values must be in [0,1]",
        ));
    }
    let hom_ref_prior = 1.0 - model.het_prior - model.hom_var_prior;
    if hom_ref_prior <= 0.0 {
        return Err(GatkError::argument(
            "genotype prior model must leave positive probability for hom-ref",
        ));
    }
    Ok([
        hom_ref_prior.log10(),
        model.het_prior.log10(),
        model.hom_var_prior.log10(),
    ])
}

/// Normalized genotype posterior over diploid (or general) genotype indices.
/// # Invariants
/// `genotype_log10_posteriors` and `genotype_posteriors` have equal length and sum to ~1 in linear space.
/// `most_likely_genotype_index` is argmax of linear posteriors (ties: first index).
/// # Ownership
/// Owns posterior vectors; cheap to clone for emit pipelines.
/// # Mutation
/// Immutable result of [`genotype_posteriors_from_log10_likelihoods`].
/// # Biological assumptions
/// Genotype indices follow VCF diploid ordering for biallelic sites (0/0, 0/1, 1/1).
/// # Java equivalence
/// GATK `GenotypeLikelihoods` posterior normalization / best-genotype selection slice.
#[derive(Debug, Clone, PartialEq)]
pub struct GenotypePosterior {
    pub genotype_log10_posteriors: Vec<f64>,
    pub genotype_posteriors: Vec<f64>,
    pub most_likely_genotype_index: usize,
}

/// Emitted core genotype FORMAT fields for a diploid site.
/// # Invariants
/// `pl` length matches diploid genotype count for the allele set; `gq` ∈ [0, 99] after P7 capping.
/// `dp` equals sum of non-negative `ad` entries.
/// # Ownership
/// Owns PL/AD vectors and GQ/DP scalars.
/// # Mutation
/// Immutable emit snapshot from [`emit_genotype_format_fields`].
/// # Biological assumptions
/// Standard VCF FORMAT PL/GQ/AD/DP for one diploid sample at a site.
/// # Java equivalence
/// GATK / HTSJDK genotype FORMAT emission (`GenotypeBuilder` PL/GQ/AD/DP).
#[derive(Debug, Clone, PartialEq)]
pub struct GenotypeFormatFields {
    pub pl: Vec<crate::bio_ids::PhredLikelihood>,
    pub gq: crate::bio_ids::GenotypeQuality,
    pub ad: Vec<crate::bio_ids::AlleleDepth>,
    pub dp: crate::bio_ids::ReadDepth,
}

impl GenotypeFormatFields {
    /// Build from VCF/Java wire integers (negatives saturate to 0 for AD/DP/GQ/PL).
    pub fn from_wire(pl: Vec<i32>, gq: i32, ad: Vec<i32>, dp: i32) -> Self {
        use crate::bio_ids::{AlleleDepth, GenotypeQuality, PhredLikelihood, ReadDepth};
        Self {
            pl: pl
                .into_iter()
                .map(PhredLikelihood::from_i32_saturating)
                .collect(),
            gq: GenotypeQuality::from_i32_saturating(gq),
            ad: ad
                .into_iter()
                .map(AlleleDepth::from_i32_saturating)
                .collect(),
            dp: ReadDepth::from_i32_saturating(dp),
        }
    }

    /// PL vector as signed ints for VCF emit / Java PL round-trip.
    pub fn pl_as_i32(&self) -> Vec<i32> {
        self.pl.iter().map(|p| p.as_i32()).collect()
    }

    /// AD vector as signed ints for VCF emit.
    pub fn ad_as_i32(&self) -> Vec<i32> {
        self.ad.iter().map(|d| d.as_i32()).collect()
    }
}

/// Left-aligned REF/ALT alleles at a VCF position after normalization.
/// # Invariants
/// `position_1based` is the VCF POS after left-alignment (may shift from input).
/// `alternates` are non-empty for variant sites; REF is non-empty when valid.
/// # Ownership
/// Owns allele strings; produced by normalization helpers.
/// # Mutation
/// Immutable snapshot for emit/sort.
/// # Biological assumptions
/// Alleles are literal base strings on the reference contig (SNP/MNP/indel).
/// # Java equivalence
/// GATK / HTSJDK left-alignment and allele normalization (`VariantContext` allele lists).
#[derive(Debug, Clone, PartialEq)]
pub struct NormalizedVariantAlleles {
    pub position_1based: usize,
    pub reference: String,
    pub alternates: Vec<String>,
}

/// FORMAT phasing tags for one sample genotype (GT, PGT, PID, PS).
/// # Invariants
/// Phased het emits `|` GT with optional PS/PID/PGT; hom and no-call stay unphased.
/// # Ownership
/// Owns GT string and optional phase-set tags.
/// # Mutation
/// Immutable emit snapshot.
/// # Biological assumptions
/// Diploid sample; phase set applies only to heterozygous callable genotypes.
/// # Java equivalence
/// GATK VCF phasing emission (`GenotypeBuilder`, phase-set annotations).
#[derive(Debug, Clone, PartialEq)]
pub struct GenotypePhasingFields {
    pub gt: String,
    pub pgt: Option<String>,
    pub pid: Option<String>,
    pub ps: Option<i32>,
    pub phased: bool,
}

/// Site-level INFO counts: AC, AN, AF, NS, DP across called samples.
/// # Invariants
/// `ac.len` equals alt allele count; `af[i] = ac[i] / an` when `an > 0`.
/// No-call samples do not contribute to AN/NS.
/// # Ownership
/// Owns count vectors; returned from [`compute_core_variant_annotations`].
/// # Mutation
/// Immutable annotation bundle.
/// # Biological assumptions
/// Allele indices follow VCF REF=0, ALT=1.. ordering per sample genotypes.
/// # Java equivalence
/// GATK `ChromosomeCounts` / core INFO annotations (AC, AN, AF, NS, DP).
#[derive(Debug, Clone, PartialEq)]
pub struct CoreVariantAnnotations {
    pub ac: Vec<i32>,
    pub an: i32,
    pub af: Vec<f64>,
    pub ns: i32,
    pub dp: i32,
}

/// Per-sample genotype allele indices and optional depth for site INFO aggregation.
/// # Invariants
/// Allele indices are VCF-style (`-1` = no-call); must not exceed alt count at aggregation time.
/// # Ownership
/// Owns allele index vector; `dp` optional per sample.
/// # Mutation
/// Immutable input to [`compute_core_variant_annotations`].
/// # Biological assumptions
/// Diploid (or general ploidy) sample with REF/ALT indices already assigned.
/// # Java equivalence
/// GATK sample genotype / DP inputs to `VariantContext` INFO calculation.
#[derive(Debug, Clone, PartialEq)]
pub struct SampleAnnotationInput {
    pub genotype_alleles: Vec<i32>,
    pub dp: Option<i32>,
}

/// Minimal variant call record for deterministic sorting and emit scaffolding.
/// # Invariants
/// `position_1based` is 1-based VCF POS; `format_keys` lists emitted FORMAT tags.
/// # Ownership
/// Owns contig, alleles, and format key list.
/// # Mutation
/// Sort helpers reorder vectors in place; fields otherwise treated as immutable snapshots.
/// # Biological assumptions
/// Represents one variant row on a single contig with REF + ALT alleles.
/// # Java equivalence
/// Rust-native emit/sort carrier; mirrors `VariantContext` identity fields for parity dumps.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GenotypedVariantCall {
    pub contig: String,
    pub position_1based: usize,
    pub reference: String,
    pub alternates: Vec<String>,
    pub format_keys: Vec<String>,
}

/// HC output mode controlling variant vs reference-block emission.
/// # Invariants
/// Each mode maps to a fixed [`LocusEmissionDecision`] for variant vs non-variant loci.
/// # Ownership
/// [`Copy`] enum; no allocation.
/// # Mutation
/// Immutable discriminant selected at engine configuration time.
/// # Biological assumptions
/// VCF emits variants only; GVCF emits blocks; BP-resolution emits per-base hom-ref sites.
/// # Java equivalence
/// GATK `-emit-ref-confidence` / HC emit mode (`VariantCallingMode`, gVCF vs VCF).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EmitMode {
    Vcf,
    Gvcf,
    BpResolution,
}

#[inline]
fn expected_diploid_genotype_count(allele_count: usize) -> usize {
    allele_count.saturating_mul(allele_count + 1) / 2
}

/// `--output-mode` / `-ERC` value to [`EmitMode`].
pub fn emit_mode_from_output_mode(mode: &str) -> EmitMode {
    match mode {
        "GVCF" => EmitMode::Gvcf,
        "BP_RESOLUTION" => EmitMode::BpResolution,
        _ => EmitMode::Vcf,
    }
}

fn trim_common_allele_context(position_1based: &mut usize, alleles: &mut [String]) {
    if alleles.is_empty() {
        return;
    }
    loop {
        if alleles.iter().any(|a| a.len() <= 1) {
            break;
        }
        let first = alleles[0].as_bytes()[0];
        if alleles.iter().all(|a| a.as_bytes()[0] == first) {
            for a in alleles.iter_mut() {
                a.remove(0);
            }
            *position_1based += 1;
        } else {
            break;
        }
    }
    loop {
        if alleles.iter().any(|a| a.len() <= 1) {
            break;
        }
        let first = alleles[0].as_bytes()[alleles[0].len() - 1];
        if alleles.iter().all(|a| a.as_bytes()[a.len() - 1] == first) {
            for a in alleles.iter_mut() {
                a.pop();
            }
        } else {
            break;
        }
    }
}

/// Normalize emitted alleles via minimal trimming and repeat-aware left alignment.
/// Inputs are expected in VCF representation (1-based `position_1based`,
/// non-empty REF and ALT alleles). `contig_bases` must contain the full contig sequence.
pub fn normalize_variant_alleles_left_aligned(
    position_1based: usize,
    reference: &str,
    alternates: &[String],
    contig_bases: &str,
) -> GatkResult<NormalizedVariantAlleles> {
    if position_1based == 0 {
        return Err(GatkError::argument(
            "variant position must be 1-based and >= 1",
        ));
    }
    if reference.is_empty() || alternates.is_empty() || alternates.iter().any(|a| a.is_empty()) {
        return Err(GatkError::argument(
            "variant normalization requires non-empty REF and ALT alleles",
        ));
    }
    let contig_len = contig_bases.len();
    if position_1based > contig_len {
        return Err(GatkError::argument(
            "variant normalization position is outside contig sequence",
        ));
    }

    let mut pos = position_1based;
    let mut alleles = std::iter::once(reference.to_string())
        .chain(alternates.iter().cloned())
        .collect::<Vec<_>>();

    trim_common_allele_context(&mut pos, &mut alleles);

    // Left-align in repetitive context for indel-like alleles by rotating one base left.
    let has_length_difference = alleles.iter().skip(1).any(|a| a.len() != alleles[0].len());
    if has_length_difference {
        while pos > 1 {
            let prev_base = contig_bases.as_bytes()[pos - 2] as char;
            let can_shift = alleles.iter().all(|a| {
                if let Some(last) = a.chars().last() {
                    last == prev_base
                } else {
                    false
                }
            });
            if !can_shift {
                break;
            }
            for a in alleles.iter_mut() {
                let mut rotated = String::with_capacity(a.len());
                rotated.push(prev_base);
                rotated.push_str(&a[..a.len() - 1]);
                *a = rotated;
            }
            pos -= 1;
            trim_common_allele_context(&mut pos, &mut alleles);
        }
    }

    Ok(NormalizedVariantAlleles {
        position_1based: pos,
        reference: alleles[0].clone(),
        alternates: alleles[1..].to_vec(),
    })
}

fn allele_to_gt_token(allele: i32) -> String {
    if allele < 0 {
        ".".to_string()
    } else {
        allele.to_string()
    }
}

/// Emit phasing-related genotype fields with conservative parity-minded semantics:
/// set exists.
/// Emit `PGT/PID/PS` only for phased calls.
pub fn emit_genotype_phasing_fields(
    alleles: &[i32],
    phasing_enabled: bool,
    phase_set: Option<i32>,
) -> GatkResult<GenotypePhasingFields> {
    if alleles.is_empty() {
        return Err(GatkError::argument(
            "phasing field emission requires at least one allele",
        ));
    }

    let is_diploid = alleles.len() == 2;
    let has_missing = alleles.iter().any(|a| *a < 0);
    let is_het = is_diploid && alleles[0] != alleles[1];
    let phased = phasing_enabled && phase_set.is_some() && is_het && !has_missing;
    let separator = if phased { "|" } else { "/" };
    let gt = alleles
        .iter()
        .map(|a| allele_to_gt_token(*a))
        .collect::<Vec<_>>()
        .join(separator);

    if phased {
        if let Some(ps) = phase_set {
            let pgt = gt.clone();
            let pid = format!("{ps}_{}_{}", alleles[0], alleles[1]);
            return Ok(GenotypePhasingFields {
                gt,
                pgt: Some(pgt),
                pid: Some(pid),
                ps: Some(ps),
                phased: true,
            });
        }
    }

    Ok(GenotypePhasingFields {
        gt,
        pgt: None,
        pid: None,
        ps: None,
        phased: false,
    })
}

/// Compute HC-core site annotations from sample-level genotype/depth inputs.
/// Semantics:
/// AC: alternate allele counts across called alleles
/// AN: total number of called alleles (non-missing, >= 0)
/// AF: AC / AN for each ALT (0.0 when AN == 0)
/// NS: number of samples with at least one called allele
/// DP: sum of non-negative sample depths provided
pub fn compute_core_variant_annotations(
    alt_allele_count: usize,
    samples: &[SampleAnnotationInput],
) -> GatkResult<CoreVariantAnnotations> {
    if alt_allele_count == 0 {
        return Err(GatkError::argument(
            "core annotations require at least one ALT allele",
        ));
    }

    let mut ac = vec![0_i32; alt_allele_count];
    let mut an = 0_i32;
    let mut ns = 0_i32;
    let mut dp = 0_i32;

    for sample in samples {
        if let Some(sample_dp) = sample.dp {
            if sample_dp < 0 {
                return Err(GatkError::argument(
                    "core annotations do not allow negative sample DP",
                ));
            }
            dp += sample_dp;
        }

        let mut sample_has_called = false;
        for allele in &sample.genotype_alleles {
            if *allele < 0 {
                continue;
            }
            sample_has_called = true;
            an += 1;
            if *allele > 0 {
                let alt_idx = (*allele as usize) - 1;
                if alt_idx >= alt_allele_count {
                    return Err(GatkError::argument(format!(
                        "core annotations allele index {} exceeds ALT allele count {}",
                        allele, alt_allele_count
                    )));
                }
                ac[alt_idx] += 1;
            }
        }
        if sample_has_called {
            ns += 1;
        }
    }

    let af = if an > 0 {
        ac.iter().map(|c| *c as f64 / an as f64).collect::<Vec<_>>()
    } else {
        vec![0.0; alt_allele_count]
    };

    Ok(CoreVariantAnnotations { ac, an, af, ns, dp })
}

/// Canonicalize FORMAT key ordering for deterministic VCF output.
/// Preferred prefix order: `GT`, `GQ`, `DP`, `AD`, `PL`.
/// Remaining keys keep deterministic lexicographic order.
pub fn canonicalize_format_keys(keys: &[String]) -> Vec<String> {
    // Lifetime: `&str` entries borrow from `keys` for this function only; own Strings
    // are allocated once when building the returned Vec.
    let mut seen: std::collections::BTreeSet<&str> = std::collections::BTreeSet::new();
    for k in keys {
        if !k.is_empty() {
            seen.insert(k.as_str());
        }
    }
    let preferred = ["GT", "GQ", "DP", "AD", "PL"];
    let mut out = Vec::new();
    for k in preferred {
        if seen.remove(k) {
            out.push(k.to_string());
        }
    }
    out.extend(seen.into_iter().map(str::to_string));
    out
}

/// Sort genotyped calls deterministically by dictionary order, then position, then allele key.
pub fn sort_genotyped_calls_deterministic(
    calls: &mut [GenotypedVariantCall],
    contig_order: &[String],
) -> GatkResult<()> {
    let rank = contig_order
        .iter()
        .enumerate()
        .map(|(idx, c)| (c.as_str(), idx))
        .collect::<std::collections::BTreeMap<_, _>>();
    for c in calls.iter() {
        if !rank.contains_key(c.contig.as_str()) {
            return Err(GatkError::argument(format!(
                "deterministic sort missing contig '{}' in contig order",
                c.contig
            )));
        }
    }
    calls.sort_by(|a, b| {
        let ra = rank[a.contig.as_str()];
        let rb = rank[b.contig.as_str()];
        ra.cmp(&rb)
            .then(a.position_1based.cmp(&b.position_1based))
            .then(a.reference.cmp(&b.reference))
            .then(a.alternates.join(",").cmp(&b.alternates.join(",")))
    });
    for c in calls {
        c.format_keys = canonicalize_format_keys(&c.format_keys);
    }
    Ok(())
}

/// Combine genotype likelihoods and priors in log10 space and normalize to posterior probabilities.
pub fn genotype_posteriors_from_log10_likelihoods(
    genotype_log10_likelihoods: &[f64],
    genotype_log10_priors: &[f64],
) -> GatkResult<GenotypePosterior> {
    if genotype_log10_likelihoods.is_empty() {
        return Err(GatkError::argument(
            "genotype posterior requires at least one genotype likelihood",
        ));
    }
    if genotype_log10_likelihoods.len() != genotype_log10_priors.len() {
        return Err(GatkError::argument(
            "genotype posterior requires matching likelihood and prior vector lengths",
        ));
    }

    let mut log10_post = Vec::with_capacity(genotype_log10_likelihoods.len());
    for (idx, (ll, prior)) in genotype_log10_likelihoods
        .iter()
        .copied()
        .zip(genotype_log10_priors.iter().copied())
        .enumerate()
    {
        if !ll.is_finite() || !prior.is_finite() {
            return Err(GatkError::argument(format!(
                "genotype posterior requires finite likelihood/prior values (idx={idx})"
            )));
        }
        log10_post.push(ll + prior);
    }

    // Lifetime: keep owned `log10_post` for the return value; normalize borrows it.
    let post = normalize_from_log10_to_linear_space(&log10_post);
    let most_likely_genotype_index = post
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(i, _)| i)
        .unwrap_or(0);
    Ok(GenotypePosterior {
        genotype_log10_posteriors: log10_post,
        genotype_posteriors: post,
        most_likely_genotype_index,
    })
}

/// P7 / HTSJDK GQ: hom-ref-best uses PL gap; het/alt-best uses log10 error from max-LL genotype.
pub fn gq_phred_p7_compatible(
    genotype_log10_likelihoods: &[f64],
    pls: &[i32],
    allele_depths: &[i32],
) -> i32 {
    let raw = if genotype_log10_likelihoods.len() == 3 {
        let best = best_biallelic_diploid_genotype_index(genotype_log10_likelihoods, allele_depths);
        if best == 1 {
            // HTSJDK/GATK FORMAT GQ is always capped at 99.
            if pls.len() >= 3 && pls[1] == 0 && pls[0] >= 39 && pls[2] >= 39 {
                pls[0].min(pls[2])
            } else if pls.len() >= 3 && pls[0] == pls[2] && pls[0] >= 39 {
                gq_phred_from_pl(pls)
            } else {
                gq_phred_from_biallelic_log10(genotype_log10_likelihoods, best)
            }
        } else if best == 0 || best == 2 {
            gq_phred_from_pl(pls)
        } else {
            gq_phred_from_biallelic_log10(genotype_log10_likelihoods, best)
        }
    } else {
        gq_phred_from_pl(pls)
    };
    raw.clamp(0, 99)
}

/// FORMAT GQ from normalized PLs: gap between best and second-best genotype (HTSJDK / P7 contract).
pub fn gq_phred_from_pl(pl: &[i32]) -> i32 {
    if pl.is_empty() {
        return 0;
    }
    let min_pl = pl.iter().copied().min().unwrap_or(0);
    if pl.iter().filter(|p| **p == min_pl).count() > 1 {
        return 0;
    }
    let second = pl
        .iter()
        .copied()
        .filter(|p| *p > min_pl)
        .min()
        .unwrap_or(min_pl);
    (second - min_pl).min(99)
}

/// GATK `GenotypeLikelihoods.getGQLog10FromLikelihoods` → phred GQ for biallelic diploid sites.
pub fn gq_phred_from_biallelic_log10(genotype_log10_likelihoods: &[f64], best_idx: usize) -> i32 {
    if genotype_log10_likelihoods.len() != 3 {
        return 99;
    }
    let log10_p_error = match best_idx {
        0 => crate::activity_scoring::log10_sum_log10(&[
            genotype_log10_likelihoods[1],
            genotype_log10_likelihoods[2],
        ]),
        1 => crate::activity_scoring::log10_sum_log10(&[
            genotype_log10_likelihoods[0],
            genotype_log10_likelihoods[2],
        ]),
        _ => crate::activity_scoring::log10_sum_log10(&[
            genotype_log10_likelihoods[0],
            genotype_log10_likelihoods[1],
        ]),
    }
    .min(0.0);
    (-10.0 * log10_p_error).round().clamp(0.0, 99.0) as i32
}

/// GATK `GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN`: genotype with minimum PL.
pub fn biallelic_genotype_index_from_pl(
    pl: &[crate::bio_ids::PhredLikelihood],
) -> crate::bio_ids::DiploidGenotypeIndex {
    let idx = pl
        .iter()
        .enumerate()
        .min_by_key(|(_, p)| p.get())
        .map(|(i, _)| i)
        .unwrap_or(0);
    crate::bio_ids::DiploidGenotypeIndex::try_new(idx as u8)
        .unwrap_or(crate::bio_ids::DiploidGenotypeIndex::HOM_REF)
}

/// Minimum-PL genotype index for any allele count (not capped at biallelic `{0,1,2}`).
///
/// [`biallelic_genotype_index_from_pl`] uses [`crate::bio_ids::DiploidGenotypeIndex`], which
/// rejects indices `> 2` and falls back to hom-ref. Merged SNP+indel sites have 6 PLs; the
/// best state can be `1/2` (index 4).
pub fn best_pl_index(pl: &[crate::bio_ids::PhredLikelihood]) -> usize {
    pl.iter()
        .enumerate()
        .min_by_key(|(_, p)| p.get())
        .map(|(i, _)| i)
        .unwrap_or(0)
}

/// Diploid GT allele indices for PL index `best` with `n_alleles` (VCF PL ordering).
pub fn diploid_genotype_alleles_from_pl_index(n_alleles: usize, best: usize) -> Vec<i32> {
    let mut k = 0usize;
    for j in 0..n_alleles {
        for i in 0..=j {
            if k == best {
                return vec![i as i32, j as i32];
            }
            k += 1;
        }
    }
    vec![0, 0]
}

/// Best diploid genotype index; near-tie het/hom-alt resolves toward hom-alt when AD supports alt.
pub fn best_biallelic_diploid_genotype_index(
    genotype_log10_likelihoods: &[f64],
    allele_depths: &[i32],
) -> usize {
    let mut best = 0usize;
    let mut best_ll = f64::NEG_INFINITY;
    for (i, &gl) in genotype_log10_likelihoods.iter().enumerate() {
        if gl > best_ll {
            best_ll = gl;
            best = i;
        }
    }
    if genotype_log10_likelihoods.len() >= 3 && allele_depths.len() >= 2 {
        let ref_d = allele_depths[0].max(0);
        let alt_d = allele_depths[1].max(0);
        let het_gl = genotype_log10_likelihoods[1];
        let hom_alt_gl = genotype_log10_likelihoods[2];
        if alt_d > ref_d + 1 && (het_gl - hom_alt_gl).abs() < 1e-3 {
            return 2;
        }
    }
    best
}

/// Emit PL/GQ/AD/DP semantics from diploid genotype likelihoods and allele depths.
/// `genotype_log10_likelihoods`: log10 likelihoods in GT ordering (e.g. [0/0,0/1,1/1])
/// `allele_depths`: per-allele depths in VCF allele order ([REF, ALT1,...])
pub fn emit_genotype_format_fields(
    genotype_log10_likelihoods: &[f64],
    allele_depths: &[i32],
) -> GatkResult<GenotypeFormatFields> {
    if genotype_log10_likelihoods.is_empty() {
        return Err(GatkError::argument(
            "PL/GQ emission requires at least one genotype likelihood",
        ));
    }
    if allele_depths.is_empty() {
        return Err(GatkError::argument(
            "AD/DP emission requires at least one allele depth",
        ));
    }
    if genotype_log10_likelihoods.iter().any(|v| !v.is_finite()) {
        return Err(GatkError::argument(
            "PL/GQ emission requires finite genotype likelihoods",
        ));
    }
    if allele_depths.iter().any(|d| *d < 0) {
        return Err(GatkError::argument(
            "AD/DP emission does not allow negative allele depths",
        ));
    }
    let expected_gl_count = expected_diploid_genotype_count(allele_depths.len());
    if genotype_log10_likelihoods.len() != expected_gl_count {
        return Err(GatkError::argument(format!(
            "PL/GQ emission genotype likelihood count mismatch: got {} expected {} for {} alleles",
            genotype_log10_likelihoods.len(),
            expected_gl_count,
            allele_depths.len()
        )));
    }

    // PL: phred-scaled normalized likelihoods, min value anchored to 0.
    let max_ll = genotype_log10_likelihoods
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let mut pls = genotype_log10_likelihoods
        .iter()
        .map(|ll| ((-10.0 * (ll - max_ll)).round() as i32).max(0))
        .collect::<Vec<_>>();
    let min_pl = pls.iter().copied().min().unwrap_or(0);
    for pl in &mut pls {
        *pl -= min_pl;
    }

    let gq = gq_phred_p7_compatible(genotype_log10_likelihoods, &pls, allele_depths);

    let dp = allele_depths.iter().sum::<i32>();
    Ok(GenotypeFormatFields::from_wire(
        pls,
        gq,
        allele_depths.to_vec(),
        dp,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aggregation_sums_log10_likelihoods_per_haplotype() {
        let rows = vec![
            ReadLikelihoodRow {
                read_index: 0,
                read_id: "r1".to_string(),
                haplotype_log10_likelihoods: vec![-0.1, -1.2, -2.3],
            },
            ReadLikelihoodRow {
                read_index: 0,
                read_id: "r2".to_string(),
                haplotype_log10_likelihoods: vec![-0.3, -0.8, -2.6],
            },
            ReadLikelihoodRow {
                read_index: 0,
                read_id: "r3".to_string(),
                haplotype_log10_likelihoods: vec![-0.2, -1.1, -2.0],
            },
        ];
        let agg = aggregate_haplotype_log10_likelihoods(&rows).expect("aggregation");
        assert_eq!(agg.read_count, 3);
        let expected = [-0.6_f64, -3.1_f64, -6.9_f64];
        for (got, exp) in agg.haplotype_log10_sums.iter().zip(expected.iter()) {
            assert!((got - exp).abs() <= 1e-12, "got={got} expected={exp}");
        }
        assert_eq!(
            best_haplotype_index(&agg),
            Some(crate::bio_ids::HaplotypeIndex::new(0))
        );
    }

    #[test]
    fn aggregation_rejects_haplotype_width_mismatch() {
        let rows = vec![
            ReadLikelihoodRow {
                read_index: 0,
                read_id: "r1".to_string(),
                haplotype_log10_likelihoods: vec![-0.1, -1.2],
            },
            ReadLikelihoodRow {
                read_index: 0,
                read_id: "r2".to_string(),
                haplotype_log10_likelihoods: vec![-0.2],
            },
        ];
        let err = aggregate_haplotype_log10_likelihoods(&rows).expect_err("width mismatch");
        assert!(err.to_string().contains("haplotype width mismatch"));
    }

    #[test]
    fn aggregation_skips_non_finite_likelihoods() {
        let rows = vec![ReadLikelihoodRow {
            read_index: 0,
            read_id: "r1".to_string(),
            haplotype_log10_likelihoods: vec![f64::NEG_INFINITY],
        }];
        let agg = aggregate_haplotype_log10_likelihoods(&rows).expect("skip -inf");
        assert_eq!(agg.haplotype_log10_sums, vec![0.0]);
        assert_eq!(agg.read_count, 1);
    }

    #[test]
    fn biallelic_priors_are_valid_and_finite() {
        let priors = biallelic_diploid_log10_priors(BiallelicDiploidPriorModel::default())
            .expect("default priors");
        assert_eq!(priors.len(), 3);
        assert!(priors.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn genotype_posteriors_combine_likelihoods_and_priors() {
        let priors = biallelic_diploid_log10_priors(BiallelicDiploidPriorModel {
            het_prior: 1e-2,
            hom_var_prior: 1e-3,
        })
        .expect("priors");
        let likelihoods = vec![-0.2, -1.5, -2.2];
        let post =
            genotype_posteriors_from_log10_likelihoods(&likelihoods, &priors).expect("posterior");
        let sum: f64 = post.genotype_posteriors.iter().sum();
        assert!((sum - 1.0).abs() <= 1e-12, "sum={sum}");
        assert_eq!(post.most_likely_genotype_index, 0);
    }

    #[test]
    fn format_field_emission_pl_gq_ad_dp_basic_semantics() {
        let fields = emit_genotype_format_fields(&[-0.2, -1.5, -2.2], &[12, 5]).expect("fields");
        assert_eq!(fields.ad_as_i32(), vec![12, 5]);
        assert_eq!(fields.dp.get(), 17);
        assert_eq!(fields.pl_as_i32(), vec![0, 13, 20]);
        assert_eq!(fields.gq.get(), 13, "gq={}", fields.gq.as_i32());
    }

    #[test]
    fn format_field_emission_synthetic_het_gq_matches_p7() {
        let fields =
            emit_genotype_format_fields(&[-2.0, -0.1, -2.0], &[5, 12]).expect("synthetic het");
        assert_eq!(fields.pl_as_i32(), vec![19, 0, 19]);
        assert_eq!(fields.gq.get(), 17, "gq={}", fields.gq.as_i32());
    }

    #[test]
    fn het_strong_pl_gap_gq_is_capped_at_99() {
        // PLS gap path previously returned uncapped min(PL0,PL2); HTSJDK caps at 99.
        let gq = gq_phred_p7_compatible(&[-5.0, 0.0, -5.0], &[500, 0, 480], &[20, 25]);
        assert_eq!(gq, 99, "gq={gq}");
    }

    #[test]
    fn format_field_emission_rejects_negative_depths() {
        let err = emit_genotype_format_fields(&[-0.2, -1.5, -2.2], &[12, -1]).expect_err("depth");
        assert!(err.to_string().contains("negative allele depths"));
    }

    #[test]
    fn biallelic_genotype_fields_cardinality_and_shape() {
        let fields = emit_genotype_format_fields(&[-0.2, -1.5, -2.2], &[10, 4]).expect("biallelic");
        assert_eq!(fields.pl.len(), 3);
        assert_eq!(fields.ad.len(), 2);
        assert_eq!(fields.dp.get(), 14);
    }

    #[test]
    fn multiallelic_genotype_fields_cardinality_and_shape() {
        // Diploid tri-allelic site has 6 genotype likelihood entries.
        let gl = [-0.3, -1.1, -2.0, -1.6, -2.4, -3.2];
        let fields = emit_genotype_format_fields(&gl, &[18, 6, 3]).expect("multiallelic");
        assert_eq!(fields.pl.len(), 6);
        assert_eq!(fields.ad.len(), 3);
        assert_eq!(fields.dp.get(), 27);
        assert_eq!(fields.pl.get(0).map(|p| p.as_i32()).unwrap_or(0), 0);
        assert!(fields.gq.as_i32() >= 0 && fields.gq.get() <= 99);
    }

    #[test]
    fn multiallelic_rejects_gl_cardinality_mismatch() {
        let err =
            emit_genotype_format_fields(&[-0.3, -1.1, -2.0], &[18, 6, 3]).expect_err("mismatch");
        assert!(err
            .to_string()
            .contains("genotype likelihood count mismatch"));
    }

    #[test]
    fn normalize_variant_trims_shared_prefix_suffix() {
        let out = normalize_variant_alleles_left_aligned(
            100,
            "AAT",
            &[String::from("AGT")],
            &"N".repeat(500),
        )
        .expect("normalize");
        assert_eq!(out.position_1based, 101);
        assert_eq!(out.reference, "A");
        assert_eq!(out.alternates, vec![String::from("G")]);
    }

    #[test]
    fn normalize_variant_left_aligns_deletion_in_homopolymer() {
        // Deleting one A in AAAAAA should left-align to the earliest position.
        let out = normalize_variant_alleles_left_aligned(4, "AA", &[String::from("A")], "AAAAAA")
            .expect("normalize");
        assert_eq!(out.position_1based, 1);
        assert_eq!(out.reference, "AA");
        assert_eq!(out.alternates, vec![String::from("A")]);
    }

    #[test]
    fn phasing_fields_emit_for_diploid_het_with_phase_set() {
        let fields = emit_genotype_phasing_fields(&[0, 1], true, Some(1234)).expect("phasing");
        assert_eq!(fields.gt, "0|1");
        assert_eq!(fields.pgt, Some("0|1".to_string()));
        assert_eq!(fields.ps, Some(1234));
        assert!(fields.pid.is_some());
        assert!(fields.phased);
    }

    #[test]
    fn phasing_fields_remain_unphased_without_phase_set_or_for_hom() {
        let no_ps = emit_genotype_phasing_fields(&[0, 1], true, None).expect("no ps");
        assert_eq!(no_ps.gt, "0/1");
        assert!(!no_ps.phased);
        assert!(no_ps.pgt.is_none());

        let hom = emit_genotype_phasing_fields(&[1, 1], true, Some(1234)).expect("hom");
        assert_eq!(hom.gt, "1/1");
        assert!(!hom.phased);
        assert!(hom.pid.is_none());
    }

    #[test]
    fn core_annotations_biallelic_ac_an_af_ns_dp() {
        let ann = compute_core_variant_annotations(
            1,
            &[
                SampleAnnotationInput {
                    genotype_alleles: vec![0, 1],
                    dp: Some(12),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![1, 1],
                    dp: Some(20),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![-1, -1],
                    dp: Some(0),
                },
            ],
        )
        .expect("annotations");
        assert_eq!(ann.ac, vec![3]);
        assert_eq!(ann.an, 4);
        assert_eq!(ann.ns, 2);
        assert_eq!(ann.dp, 32);
        assert!((ann.af[0] - 0.75).abs() <= 1e-12);
    }

    #[test]
    fn core_annotations_multiallelic_counts_match_indices() {
        let ann = compute_core_variant_annotations(
            2,
            &[
                SampleAnnotationInput {
                    genotype_alleles: vec![1, 2],
                    dp: Some(18),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![0, 2],
                    dp: Some(10),
                },
            ],
        )
        .expect("annotations");
        assert_eq!(ann.ac, vec![1, 2]);
        assert_eq!(ann.an, 4);
        assert_eq!(ann.ns, 2);
        assert_eq!(ann.dp, 28);
        assert!((ann.af[0] - 0.25).abs() <= 1e-12);
        assert!((ann.af[1] - 0.5).abs() <= 1e-12);
    }

    #[test]
    fn core_annotations_reject_invalid_alt_index() {
        let err = compute_core_variant_annotations(
            1,
            &[SampleAnnotationInput {
                genotype_alleles: vec![0, 2],
                dp: Some(8),
            }],
        )
        .expect_err("invalid alt index");
        assert!(err.to_string().contains("exceeds ALT allele count"));
    }

    #[test]
    fn no_call_phasing_fields_emit_dot_gt_without_phase_tags() {
        let fields = emit_genotype_phasing_fields(&[-1, -1], true, Some(4321)).expect("no-call");
        assert_eq!(fields.gt, "./.");
        assert!(!fields.phased);
        assert!(fields.pgt.is_none());
        assert!(fields.pid.is_none());
        assert!(fields.ps.is_none());
    }

    #[test]
    fn no_call_annotations_have_zero_an_af_and_ns() {
        let ann = compute_core_variant_annotations(
            1,
            &[
                SampleAnnotationInput {
                    genotype_alleles: vec![-1, -1],
                    dp: Some(0),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![-1, -1],
                    dp: None,
                },
            ],
        )
        .expect("no-call annotations");
        assert_eq!(ann.ac, vec![0]);
        assert_eq!(ann.an, 0);
        assert_eq!(ann.ns, 0);
        assert_eq!(ann.dp, 0);
        assert_eq!(ann.af, vec![0.0]);
    }

    #[test]
    fn low_confidence_locus_has_low_gq_when_likelihoods_nearly_equal() {
        let fields =
            emit_genotype_format_fields(&[-1.000, -1.001, -1.002], &[9, 9]).expect("low-conf");
        assert_eq!(fields.pl_as_i32(), vec![0, 0, 0]);
        assert!(
            fields.gq.as_i32() < 10,
            "near-tie GLs should yield low GQ, got {}",
            fields.gq.as_i32()
        );
        assert_eq!(fields.dp.get(), 18);
    }

    #[test]
    fn posterior_selects_expected_genotype_for_low_confidence_case() {
        let priors = biallelic_diploid_log10_priors(BiallelicDiploidPriorModel {
            het_prior: 0.2,
            hom_var_prior: 0.1,
        })
        .expect("priors");
        let post = genotype_posteriors_from_log10_likelihoods(&[-1.000, -1.001, -1.002], &priors)
            .expect("posterior");
        let sum: f64 = post.genotype_posteriors.iter().sum();
        assert!((sum - 1.0).abs() <= 1e-12, "sum={sum}");
        // Priors slightly favor hom-ref in this setup.
        assert_eq!(post.most_likely_genotype_index, 0);
    }

    #[test]
    fn multi_sample_annotation_is_invariant_to_sample_order() {
        let samples_a = vec![
            SampleAnnotationInput {
                genotype_alleles: vec![0, 1],
                dp: Some(11),
            },
            SampleAnnotationInput {
                genotype_alleles: vec![1, 2],
                dp: Some(17),
            },
            SampleAnnotationInput {
                genotype_alleles: vec![0, 2],
                dp: Some(9),
            },
            SampleAnnotationInput {
                genotype_alleles: vec![-1, -1],
                dp: Some(0),
            },
        ];
        let mut samples_b = samples_a.clone();
        samples_b.reverse();

        let a = compute_core_variant_annotations(2, &samples_a).expect("annotations A");
        let b = compute_core_variant_annotations(2, &samples_b).expect("annotations B");
        assert_eq!(a, b);
    }

    #[test]
    fn multi_sample_regression_mixed_called_and_nocall_counts_stable() {
        let ann = compute_core_variant_annotations(
            2,
            &[
                SampleAnnotationInput {
                    genotype_alleles: vec![0, 0],
                    dp: Some(14),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![0, 1],
                    dp: Some(12),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![1, 2],
                    dp: Some(19),
                },
                SampleAnnotationInput {
                    genotype_alleles: vec![-1, -1],
                    dp: None,
                },
            ],
        )
        .expect("mixed multi-sample");
        // Called alleles: (0,0),(0,1),(1,2) => AN=6, AC=[2,1]
        assert_eq!(ann.an, 6);
        assert_eq!(ann.ac, vec![2, 1]);
        assert_eq!(ann.ns, 3);
        assert_eq!(ann.dp, 45);
        assert!((ann.af[0] - (2.0 / 6.0)).abs() <= 1e-12);
        assert!((ann.af[1] - (1.0 / 6.0)).abs() <= 1e-12);
    }

    #[test]
    fn deterministic_call_sort_orders_by_contig_then_pos_then_alleles() {
        let mut calls = vec![
            GenotypedVariantCall {
                contig: "chr2".to_string(),
                position_1based: 10,
                reference: "A".to_string(),
                alternates: vec!["G".to_string()],
                format_keys: vec!["AD".to_string(), "GT".to_string(), "PL".to_string()],
            },
            GenotypedVariantCall {
                contig: "chr1".to_string(),
                position_1based: 20,
                reference: "C".to_string(),
                alternates: vec!["T".to_string()],
                format_keys: vec!["PL".to_string(), "GT".to_string(), "DP".to_string()],
            },
            GenotypedVariantCall {
                contig: "chr1".to_string(),
                position_1based: 10,
                reference: "A".to_string(),
                alternates: vec!["C".to_string()],
                format_keys: vec!["GQ".to_string(), "GT".to_string(), "AD".to_string()],
            },
        ];
        sort_genotyped_calls_deterministic(&mut calls, &["chr1".to_string(), "chr2".to_string()])
            .expect("sort");
        assert_eq!(calls[0].contig, "chr1");
        assert_eq!(calls[0].position_1based, 10);
        assert_eq!(calls[1].contig, "chr1");
        assert_eq!(calls[1].position_1based, 20);
        assert_eq!(calls[2].contig, "chr2");
        assert_eq!(
            calls[2].format_keys,
            vec!["GT".to_string(), "AD".to_string(), "PL".to_string()]
        );
    }

    #[test]
    fn deterministic_sort_rejects_unknown_contig() {
        let mut calls = vec![GenotypedVariantCall {
            contig: "chrX".to_string(),
            position_1based: 1,
            reference: "A".to_string(),
            alternates: vec!["G".to_string()],
            format_keys: vec!["GT".to_string()],
        }];
        let err = sort_genotyped_calls_deterministic(&mut calls, &["chr1".to_string()])
            .expect_err("contig");
        assert!(err.to_string().contains("missing contig"));
    }
}
