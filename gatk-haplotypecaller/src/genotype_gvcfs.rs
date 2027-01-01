//! GenotypeGVCFs: joint genotyping of a multi-sample gVCF (from CombineGVCFs).
//!
//! A port of GATK 4.4 `GenotypeGVCFs` in its default by-variant traversal, streaming one record
//! at a time:
//! - `ReferenceConfidenceVariantContextMerger.merge([vc], loc, refBase, removeNonRef=true)` with
//!   `callGTAlleles` ([`crate::ref_confidence_merger`], INFO via
//!   [`crate::combine_gvcfs::merge_attributes`]);
//! - `GenotypingEngine.calculateGenotypes` (MinimalGenotypingEngine, EMIT_VARIANTS_ONLY,
//!   PREFER_PLS): `AlleleFrequencyCalculator` over all samples, output allele subset with the
//!   upstream-deletion bookkeeping, `AlleleSubsettingUtils.subsetAlleles`, MLEAC/MLEAF;
//! - `GenotypeGVCFsEngine.regenotypeVC`: finalize annotations (MQ from `RAW_MQandDP`), reverse
//!   trim, then the standard annotations that need no reads (ChromosomeCounts, QualByDepth with
//!   the seeded `java.util.Random`, FisherStrand / StrandOddsRatio from `SB`, ExcessHet) and
//!   `cleanupGenotypeAnnotations`.
//!
//! Reference blocks (no ALT allele once `<NON_REF>` is dropped) produce nothing, as in Java.

use crate::annotator::plugins::excess_het::exact_test;
use crate::annotator::plugins::fisher_strand::fisher_strand_statistic;
use crate::annotator::plugins::qual_by_depth::qual_by_depth_with_rng;
use crate::annotator::plugins::strand_odds_ratio::strand_odds_ratio;
use crate::combine_gvcfs::{
    merge_attributes, next_in_intervals, resolve_intervals, Attr, ContigNames, Gt, Input,
    Reference, Vc,
};
use crate::hc_genotyping_engine::gatk_genotyping::{
    gls_to_pls, gq_log10_from_likelihoods, log10_one_minus_pow10, log10_sum_log10,
    log10_sum_log10_2, max_element_index, reverse_trim_alleles,
};
use crate::java_math::JavaLog10 as _;
use crate::read_downsample::GatkJavaRng;
use crate::ref_confidence_merger::{
    merge_reference_confidence, MergeAllele, MergeGenotype, MergeVcInput, NON_REF_ALLELE,
    SPAN_DEL_ALLELE,
};
use gatk_common::java_number_format::{format_vcf_double, java_fixed};
use gatk_common::{GatkError, GatkResult};
use gatk_core::io::vcf::{htsjdk_format_qual, htsjdk_genotype_key_order};
use gatk_core::reference::{ReferenceWindowCache, SequenceDictionary};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::rc::Rc;

/// GATK `-stand-call-conf` default.
pub const DEFAULT_STAND_CALL_CONF: f64 = 30.0;

const SNP_HETEROZYGOSITY: f64 = 1e-3;
const INDEL_HETEROZYGOSITY: f64 = 1.0 / 8000.0;
const HETEROZYGOSITY_STANDARD_DEVIATION: f64 = 0.01;
const AF_CONVERGENCE: f64 = 0.1;
const AF_EPSILON: f64 = 1.0e-10;
const MAX_ALTERNATE_ALLELES: usize = 6;
/// `GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED` (as compared with nAlleles).
const MAX_ALLELES_THAT_CAN_BE_GENOTYPED: usize = 50;
/// `GATKVariantContextUtils.SUM_GL_THRESH_NOCALL`.
const SUM_GL_THRESH_NOCALL: f64 = -0.1;

/// CLI / library options for GenotypeGVCFs.
#[derive(Debug, Clone)]
pub struct GenotypeGvcfsArgs {
    pub reference: PathBuf,
    pub variant: PathBuf,
    pub output: PathBuf,
    pub intervals: Option<String>,
    /// Minimum QUAL to call a site (GATK `-stand-call-conf`).
    pub stand_call_conf: f64,
    /// Not supported yet (GATK `--include-non-variant-sites`).
    pub include_non_variant_sites: bool,
}

impl Default for GenotypeGvcfsArgs {
    fn default() -> Self {
        Self {
            reference: PathBuf::new(),
            variant: PathBuf::new(),
            output: PathBuf::new(),
            intervals: None,
            stand_call_conf: DEFAULT_STAND_CALL_CONF,
            include_non_variant_sites: false,
        }
    }
}

// ---------------------------------------------------------------------------------------
// Genotypes while genotyping
// ---------------------------------------------------------------------------------------

/// One sample during genotyping: GT over the current allele list, likelihoods, other fields.
#[derive(Debug, Clone)]
struct JGt {
    name: Rc<str>,
    /// Allele indices; `None` for a no-call.
    gt: Vec<Option<usize>>,
    phased: bool,
    /// Log10 likelihoods (`PL / -10`), diploid order.
    gls: Option<Vec<f64>>,
    gq: Option<i32>,
    dp: Option<i32>,
    ad: Option<Vec<i32>>,
    /// Other FORMAT fields, as read.
    extra: Vec<(Rc<str>, String)>,
}

impl JGt {
    fn ploidy(&self) -> usize {
        self.gt.len()
    }
    fn is_called(&self) -> bool {
        self.gt.iter().all(Option::is_some) && !self.gt.is_empty()
    }
    fn is_hom_ref(&self) -> bool {
        self.is_called() && self.gt.iter().all(|a| *a == Some(0))
    }
    fn is_het(&self) -> bool {
        self.is_called() && self.gt.iter().any(|a| *a != self.gt[0])
    }
    fn is_hom_var(&self) -> bool {
        self.is_called() && !self.is_het() && self.gt[0] != Some(0)
    }
    fn extra(&self, key: &str) -> Option<&str> {
        self.extra
            .iter()
            .find(|(k, _)| &**k == key)
            .map(|(_, v)| v.as_str())
            .filter(|v| *v != ".")
    }
}

/// htsjdk `GenotypeBuilder.log10PError`: GQ = round(min(-10 * log10PError, 99)).
fn gq_from_log10(log10_p_error: f64) -> i32 {
    crate::java_math::round((log10_p_error * -10.0).min(99.0)) as i32
}

fn parse_int(s: Option<&str>) -> Option<i32> {
    s.filter(|v| *v != ".").and_then(|v| v.parse().ok())
}

// ---------------------------------------------------------------------------------------
// Diploid genotype indexing and MathUtils
// ---------------------------------------------------------------------------------------

/// Diploid genotypes in `GenotypeLikelihoodCalculator` order: index of (a ≤ b) = b(b+1)/2 + a.
fn diploid_genotypes(n_alleles: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::with_capacity(n_alleles * (n_alleles + 1) / 2);
    for b in 0..n_alleles {
        for a in 0..=b {
            out.push((a, b));
        }
    }
    out
}

fn diploid_index(a: usize, b: usize) -> usize {
    let (i, j) = if a <= b { (a, b) } else { (b, a) };
    j * (j + 1) / 2 + i
}

/// `MathUtils.scaleLogSpaceArrayForNumericalStability`: subtract the maximum.
fn scale_log_space(v: &[f64]) -> Vec<f64> {
    let max = v[max_element_index(v)];
    v.iter().map(|x| x - max).collect()
}

/// `MathUtils.normalizeFromLog10ToLinearSpace`.
fn normalize_from_log10_to_linear(v: &[f64]) -> Vec<f64> {
    let max = v[max_element_index(v)];
    let lin: Vec<f64> = v.iter().map(|x| 10f64.powf(x - max)).collect();
    let sum: f64 = lin.iter().sum();
    lin.iter().map(|x| x / sum).collect()
}

/// `MathUtils.fastRound`.
fn fast_round(d: f64) -> i64 {
    if d > 0.0 {
        (d + 0.5) as i64
    } else {
        (d - 0.5) as i64
    }
}

// ---------------------------------------------------------------------------------------
// AlleleFrequencyCalculator
// ---------------------------------------------------------------------------------------

struct AfResult {
    log10_p_no_variant: f64,
    /// MLE allele counts for every allele (REF first).
    mle_counts: Vec<i32>,
    /// `log10pRefByAllele`: log10 P(allele absent) for every allele (REF slot unused).
    log10_p_absent: Vec<f64>,
}

fn log10_normalized_posteriors(gls: &[f64], log10_af: &[f64], gts: &[(usize, usize)]) -> Vec<f64> {
    let mut post: Vec<f64> = gts
        .iter()
        .enumerate()
        .map(|(gi, &(a, b))| {
            let comb = if a == b { 0.0 } else { 2f64.java_log10() };
            let prior = if a == b {
                2.0 * log10_af[a]
            } else {
                log10_af[a] + log10_af[b]
            };
            comb + gls[gi] + prior
        })
        .collect();
    let s = log10_sum_log10(&post);
    for p in &mut post {
        *p -= s;
    }
    post
}

/// `AlleleFrequencyCalculator.calculate` over the usable (diploid, with likelihoods) genotypes.
fn af_calculate(genotypes: &[JGt], alleles: &[String]) -> AfResult {
    let n = alleles.len();
    let gts = diploid_genotypes(n);
    let ref_pseudo = SNP_HETEROZYGOSITY / HETEROZYGOSITY_STANDARD_DEVIATION.powi(2);
    let snp_pseudo = SNP_HETEROZYGOSITY * ref_pseudo;
    let indel_pseudo = INDEL_HETEROZYGOSITY * ref_pseudo;
    let ref_len = allele_length(&alleles[0]);
    let prior: Vec<f64> = alleles
        .iter()
        .enumerate()
        .map(|(i, a)| {
            if i == 0 {
                ref_pseudo
            } else if allele_length(a) == ref_len {
                snp_pseudo
            } else {
                indel_pseudo
            }
        })
        .collect();
    let usable: Vec<&Vec<f64>> = genotypes
        .iter()
        .filter_map(|g| g.gls.as_ref().filter(|v| v.len() == gts.len()))
        .collect();
    let mut counts = vec![0.0f64; n];
    let mut log10_af = vec![-(n as f64).java_log10(); n];
    loop {
        let mut log10_res = vec![f64::NEG_INFINITY; n];
        for gls in &usable {
            let post = log10_normalized_posteriors(gls, &log10_af, &gts);
            for (gi, &(a, b)) in gts.iter().enumerate() {
                if a == b {
                    log10_res[a] = log10_sum_log10_2(log10_res[a], post[gi] + 2f64.java_log10());
                } else {
                    log10_res[a] = log10_sum_log10_2(log10_res[a], post[gi]);
                    log10_res[b] = log10_sum_log10_2(log10_res[b], post[gi]);
                }
            }
        }
        let new_counts: Vec<f64> = log10_res.iter().map(|&x| 10f64.powf(x)).collect();
        let diff = counts
            .iter()
            .zip(&new_counts)
            .map(|(a, b)| (a - b).abs())
            .fold(f64::NEG_INFINITY, f64::max);
        counts = new_counts;
        let pseudo: Vec<f64> = prior.iter().zip(&counts).map(|(p, c)| p + c).collect();
        let sum: f64 = pseudo.iter().sum();
        log10_af = pseudo.iter().map(|x| (x / sum).java_log10()).collect();
        if diff <= AF_CONVERGENCE {
            break;
        }
    }
    let span_del = alleles.iter().position(|a| a == SPAN_DEL_ALLELE);
    let mut log10_p_no_variant = 0.0;
    let mut log10_p_absent = vec![0.0f64; n];
    for gls in &usable {
        let post = log10_normalized_posteriors(gls, &log10_af, &gts);
        match span_del {
            None => log10_p_no_variant += post[0],
            Some(s) => {
                let v = [
                    post[diploid_index(0, 0)],
                    post[diploid_index(0, s)],
                    post[diploid_index(s, s)],
                ];
                log10_p_no_variant += log10_sum_log10(&v).min(0.0);
            }
        }
        if n == 2 && span_del.is_none() {
            continue;
        }
        for (a, slot) in log10_p_absent.iter_mut().enumerate() {
            let v: Vec<f64> = gts
                .iter()
                .enumerate()
                .filter(|(_, &(x, y))| x != a && y != a)
                .map(|(gi, _)| post[gi])
                .collect();
            *slot += log10_sum_log10(&v).min(0.0);
        }
    }
    if n == 2 && span_del.is_none() {
        log10_p_absent[1] = log10_p_no_variant;
    }
    let mle_counts = counts
        .iter()
        .map(|&c| crate::java_math::round(c) as i32)
        .collect();
    AfResult {
        log10_p_no_variant,
        mle_counts,
        log10_p_absent,
    }
}

fn allele_length(a: &str) -> usize {
    a.len()
}

// ---------------------------------------------------------------------------------------
// AlleleSubsettingUtils
// ---------------------------------------------------------------------------------------

#[derive(Clone, Copy, PartialEq, Eq)]
enum Assignment {
    PreferPls,
    BestMatchToOriginal,
}

/// `AlleleSubsettingUtils.subsetAlleles` (diploid): likelihoods subset and rescaled, GQ from
/// them, GT by `makeGenotypeCall`, AD by the allele permutation.
fn subset_alleles(
    genotypes: &[JGt],
    original: &[String],
    keep: &[String],
    method: Assignment,
) -> Vec<JGt> {
    let perm: Vec<usize> = keep
        .iter()
        .map(|a| {
            original
                .iter()
                .position(|o| o == a)
                .expect("kept allele is original")
        })
        .collect();
    let new_gts = diploid_genotypes(keep.len());
    let idx: Vec<usize> = new_gts
        .iter()
        .map(|&(a, b)| diploid_index(perm[a], perm[b]))
        .collect();
    let expected = original.len() * (original.len() + 1) / 2;
    genotypes
        .iter()
        .map(|g| {
            let mut new_gls: Option<Vec<f64>> = None;
            let mut new_log10_gq = f64::NEG_INFINITY;
            if let Some(gls) = &g.gls {
                if gls.len() == expected {
                    let v = scale_log_space(&idx.iter().map(|&i| gls[i]).collect::<Vec<_>>());
                    if v.len() > 1 {
                        let best = max_element_index(&v);
                        new_log10_gq = gq_log10_from_likelihoods(best, &v);
                    } else {
                        new_log10_gq = g.gq.map(|q| q as f64 / -10.0).unwrap_or(f64::NEG_INFINITY);
                    }
                    new_gls = Some(v);
                }
            } else if let Some(q) = g.gq {
                new_log10_gq = -0.1 * q as f64;
            }
            let mut out = g.clone();
            out.gq = None;
            if new_log10_gq != f64::NEG_INFINITY && g.gq.is_some() {
                out.gq = Some(gq_from_log10(new_log10_gq));
            }
            out.gls = new_gls.clone();
            // makeGenotypeCall
            out.gt = make_genotype_call(g, new_gls.as_deref(), keep, original, method, &mut out.gq);
            if let Some(ad) = &g.ad {
                out.ad = Some(
                    perm.iter()
                        .map(|&p| ad.get(p).copied().unwrap_or(0))
                        .collect(),
                );
            }
            out
        })
        .collect()
}

/// `GATKVariantContextUtils.makeGenotypeCall` for PREFER_PLS and BEST_MATCH_TO_ORIGINAL.
fn make_genotype_call(
    g: &JGt,
    gls: Option<&[f64]>,
    keep: &[String],
    original: &[String],
    method: Assignment,
    gq: &mut Option<i32>,
) -> Vec<Option<usize>> {
    let best_match = || -> Vec<Option<usize>> {
        g.gt.iter()
            .map(|a| match a {
                None => None,
                Some(i) => {
                    let allele = &original[*i];
                    Some(keep.iter().position(|k| k == allele).unwrap_or(0))
                }
            })
            .collect()
    };
    match method {
        Assignment::BestMatchToOriginal => best_match(),
        Assignment::PreferPls => match gls {
            Some(gls) if gls.iter().sum::<f64>() < SUM_GL_THRESH_NOCALL => {
                let best = max_element_index(gls);
                let (a, b) = diploid_genotypes(keep.len())[best];
                if keep.len() > 1 {
                    *gq = Some(gq_from_log10(gq_log10_from_likelihoods(best, gls)));
                }
                vec![Some(a), Some(b)]
            }
            _ => best_match(),
        },
    }
}

/// `AlleleSubsettingUtils.calculateMostLikelyAlleles(vc, 2, keep, false)`.
fn calculate_most_likely_alleles(
    genotypes: &[JGt],
    alleles: &[String],
    keep: usize,
) -> Vec<String> {
    let n = alleles.len();
    let non_ref = alleles.iter().position(|a| a == NON_REF_ALLELE);
    let proper = n - if non_ref.is_some() { 2 } else { 1 };
    if keep >= proper {
        return alleles.to_vec();
    }
    let gts = diploid_genotypes(n);
    let mut sums = vec![0.0f64; n];
    let mut order: Vec<&JGt> = genotypes.iter().collect();
    order.sort_by(|a, b| a.name.cmp(&b.name));
    for g in order {
        let Some(gls) = &g.gls else { continue };
        let best = max_element_index(gls);
        let diff = (gls[best] - gls[0]).abs();
        let (a, b) = gts[best];
        for (allele, s) in sums.iter_mut().enumerate().skip(1) {
            if a == allele || b == allele {
                *s += diff;
            }
        }
    }
    let mut alts: Vec<usize> = (1..n).filter(|&i| Some(i) != non_ref).collect();
    alts.sort_by(|&x, &y| sums[y].partial_cmp(&sums[x]).expect("no NaN"));
    let kept: std::collections::HashSet<usize> = alts.into_iter().take(keep).collect();
    (0..n)
        .filter(|&i| i == 0 || Some(i) == non_ref || kept.contains(&i))
        .map(|i| alleles[i].clone())
        .collect()
}

// ---------------------------------------------------------------------------------------
// The engine
// ---------------------------------------------------------------------------------------

struct Call {
    alleles: Vec<String>,
    log10_confidence: f64,
    low_qual: bool,
    genotypes: Vec<JGt>,
    mleac: Vec<i32>,
    mleaf: Vec<f64>,
}

struct Engine {
    stand_call_conf: f64,
    /// OutputMode.EMIT_ALL_ACTIVE_SITES (the force-output engine of `--include-non-variant-sites`).
    emit_all_active_sites: bool,
    /// `upstreamDeletionsLoc`: (contig, start, end) of emitted deletions.
    upstream_deletions: Vec<(usize, u64, u64)>,
    rng: GatkJavaRng,
}

impl Engine {
    /// `GenotypingEngine.recordDeletions`.
    fn record_deletions(&mut self, contig: usize, start: u64, ref_len: usize, alleles: &[String]) {
        loop {
            let Some((i, &(c, _, e))) = self
                .upstream_deletions
                .iter()
                .enumerate()
                .min_by_key(|(_, d)| d.2)
            else {
                break;
            };
            if c != contig || e < start {
                self.upstream_deletions.remove(i);
            } else {
                break;
            }
        }
        for a in alleles {
            // Allele.length(): the bases, also for '*' and symbolic alleles.
            if ref_len > a.len() {
                let size = (ref_len - a.len()) as u64;
                self.upstream_deletions.push((contig, start, start + size));
            }
        }
    }

    /// `GenotypingEngine.isVcCoveredByDeletion`.
    fn covered_by_deletion(&self, contig: usize, start: u64) -> bool {
        self.upstream_deletions
            .iter()
            .any(|&(c, s, e)| c == contig && s < start && start <= e)
    }

    /// `GenotypingEngine.calculateGenotypes(vc, null, [])`.
    fn calculate_genotypes(
        &mut self,
        contig: usize,
        start: u64,
        alleles: &[String],
        genotypes: &[JGt],
    ) -> Option<Call> {
        if alleles.len() > MAX_ALLELES_THAT_CAN_BE_GENOTYPED
            || !genotypes.iter().any(|g| g.gls.is_some())
            || genotypes.is_empty()
        {
            return None;
        }
        let (reduced_alleles, reduced_gts) = if MAX_ALTERNATE_ALLELES < alleles.len() - 1 {
            let keep = calculate_most_likely_alleles(genotypes, alleles, MAX_ALTERNATE_ALLELES);
            let gts = subset_alleles(genotypes, alleles, &keep, Assignment::BestMatchToOriginal);
            (keep, gts)
        } else {
            (alleles.to_vec(), genotypes.to_vec())
        };
        let af = af_calculate(&reduced_gts, &reduced_alleles);
        // calculateOutputAlleleSubset
        let threshold = self.stand_call_conf * -0.1;
        let alt_count = reduced_alleles.len() - 1;
        let mut out_alts: Vec<usize> = Vec::new();
        let mut mono = true;
        for (i, a) in reduced_alleles.iter().enumerate().skip(1) {
            let lone_non_ref = alt_count == 1 && a == NON_REF_ALLELE;
            let plausible = af.log10_p_absent[i] + AF_EPSILON < threshold;
            let spurious = a == SPAN_DEL_ALLELE && !self.covered_by_deletion(contig, start);
            if (plausible || lone_non_ref) && !spurious {
                out_alts.push(i);
            }
            mono &= !(plausible && !spurious);
        }
        let log10_conf = if !mono {
            af.log10_p_no_variant + 0.0
        } else {
            log10_one_minus_pow10(af.log10_p_no_variant) + 0.0
        };
        let phred = (-10.0 * log10_conf) + 0.0;
        let passes_emit = !mono && phred >= self.stand_call_conf;
        let first_not_non_ref = out_alts
            .first()
            .is_none_or(|&i| reduced_alleles[i] != NON_REF_ALLELE);
        if !passes_emit && !self.emit_all_active_sites && first_not_non_ref {
            return None;
        }
        if !self.emit_all_active_sites
            && out_alts.len() == 1
            && reduced_alleles[out_alts[0]] == SPAN_DEL_ALLELE
        {
            return None;
        }
        let mut out_alleles = vec![alleles[0].clone()];
        out_alleles.extend(out_alts.iter().map(|&i| reduced_alleles[i].clone()));
        self.record_deletions(contig, start, alleles[0].len(), &out_alleles);
        let low_qual = phred < self.stand_call_conf;
        let gts = if out_alleles.len() == 1 {
            subset_to_ref_only(genotypes)
        } else {
            subset_alleles(genotypes, alleles, &out_alleles, Assignment::PreferPls)
        };
        let an = gts
            .iter()
            .flat_map(|g| g.gt.iter())
            .filter(|a| a.is_some())
            .count() as f64;
        let mleac: Vec<i32> = out_alts.iter().map(|&i| af.mle_counts[i]).collect();
        let mleaf = mleac.iter().map(|&c| (c as f64 / an).min(1.0)).collect();
        Some(Call {
            alleles: out_alleles,
            log10_confidence: log10_conf,
            low_qual,
            genotypes: gts,
            mleac,
            mleaf,
        })
    }
}

/// `GATKVariantContextUtils.subsetToRefOnly`: REF genotypes that keep only DP and GQ.
fn subset_to_ref_only(genotypes: &[JGt]) -> Vec<JGt> {
    genotypes
        .iter()
        .map(|g| JGt {
            name: g.name.clone(),
            gt: vec![Some(0); if g.ploidy() == 0 { 2 } else { g.ploidy() }],
            phased: false,
            gls: None,
            gq: g.gq,
            dp: g.dp,
            ad: None,
            extra: Vec::new(),
        })
        .collect()
}

/// `GATKVariantContextUtils.isProperlyPolymorphic`.
fn is_properly_polymorphic(alleles: &[String]) -> bool {
    let alts = &alleles[1..];
    if alts.is_empty() {
        false
    } else if alts.len() == 1 {
        !(alts[0] == SPAN_DEL_ALLELE || alts[0].starts_with('<'))
    } else {
        !(alts[0] == SPAN_DEL_ALLELE && alts[1] == NON_REF_ALLELE)
    }
}

// ---------------------------------------------------------------------------------------
// Annotations without reads
// ---------------------------------------------------------------------------------------

/// `QualByDepth.getDepth(genotypes, null)`.
fn qd_depth(gts: &[JGt]) -> i32 {
    let mut depth = 0;
    let mut ad_restricted = 0;
    for g in gts {
        if !g.is_het() && !g.is_hom_var() {
            continue;
        }
        if let Some(ad) = &g.ad {
            let total: i32 = ad.iter().sum();
            if total != 0 {
                if total - ad[0] > 1 {
                    ad_restricted += total;
                }
                depth += total;
                continue;
            }
        }
        if let Some(dp) = g.dp {
            depth += dp;
        }
    }
    if ad_restricted > 0 {
        ad_restricted
    } else {
        depth
    }
}

/// `StrandBiasTest.getTableFromSamples(genotypes, minCount)`: summed SB of the samples whose
/// counts pass `minCount`; `None` when no sample has SB.
fn sb_table(gts: &[JGt], min_count: i32) -> Option<[u32; 4]> {
    let mut sum = [0u32; 4];
    let mut found = false;
    for g in gts {
        let Some(sb) = g.extra("SB") else { continue };
        found = true;
        let v: Vec<i32> = sb.split(',').filter_map(|x| x.parse().ok()).collect();
        if v.len() == 4 && v.iter().sum::<i32>() > min_count {
            for i in 0..4 {
                sum[i] += v[i] as u32;
            }
        }
    }
    found.then_some(sum)
}

/// `GenotypeUtils.computeDiploidGenotypeCounts(vc, genotypes, true)` and the sample count of
/// `ExcessHet.calculateEH`.
fn excess_het(gts: &[JGt], n_alleles: usize) -> Option<f64> {
    let (mut refs, mut hets, mut homs) = (0.0f64, 0.0f64, 0.0f64);
    let mut sample_count = 0;
    for g in gts {
        let diploid_with_gls = g.gls.is_some() && g.ploidy() == 2;
        let called_diploid =
            g.is_called() && g.ploidy() == 2 && (g.gls.is_some() || g.gq.is_some());
        if called_diploid {
            sample_count += 1;
        }
        if !diploid_with_gls && !called_diploid {
            continue;
        }
        let Some(gls) = &g.gls else {
            if g.is_hom_ref() {
                refs += 1.0;
            }
            continue;
        };
        let norm = normalize_from_log10_to_linear(gls);
        let bi: Vec<f64> = if n_alleles > 2 {
            let max_i = max_element_index(&norm);
            let (a1, a2) = diploid_genotypes(n_alleles)[max_i];
            if a1 != 0 && a2 != 0 {
                homs += 1.0;
                continue;
            }
            let mut max_l = norm[1];
            let (mut het_i, mut var_i) = (1usize, 2usize);
            for alt in 1..n_alleles {
                let h = diploid_index(0, alt);
                if norm[h] > max_l {
                    max_l = norm[h];
                    het_i = h;
                    var_i = diploid_index(alt, alt);
                }
            }
            let v = [norm[0], norm[het_i], norm[var_i]];
            let s: f64 = v.iter().sum();
            v.iter().map(|x| x / s).collect()
        } else {
            norm
        };
        let (r, h, v) = (bi[0], bi[1], bi[2]);
        refs += fast_round(r) as f64;
        if r != h {
            hets += fast_round(h) as f64;
        }
        if v != h {
            homs += fast_round(v) as f64;
        }
    }
    if sample_count < 1 {
        return None;
    }
    let pval = exact_test(hets as i32, refs as i32, homs as i32);
    if pval < 10e-60 {
        return Some(160.0);
    }
    Some(-10.0 * pval.java_log10() + 0.0)
}

// ---------------------------------------------------------------------------------------
// Output
// ---------------------------------------------------------------------------------------

struct Out {
    contig: Rc<str>,
    start: u64,
    id: String,
    alleles: Vec<String>,
    qual: Option<f64>,
    low_qual: bool,
    info: BTreeMap<String, Attr>,
    genotypes: Vec<JGt>,
}

fn write_record(
    w: &mut dyn Write,
    samples: &[Rc<str>],
    r: &Out,
    line: &mut String,
) -> GatkResult<()> {
    line.clear();
    line.push_str(&format!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
        r.contig,
        r.start,
        r.id,
        r.alleles[0],
        if r.alleles.len() > 1 {
            r.alleles[1..].join(",")
        } else {
            ".".to_string()
        },
        r.qual.map(htsjdk_format_qual).unwrap_or_else(|| ".".into()),
        if r.low_qual { "LowQual" } else { "." }
    ));
    if r.info.is_empty() {
        line.push('.');
    } else {
        let parts: Vec<String> = r
            .info
            .iter()
            .map(|(k, v)| format!("{k}={}", v.write()))
            .collect();
        line.push_str(&parts.join(";"));
    }
    let mut keys: Vec<String> = vec!["GT".into()];
    let mut add = |k: &str| {
        if !keys.iter().any(|x| x == k) {
            keys.push(k.to_string());
        }
    };
    for g in &r.genotypes {
        if g.ad.is_some() {
            add("AD");
        }
        if g.dp.is_some() {
            add("DP");
        }
        if g.gq.is_some() {
            add("GQ");
        }
        if g.gls.is_some() {
            add("PL");
        }
        for (k, v) in &g.extra {
            if v != "." {
                add(k);
            }
        }
    }
    let keys = htsjdk_genotype_key_order(&keys);
    line.push('\t');
    line.push_str(&keys.join(":"));
    let by_name: HashMap<&str, &JGt> = r.genotypes.iter().map(|g| (&*g.name, g)).collect();
    for s in samples {
        line.push('\t');
        let Some(g) = by_name.get(&**s) else {
            line.push_str("./.");
            continue;
        };
        let mut vals: Vec<String> = Vec::new();
        for k in &keys {
            vals.push(match k.as_str() {
                "GT" => {
                    let sep = if g.phased { "|" } else { "/" };
                    g.gt.iter()
                        .map(|a| a.map(|i| i.to_string()).unwrap_or_else(|| ".".into()))
                        .collect::<Vec<_>>()
                        .join(sep)
                }
                "AD" => g.ad.as_ref().map(|v| join(v)).unwrap_or_else(|| ".".into()),
                "DP" => g.dp.map(|v| v.to_string()).unwrap_or_else(|| ".".into()),
                "GQ" => g.gq.map(|v| v.to_string()).unwrap_or_else(|| ".".into()),
                "PL" => g
                    .gls
                    .as_ref()
                    .map(|v| join(&gls_to_pls(v)))
                    .unwrap_or_else(|| ".".into()),
                other => g
                    .extra(other)
                    .map(str::to_string)
                    .unwrap_or_else(|| ".".into()),
            });
        }
        while vals.len() > 1 && vals.last().is_some_and(|v| v == ".") {
            vals.pop();
        }
        line.push_str(&vals.join(":"));
    }
    line.push('\n');
    w.write_all(line.as_bytes())
        .map_err(|e| GatkError::io("write joint VCF", e))
}

fn join(v: &[i32]) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

// ---------------------------------------------------------------------------------------
// Per record
// ---------------------------------------------------------------------------------------

fn to_merge_input(vc: &Vc) -> MergeVcInput {
    MergeVcInput {
        source: vc.source.to_string(),
        start: vc.start,
        alleles: vc
            .alleles
            .iter()
            .enumerate()
            .map(|(i, a)| MergeAllele {
                bases: a.clone(),
                is_reference: i == 0,
            })
            .collect(),
        genotypes: vc
            .genotypes
            .iter()
            .map(|g| MergeGenotype {
                sample: g.name.to_string(),
                pl: if g.has("PL") { g.int_list("PL") } else { None },
                ad: if g.has("AD") { g.int_list("AD") } else { None },
            })
            .collect(),
    }
}

/// GT indices of a genotype over `alleles` (`None` for `.`), and whether it is phased.
fn parse_gt(g: &Gt) -> (Vec<Option<usize>>, bool) {
    match g.get("GT") {
        None => (vec![None, None], false),
        Some(gt) => {
            let phased = gt.contains('|');
            (
                gt.split(['/', '|'])
                    .map(|a| a.parse::<usize>().ok())
                    .collect(),
                phased,
            )
        }
    }
}

/// `GenotypeGVCFs.apply(loc, variants)` → `GenotypeGVCFsEngine.callRegion` / `regenotypeVC`.
/// `vcs` are the contexts to merge at `loc` (`getVariantSubsetToProcess`).
fn call_locus(
    engine: &mut Engine,
    vcs: &[Vc],
    loc: u64,
    ref_base: u8,
    info_types: &HashMap<String, String>,
    include_non_variants: bool,
) -> GatkResult<Option<Out>> {
    let first = &vcs[0];
    // merger.merge(vcs, loc, refBase, removeNonRefSymbolicAllele = true, false)
    let inputs: Vec<MergeVcInput> = vcs.iter().map(to_merge_input).collect();
    let Some(merged) =
        merge_reference_confidence(&first.contig, loc, &inputs, Some(ref_base), true, false)?
    else {
        return Ok(None);
    };
    let merged_alleles = merged.alleles.clone();
    let is_variant = merged_alleles.len() >= 2;
    if !is_variant && !include_non_variants {
        return Ok(None); // a reference block
    }
    let (id, mut info) = merge_attributes(vcs, loc, info_types);
    let depth: i64 = match info.get("DP") {
        Some(Attr::Str(s)) => s.parse().unwrap_or(0),
        Some(Attr::Int(i)) => *i,
        _ => 0,
    };
    // Merged genotypes: PL/AD remapped; GT by BEST_MATCH_TO_ORIGINAL when the genotype should
    // be called (callGTAlleles), else no-call.
    let mut genotypes: Vec<JGt> = Vec::new();
    let mut k = 0;
    for vc in vcs {
        for g in &vc.genotypes {
            let m = &merged.genotypes[k];
            k += 1;
            let (gt, phased) = parse_gt(g);
            let pl = m.pl.clone();
            let non_informative = pl.as_ref().is_none_or(|p| p.iter().all(|&x| x == 0));
            let gq = parse_int(g.get("GQ"));
            let should_call = !non_informative || gq.is_some();
            let gt = gt
                .iter()
                .map(|a| {
                    if !should_call {
                        return None;
                    }
                    a.map(|i| {
                        let allele = vc.alleles.get(i).map(String::as_str).unwrap_or("");
                        merged_alleles.iter().position(|x| x == allele).unwrap_or(0)
                    })
                })
                .collect();
            genotypes.push(JGt {
                name: g.name.clone(),
                gt,
                phased,
                gls: pl.map(|p| p.iter().map(|&x| x as f64 / -10.0).collect()),
                gq,
                dp: parse_int(g.get("DP")),
                ad: m.ad.clone(),
                extra: g
                    .fields
                    .iter()
                    .filter(|(k, _)| !matches!(&**k, "GT" | "AD" | "DP" | "GQ" | "PL"))
                    .cloned()
                    .collect(),
            });
        }
    }

    // regenotypeVC
    let (alleles, result_gts, qual, low_qual) = if is_variant && depth > 0 {
        let Some(call) =
            engine.calculate_genotypes(first.contig_idx, loc, &merged_alleles, &genotypes)
        else {
            return Ok(None);
        };
        if !(is_properly_polymorphic(&call.alleles) || include_non_variants) {
            return Ok(None);
        }
        // addGenotypingAnnotations + finalizeAnnotations (RMSMappingQuality).
        let list = |v: Vec<String>| {
            if v.is_empty() {
                Attr::Str(".".into())
            } else {
                Attr::Str(v.join(","))
            }
        };
        info.insert(
            "MLEAC".into(),
            list(call.mleac.iter().map(|c| c.to_string()).collect()),
        );
        info.insert(
            "MLEAF".into(),
            list(call.mleaf.iter().map(|&f| format_vcf_double(f)).collect()),
        );
        if let Some(Attr::Str(raw)) = info.remove("RAW_MQandDP") {
            let v: Vec<i64> = raw
                .split(',')
                .filter_map(|x| x.trim().parse().ok())
                .collect();
            if v.len() == 2 {
                let rms = (v[0] as f64 / v[1] as f64).sqrt();
                info.insert("MQ".into(), Attr::Str(java_fixed(rms, 2)));
            }
        }
        for k in ["AS_QUAL", "QUALapprox", "VarDP", "RAW_GT_COUNT"] {
            info.remove(k);
        }
        (
            reverse_trim_alleles(&call.alleles),
            call.genotypes,
            Some(-10.0 * call.log10_confidence),
            call.low_qual,
        )
    } else {
        (merged_alleles, genotypes, None, false)
    };
    let n_alleles = alleles.len();
    let result_is_variant = n_alleles >= 2;
    let polymorphic = result_gts
        .iter()
        .any(|g| g.gt.iter().any(|a| matches!(a, Some(i) if *i > 0)));

    let genotypes = if polymorphic && depth > 0 {
        // assignNoCallsAnnotationExcludedGenotypes, then annotateContext.
        let ann_gts: Vec<JGt> = result_gts
            .iter()
            .map(|g| {
                let exclude = g.is_hom_ref()
                    && g.gls.is_none()
                    && g.dp.is_none_or(|d| d == 0)
                    && g.gq == Some(0);
                let mut g = g.clone();
                if exclude {
                    g.gt = vec![None; g.ploidy()];
                }
                g
            })
            .collect();
        chromosome_counts(&mut info, &ann_gts, n_alleles);
        if let Some(q) = qual {
            let d = qd_depth(&ann_gts);
            if d != 0 {
                let qd = qual_by_depth_with_rng(q, d, &mut engine.rng);
                info.insert("QD".into(), Attr::Str(java_fixed(qd, 2)));
            }
        }
        if result_is_variant {
            strand_and_het(&mut info, &ann_gts, n_alleles);
        }
        cleanup_genotypes(result_gts, n_alleles, result_is_variant, false)
    } else if include_non_variants {
        // cleanupGenotypeAnnotations(result, createRefGTs = true), then annotateContext
        // without the rank-sum and mapping-quality annotations.
        let cleaned = cleanup_genotypes(result_gts, n_alleles, result_is_variant, true);
        chromosome_counts(&mut info, &cleaned, n_alleles);
        if let Some(q) = qual {
            let d = qd_depth(&cleaned);
            if d != 0 {
                let qd = qual_by_depth_with_rng(q, d, &mut engine.rng);
                info.insert("QD".into(), Attr::Str(java_fixed(qd, 2)));
            }
        }
        if result_is_variant {
            strand_and_het(&mut info, &cleaned, n_alleles);
        }
        cleaned
    } else {
        return Ok(None);
    };
    Ok(Some(Out {
        contig: first.contig.clone(),
        start: loc,
        id,
        alleles,
        qual,
        low_qual,
        info,
        genotypes,
    }))
}

/// `ChromosomeCounts` (`VariantContextUtils.calculateChromosomeCounts(vc, map, true, {})`).
fn chromosome_counts(info: &mut BTreeMap<String, Attr>, gts: &[JGt], n_alleles: usize) {
    let an: usize = gts
        .iter()
        .flat_map(|g| g.gt.iter())
        .filter(|a| a.is_some())
        .count();
    if an == 0 {
        info.remove("AC");
        info.remove("AF");
        info.remove("AN");
        return;
    }
    info.insert("AN".into(), Attr::Int(an as i64));
    if n_alleles < 2 {
        info.remove("AC");
        info.remove("AF");
        return;
    }
    let ac: Vec<usize> = (1..n_alleles)
        .map(|i| {
            gts.iter()
                .flat_map(|g| g.gt.iter())
                .filter(|a| **a == Some(i))
                .count()
        })
        .collect();
    info.insert(
        "AC".into(),
        Attr::Str(
            ac.iter()
                .map(|c| c.to_string())
                .collect::<Vec<_>>()
                .join(","),
        ),
    );
    info.insert(
        "AF".into(),
        Attr::Str(
            ac.iter()
                .map(|&c| format_vcf_double(c as f64 / an as f64))
                .collect::<Vec<_>>()
                .join(","),
        ),
    );
}

/// FisherStrand / StrandOddsRatio from the per-sample SB, and ExcessHet (variant contexts only).
fn strand_and_het(info: &mut BTreeMap<String, Attr>, gts: &[JGt], n_alleles: usize) {
    if let Some(t) = sb_table(gts, 2) {
        info.insert(
            "FS".into(),
            Attr::Str(java_fixed(
                fisher_strand_statistic(t[0], t[1], t[2], t[3]),
                3,
            )),
        );
    }
    if let Some(t) = sb_table(gts, 0) {
        info.insert(
            "SOR".into(),
            Attr::Str(java_fixed(strand_odds_ratio(t[0], t[1], t[2], t[3]), 3)),
        );
    }
    if let Some(eh) = excess_het(gts, n_alleles) {
        info.insert("ExcessHet".into(), Attr::Str(java_fixed(eh, 4)));
    }
}

/// `GenotypeGVCFsEngine.cleanupGenotypeAnnotations(vc, createRefGTs, keepSB = false)`.
fn cleanup_genotypes(
    gts: Vec<JGt>,
    n_alleles: usize,
    vc_is_variant: bool,
    create_ref_gts: bool,
) -> Vec<JGt> {
    gts.into_iter()
        .map(|mut g| {
            let mut depth = g.dp.unwrap_or(0);
            if let Some(m) = parse_int(g.extra("MIN_DP")) {
                depth = m;
                g.dp = Some(m);
            }
            g.extra.retain(|(k, _)| &**k != "MIN_DP" && &**k != "SB");
            // hasExtendedAttribute(PGT): a missing value ('.') is not an attribute.
            if g.is_hom_var() {
                for (k, v) in g.extra.iter_mut() {
                    if &**k == "PGT" && v != "." {
                        *v = "1|1".to_string();
                    }
                }
            }
            if g.ad.is_none() && vc_is_variant {
                let mut ad = vec![0; n_alleles];
                ad[0] = depth;
                g.ad = Some(ad);
            }
            if create_ref_gts {
                if let Some(gq) = g.gq.take() {
                    g.extra.push((Rc::from("RGQ"), gq.to_string()));
                    if depth > 0 && gq > 0 {
                        let ploidy = g.ploidy();
                        g.gt = vec![Some(0); ploidy];
                    }
                }
                g.gls = None;
            }
            g
        })
        .collect()
}

// ---------------------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------------------

fn write_header(out: &mut dyn Write, input: &Input, args: &GenotypeGvcfsArgs) -> GatkResult<()> {
    let mut lines: Vec<String> = input
        .header
        .meta
        .iter()
        .filter(|l| !l.starts_with("##fileformat") && !l.starts_with("##GVCFBlock"))
        .cloned()
        .collect();
    let extra = [
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes, for each ALT allele, in the same order as listed\">",
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency, for each ALT allele, in the same order as listed\">",
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">",
        "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Approximate read depth; some reads may have been filtered\">",
        "##INFO=<ID=ExcessHet,Number=1,Type=Float,Description=\"Phred-scaled p-value for exact test of excess heterozygosity\">",
        "##INFO=<ID=FS,Number=1,Type=Float,Description=\"Phred-scaled p-value using Fisher's exact test to detect strand bias\">",
        "##INFO=<ID=MLEAC,Number=A,Type=Integer,Description=\"Maximum likelihood expectation (MLE) for the allele counts (not necessarily the same as the AC), for each ALT allele, in the same order as listed\">",
        "##INFO=<ID=MLEAF,Number=A,Type=Float,Description=\"Maximum likelihood expectation (MLE) for the allele frequency (not necessarily the same as the AF), for each ALT allele, in the same order as listed\">",
        "##INFO=<ID=MQ,Number=1,Type=Float,Description=\"RMS Mapping Quality\">",
        "##INFO=<ID=QD,Number=1,Type=Float,Description=\"Variant Confidence/Quality by Depth\">",
        "##INFO=<ID=SOR,Number=1,Type=Float,Description=\"Symmetric Odds Ratio of 2x2 contingency table to detect strand bias\">",
        "##FILTER=<ID=LowQual,Description=\"Low quality\">",
    ];
    for e in extra {
        let id = e
            .split_once("<ID=")
            .map(|(_, r)| r.split(',').next().unwrap_or(""))
            .unwrap_or("");
        let kind = e.split('=').next().unwrap_or("");
        if !lines
            .iter()
            .any(|l| l.starts_with(&format!("{kind}=<ID={id},")))
        {
            lines.push(e.to_string());
        }
    }
    lines.push(format!(
        "##GATKCommandLine=<ID=GenotypeGVCFs,CommandLine=\"gatk-rs GenotypeGVCFs --output {} --variant {} --reference {}\",Version=\"gatk-rs {}\">",
        args.output.display(),
        args.variant.display(),
        args.reference.display(),
        env!("CARGO_PKG_VERSION")
    ));
    lines.sort();
    let mut text = String::from("##fileformat=VCFv4.2\n");
    for l in lines {
        text.push_str(&l);
        text.push('\n');
    }
    let mut samples = input.header.samples.clone();
    samples.sort();
    text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in &samples {
        text.push('\t');
        text.push_str(s);
    }
    text.push('\n');
    out.write_all(text.as_bytes())
        .map_err(|e| GatkError::io("write joint VCF header", e))
}

pub fn run_genotype_gvcfs(args: &GenotypeGvcfsArgs) -> GatkResult<()> {
    let dict = SequenceDictionary::from_fasta_path(&args.reference)?;
    let names = Rc::new(ContigNames {
        names: dict.contig_names().map(Rc::from).collect(),
        index: dict
            .contig_names()
            .enumerate()
            .map(|(i, n)| (n.to_string(), i))
            .collect(),
    });
    let intervals = resolve_intervals(&dict, &names, args.intervals.as_deref())?;
    let mut input = Input::open(&args.variant, 0)?;
    let info_types = input.header.info_types.clone();
    let mut samples = input.header.samples.clone();
    samples.sort();

    let file = std::fs::File::create(&args.output)
        .map_err(|e| GatkError::io(format!("create {}", args.output.display()), e))?;
    let mut out: Box<dyn Write> = Box::new(BufWriter::with_capacity(1 << 20, file));
    write_header(&mut *out, &input, args)?;

    let mut reference = Reference {
        cache: ReferenceWindowCache::new(args.reference.clone(), 1),
        dict: dict.clone(),
        contig: None,
        names: names.clone(),
    };
    let mut engine = Engine {
        stand_call_conf: args.stand_call_conf,
        emit_all_active_sites: args.include_non_variant_sites,
        upstream_deletions: Vec::new(),
        rng: GatkJavaRng::reset_gatk_default(),
    };
    let mut line = String::new();
    if !args.include_non_variant_sites {
        // By variant: apply(vc, [vc]) for every record.
        while let Some(vc) = next_in_intervals(&mut input, &dict, &names, intervals.as_ref())? {
            // Reference blocks have only <NON_REF>: no variant once it is removed.
            if !vc.alleles[1..].iter().any(|a| a != NON_REF_ALLELE) {
                continue;
            }
            let ref_base = reference.base(vc.contig_idx, vc.start)?;
            let start = vc.start;
            if let Some(rec) = call_locus(
                &mut engine,
                std::slice::from_ref(&vc),
                start,
                ref_base,
                &info_types,
                false,
            )? {
                // isSpanningDeletionOnly records are not written.
                if !(rec.alleles.len() == 2 && rec.alleles[1] == SPAN_DEL_ALLELE) {
                    write_record(&mut *out, &samples, &rec, &mut line)?;
                }
            }
        }
    } else {
        // By locus: every position of the traversal intervals that a record overlaps.
        let within = |contig: usize, pos: u64| -> bool {
            match intervals.as_ref() {
                None => true,
                Some(m) => m.get(&contig).is_some_and(|v| {
                    let i = v.partition_point(|&(_, e)| e < pos);
                    i < v.len() && v[i].0 <= pos
                }),
            }
        };
        let mut active: Vec<Vc> = Vec::new();
        let mut next = next_in_intervals(&mut input, &dict, &names, intervals.as_ref())?;
        let mut pos: (usize, u64) = (0, 0);
        loop {
            if active.is_empty() {
                let Some(n) = next.as_ref() else { break };
                pos = (n.contig_idx, n.start);
            }
            while let Some(n) = next.as_ref() {
                if n.contig_idx == pos.0 && n.start <= pos.1 {
                    active.push(next.take().expect("peeked"));
                    next = next_in_intervals(&mut input, &dict, &names, intervals.as_ref())?;
                } else {
                    break;
                }
            }
            active.retain(|v| v.contig_idx == pos.0 && v.end >= pos.1);
            if active.is_empty() {
                continue;
            }
            if within(pos.0, pos.1) {
                let starting: Vec<&Vc> = active.iter().filter(|v| v.start == pos.1).collect();
                let vcs: Vec<Vc> = match starting.len() {
                    0 => active.clone(),
                    1 => vec![starting[0].clone()],
                    _ => {
                        return Err(GatkError::argument(format!(
                        "Variant input contains more than one variant starting at location: {}:{}",
                        active[0].contig, pos.1
                    )))
                    }
                };
                let ref_base = reference.base(pos.0, pos.1)?;
                if let Some(rec) =
                    call_locus(&mut engine, &vcs, pos.1, ref_base, &info_types, true)?
                {
                    write_record(&mut *out, &samples, &rec, &mut line)?;
                }
            }
            pos.1 += 1;
        }
    }
    out.flush()
        .map_err(|e| GatkError::io("flush joint VCF", e))?;
    Ok(())
}
