//! Faithful port of GATK 4.4 `HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods`
//! (default HaplotypeCaller arguments: diploid, single sample, no DRAGEN/BQD/FRD,
//! no contamination, `EMIT_VARIANTS_ONLY`, `USE_PLS_TO_ASSIGN`).
//!
//! One pass per event start position inside the active window:
//! 1. `getVariantContextsFromActiveHaplotypes` (incl. spanning events) + `replaceSpanDels`
//! 2. `makeMergedVariantContext` (`simpleMerge`: longest REF, `createAlleleMapping`)
//! 3. `createAlleleMapper` (allele → haplotypes)
//! 4. `AlleleLikelihoods.marginalize` (max over the allele's haplotypes)
//! 5. `retainEvidence` (alignment overlap with the VC ± `informativeReadOverlapMargin`)
//! 6. `calculateGLsForThisEvent` (`GenotypeLikelihoodCalculator`, PLs)
//! 7. `GenotypingEngine.calculateGenotypes` (`AlleleFrequencyCalculator`, output allele
//!    subset, emit threshold, `subsetAlleles` + `makeGenotypeCall`)
//! 8. `makeAnnotatedCall` reverse trim; AD/DP as `DepthPerAlleleBySample`/`DepthPerSampleHC`.
//!
//! No step looks at Java output or adjusts likelihoods after the fact.

use super::{GenotypedSiteCall, HcGenotypingConfig, RegionGenotypeResult};
use crate::bio_ids::{HaplotypeIndex, ReadIndex};
use crate::event_map::{build_per_haplotype_variation_events, VariationEvent};
use crate::genome_loc::GenomePosition;
use crate::genotyping::{GenotypeFormatFields, HaplotypeLikelihoodAggregation};
use crate::haplotype::Haplotype;
use crate::java_math::JavaLog10 as _;
use crate::region_read_likelihood::RegionReadLikelihood;
use crate::shared_bam::SharedBamRecord;
use std::cell::RefCell;

/// `HomoSapiensConstants.SNP_HETEROZYGOSITY`.
const SNP_HETEROZYGOSITY: f64 = 1e-3;
/// `HomoSapiensConstants.INDEL_HETEROZYGOSITY`.
const INDEL_HETEROZYGOSITY: f64 = 1.0 / 8000.0;
/// `GenotypeCalculationArgumentCollection.heterozygosityStandardDeviation`.
const HETEROZYGOSITY_STANDARD_DEVIATION: f64 = 0.01;
/// `AlleleFrequencyCalculator.THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE`.
const AF_CONVERGENCE: f64 = 0.1;
/// `AFCalculationResult.EPSILON`.
const AF_EPSILON: f64 = 1.0e-10;
/// `GATKVariantContextUtils.SUM_GL_THRESH_NOCALL`.
const SUM_GL_THRESH_NOCALL: f64 = -0.1;
/// `AlleleLikelihoods.LOG_10_INFORMATIVE_THRESHOLD`.
const LOG10_INFORMATIVE_THRESHOLD: f64 = 0.2;
/// `GenotypeLikelihoodCalculators.computeMaxAcceptableAlleleCount(2, 1024)`.
const MAX_ALLELES_DIPLOID_1024: usize = 44;
/// `GenotypeCalculationArgumentCollection.DEFAULT_MAX_ALTERNATE_ALLELES`.
const MAX_ALTERNATE_ALLELES: usize = 6;

pub const SPAN_DEL: &str = "*";
/// `Allele.NON_REF_ALLELE` (symbolic: `length() == 0`).
pub const NON_REF: &str = "<NON_REF>";

/// htsjdk `Allele.length()`: 0 for symbolic alleles.
fn allele_length(a: &str) -> usize {
    if a == NON_REF {
        0
    } else {
        a.len()
    }
}

/// Apache Commons Math `Median` (`Percentile(50)`, legacy estimation) over `v`; NaN when empty.
fn commons_median(v: &mut [f64]) -> f64 {
    let n = v.len();
    if n == 0 {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).expect("no NaN"));
    if n == 1 {
        return v[0];
    }
    let pos = 0.5 * (n as f64 + 1.0);
    let fpos = pos.floor();
    let d = pos - fpos;
    let ipos = fpos as usize;
    if pos < 1.0 {
        return v[0];
    }
    if pos >= n as f64 {
        return v[n - 1];
    }
    let lower = v[ipos - 1];
    let upper = v[ipos];
    lower + d * (upper - lower)
}

/// `AlleleLikelihoods.updateNonRefAlleleLikelihoods` for one read: the median of the concrete
/// allele likelihoods below the best; NaN when there is none and at most one concrete allele,
/// otherwise the best.
fn non_ref_likelihood(row: &[f64]) -> f64 {
    let best = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut below: Vec<f64> = row
        .iter()
        .copied()
        .filter(|&v| v < best && !v.is_nan())
        .collect();
    let m = commons_median(&mut below);
    if !m.is_nan() {
        m
    } else if row.len() <= 1 {
        f64::NAN
    } else {
        best
    }
}

/// `updateNonRefAlleleLikelihoods(allelesToConsider)` for one read whose row already holds a
/// `<NON_REF>` value at `non_ref`: the median of the considered concrete likelihoods below the
/// best (the best is searched over every allele).
fn non_ref_likelihood_considering(row: &[f64], non_ref: usize, consider: &[bool]) -> f64 {
    let best = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut below: Vec<f64> = row
        .iter()
        .enumerate()
        .filter(|&(i, &v)| i != non_ref && v < best && !v.is_nan() && consider[i])
        .map(|(_, &v)| v)
        .collect();
    let m = commons_median(&mut below);
    if !m.is_nan() {
        m
    } else if row.len() - 1 <= 1 {
        f64::NAN
    } else {
        best
    }
}

/// `GenotypingEngine.upstreamDeletionsLoc`: (contig, start, end) of deletions already called.
pub(crate) type UpstreamDeletions = Vec<(String, u64, u64)>;

/// One access of a region's genotyping to [`UpstreamDeletions`], in call order.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum UpstreamOp {
    /// `isVcCoveredByDeletion` at `loc` and the answer this run got.
    Covered {
        contig: String,
        loc: u64,
        answer: bool,
    },
    /// `recordDeletions`: drop entries of other contigs or ending before `loc`.
    Retain { contig: String, loc: u64 },
    /// `recordDeletions`: add a deletion.
    Push((String, u64, u64)),
}

thread_local! {
    /// The state this thread's current genotyping sees. Java keeps one per engine and visits the
    /// regions in order; gatk-rs genotypes regions in parallel, so each region runs in
    /// [`with_upstream_deletions`] with an explicit start state and logs what it did.
    static UPSTREAM_DELETIONS: RefCell<UpstreamDeletions> = const { RefCell::new(Vec::new()) };
    static UPSTREAM_LOG: RefCell<Option<Vec<UpstreamOp>>> = const { RefCell::new(None) };
}

fn upstream_log(op: impl FnOnce() -> UpstreamOp) {
    UPSTREAM_LOG.with(|l| {
        if let Some(log) = l.borrow_mut().as_mut() {
            log.push(op());
        }
    });
}

/// Run `f` (one region's calling) with `start` as the upstream-deletion state. Returns `f`'s
/// result and the region's [`UpstreamOp`] log. The thread's previous state is restored, so a
/// region that rayon runs on this thread while `f` waits keeps its own state.
pub(crate) fn with_upstream_deletions<T>(
    start: UpstreamDeletions,
    f: impl FnOnce() -> T,
) -> (T, Vec<UpstreamOp>) {
    let prev_state = UPSTREAM_DELETIONS.with(|u| std::mem::replace(&mut *u.borrow_mut(), start));
    let prev_log = UPSTREAM_LOG.with(|l| l.borrow_mut().replace(Vec::new()));
    let out = f();
    let log = UPSTREAM_LOG.with(|l| std::mem::replace(&mut *l.borrow_mut(), prev_log));
    UPSTREAM_DELETIONS.with(|u| *u.borrow_mut() = prev_state);
    (out, log.unwrap_or_default())
}

fn covered_by(state: &UpstreamDeletions, contig: &str, loc: u64) -> bool {
    state
        .iter()
        .any(|(c, s, e)| c == contig && *s < loc && loc <= *e)
}

fn retain_upstream(state: &mut UpstreamDeletions, contig: &str, loc: u64) {
    state.retain(|(c, _, e)| c == contig && *e >= loc);
}

/// `isVcCoveredByDeletion` at `loc` on the current state; logged when `logged` (a `*` allele
/// will read the answer).
pub(crate) fn upstream_covered(contig: &str, loc: u64, logged: bool) -> bool {
    let answer = UPSTREAM_DELETIONS.with(|u| covered_by(&u.borrow(), contig, loc));
    if logged {
        upstream_log(|| UpstreamOp::Covered {
            contig: contig.to_string(),
            loc,
            answer,
        });
    }
    answer
}

/// `recordDeletions` at `loc`: drop stale entries, then add `(contig, loc, end)` per end.
pub(crate) fn upstream_record(contig: &str, loc: u64, ends: impl IntoIterator<Item = u64>) {
    UPSTREAM_DELETIONS.with(|u| {
        let mut u = u.borrow_mut();
        retain_upstream(&mut u, contig, loc);
        upstream_log(|| UpstreamOp::Retain {
            contig: contig.to_string(),
            loc,
        });
        for end in ends {
            let d = (contig.to_string(), loc, end);
            upstream_log(|| UpstreamOp::Push(d.clone()));
            u.push(d);
        }
    });
}

/// Apply a region's log to `state`, the real state before that region. False when a query
/// would have been answered differently: the region must then be called again from `state`
/// (which is left as it was before the mismatching query).
pub(crate) fn replay_upstream(state: &mut UpstreamDeletions, ops: &[UpstreamOp]) -> bool {
    let mut next = state.clone();
    for op in ops {
        match op {
            UpstreamOp::Covered {
                contig,
                loc,
                answer,
            } => {
                if covered_by(&next, contig, *loc) != *answer {
                    return false;
                }
            }
            UpstreamOp::Retain { contig, loc } => retain_upstream(&mut next, contig, *loc),
            UpstreamOp::Push(d) => next.push(d.clone()),
        }
    }
    *state = next;
    true
}

// ---------------------------------------------------------------- MathUtils

/// `MathUtils.log10SumLog10(double, double)`.
#[inline]
pub(crate) fn log10_sum_log10_2(a: f64, b: f64) -> f64 {
    if a > b {
        a + (1.0 + 10f64.powf(b - a)).java_log10()
    } else {
        b + (1.0 + 10f64.powf(a - b)).java_log10()
    }
}

/// `MathUtils.log10SumLog10(double[])`.
pub(crate) fn log10_sum_log10(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NEG_INFINITY;
    }
    let max_i = max_element_index(values);
    let max = values[max_i];
    if max == f64::NEG_INFINITY {
        return max;
    }
    let mut sum = 1.0;
    for (i, &v) in values.iter().enumerate() {
        if i == max_i || v == f64::NEG_INFINITY {
            continue;
        }
        sum += 10f64.powf(v - max);
    }
    max + if sum != 1.0 { sum.java_log10() } else { 0.0 }
}

/// `MathUtils.maxElementIndex` (first maximum).
pub(crate) fn max_element_index(values: &[f64]) -> usize {
    let mut best = 0;
    for i in 1..values.len() {
        if values[i] > values[best] {
            best = i;
        }
    }
    best
}

/// `MathUtils.log10OneMinusPow10`.
pub(crate) fn log10_one_minus_pow10(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    let b = a * std::f64::consts::LN_10;
    let ln = if b < -std::f64::consts::LN_2 {
        (-b.exp()).ln_1p()
    } else {
        (-(b.exp_m1())).ln()
    };
    ln / std::f64::consts::LN_10
}

// ------------------------------------------------------- diploid genotype indexing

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

#[inline]
fn diploid_index(a: usize, b: usize) -> usize {
    let (i, j) = if a <= b { (a, b) } else { (b, a) };
    j * (j + 1) / 2 + i
}

/// htsjdk `GenotypeLikelihoods.GLsToPLs`.
pub(crate) fn gls_to_pls(gls: &[f64]) -> Vec<i32> {
    let adjust = gls.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    gls.iter()
        .map(|&g| {
            let v = (-10.0 * (g - adjust)).min(i32::MAX as f64);
            v.round() as i32
        })
        .collect()
}

/// htsjdk `GenotypeLikelihoods.getGQLog10FromLikelihoods`.
pub(crate) fn gq_log10_from_likelihoods(chosen: usize, gls: &[f64]) -> f64 {
    let mut qual = f64::NEG_INFINITY;
    for (i, &g) in gls.iter().enumerate() {
        if i != chosen && g >= qual {
            qual = g;
        }
    }
    let qual = gls[chosen] - qual;
    if qual < 0.0 {
        let total = log10_sum_log10(gls);
        let chosen_p = 10f64.powf(gls[chosen] - total);
        (1.0 - chosen_p).java_log10()
    } else {
        -qual
    }
}

// --------------------------------------------------------------- event lookup

fn is_simple_deletion(e: &VariationEvent) -> bool {
    e.ref_allele.len() > 1
        && e.alt_allele.len() == 1
        && e.ref_allele.as_bytes()[0] == e.alt_allele.as_bytes()[0]
}

fn is_simple_insertion(e: &VariationEvent) -> bool {
    e.ref_allele.len() == 1
        && e.alt_allele.len() > 1
        && e.ref_allele.as_bytes()[0] == e.alt_allele.as_bytes()[0]
}

/// `EventMap.getOverlappingEvents(loc)` on one haplotype's start-ordered events.
fn overlapping_events(events: &[VariationEvent], loc: u64) -> Vec<&VariationEvent> {
    let mut out: Vec<&VariationEvent> = events
        .iter()
        .filter(|v| v.start_1based.get() <= loc && v.end_1based.get() >= loc)
        .collect();
    let del_end = out
        .iter()
        .position(|v| is_simple_deletion(v) && v.end_1based.get() == loc);
    let has_ins = out.iter().any(|v| is_simple_insertion(v));
    if let (Some(i), true) = (del_end, has_ins) {
        out.remove(i);
    }
    out
}

/// One VC entering `simpleMerge` (after `replaceSpanDels`).
#[derive(Debug, Clone)]
struct LocVc {
    ref_allele: String,
    alt_allele: String,
}

/// `GATKVariantContextUtils.createAlleleMapping` for one alt: extend with the REF suffix
/// unless it is SPAN_DEL (not extendable).
fn remap_alt(long_ref: &str, vc_ref: &str, alt: &str) -> String {
    if vc_ref.len() == long_ref.len() || alt == SPAN_DEL {
        return alt.to_string();
    }
    let mut s = String::with_capacity(alt.len() + long_ref.len() - vc_ref.len());
    s.push_str(alt);
    s.push_str(&long_ref[vc_ref.len()..]);
    s
}

/// Merged VC at one start position: REF first, then alts in `LinkedHashSet` order.
#[derive(Debug, Clone)]
struct MergedVc {
    alleles: Vec<String>,
}

impl MergedVc {
    fn ref_allele(&self) -> &str {
        &self.alleles[0]
    }
}

/// `getVariantContextsFromActiveHaplotypes` + `replaceSpanDels` + `makeMergedVariantContext`.
fn merged_vc_at(
    hap_events: &[&[VariationEvent]],
    loc: u64,
    ref_base_at_loc: u8,
) -> Option<MergedVc> {
    let mut seen: Vec<(u64, &str, &str)> = Vec::new();
    let mut vcs: Vec<LocVc> = Vec::new();
    for events in hap_events {
        for v in overlapping_events(events, loc) {
            let key = (
                v.start_1based.get(),
                v.ref_allele.as_str(),
                v.alt_allele.as_str(),
            );
            if seen.contains(&key) {
                continue;
            }
            seen.push(key);
            if v.start_1based.get() == loc {
                vcs.push(LocVc {
                    ref_allele: v.ref_allele.clone(),
                    alt_allele: v.alt_allele.clone(),
                });
            } else {
                vcs.push(LocVc {
                    ref_allele: (ref_base_at_loc as char).to_string(),
                    alt_allele: SPAN_DEL.to_string(),
                });
            }
        }
    }
    if vcs.is_empty() {
        return None;
    }
    // `determineReferenceAllele`: longest REF (all share the start position).
    let mut long_ref = vcs[0].ref_allele.clone();
    for vc in &vcs[1..] {
        if vc.ref_allele.len() > long_ref.len() {
            long_ref = vc.ref_allele.clone();
        }
    }
    let mut alleles = vec![long_ref.clone()];
    for vc in &vcs {
        let alt = remap_alt(&long_ref, &vc.ref_allele, &vc.alt_allele);
        if !alleles[1..].contains(&alt) {
            alleles.push(alt);
        }
    }
    Some(MergedVc { alleles })
}

/// `createAlleleMapper`: haplotype indices per merged allele (same order as `alleles`).
fn allele_mapper(merged: &MergedVc, hap_events: &[&[VariationEvent]], loc: u64) -> Vec<Vec<usize>> {
    let mut map: Vec<Vec<usize>> = vec![Vec::new(); merged.alleles.len()];
    let long_ref = merged.ref_allele();
    let index_of = |a: &str| {
        merged.alleles[1..]
            .iter()
            .position(|x| x == a)
            .map(|i| i + 1)
    };
    for (h, events) in hap_events.iter().enumerate() {
        let spanning = overlapping_events(events, loc);
        if spanning.is_empty() {
            map[0].push(h);
            continue;
        }
        for e in spanning {
            if e.start_1based.get() == loc {
                if e.ref_allele.len() == long_ref.len() {
                    if let Some(i) = index_of(&e.alt_allele) {
                        map[i].push(h);
                    }
                } else if e.ref_allele.len() < long_ref.len() {
                    let alt = remap_alt(long_ref, &e.ref_allele, &e.alt_allele);
                    if let Some(i) = index_of(&alt) {
                        map[i].push(h);
                    }
                }
            } else {
                if let Some(i) = index_of(SPAN_DEL) {
                    map[i].push(h);
                }
                break;
            }
        }
    }
    map
}

// ------------------------------------------------------- AlleleFrequencyCalculator

struct AfResult {
    log10_p_no_variant: f64,
    /// `(int) Math.round(alleleCounts[i])` of the last EM iteration, per allele.
    mle_counts: Vec<i32>,
    /// Per allele (index 0 unused): log10 P(allele absent).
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

/// `AlleleFrequencyCalculator.calculate` (one diploid sample).
/// `AlleleSubsettingUtils.calculateMostLikelyAlleles(vc, ploidy=2, numAltAllelesToKeep, false)`
/// for one sample: merged-allele indices to keep (REF, the best proper alts by likelihood sum,
/// and `<NON_REF>`), in their original order.
fn calculate_most_likely_alleles(gls: &[f64], alleles: &[String], keep: usize) -> Vec<usize> {
    let n = alleles.len();
    let non_ref = alleles.iter().position(|a| a == NON_REF);
    let proper_alts = n - if non_ref.is_some() { 2 } else { 1 };
    if keep >= proper_alts {
        return (0..n).collect();
    }
    // calculateLikelihoodSums: GL difference between the best genotype (searched from index 0)
    // and hom-ref, added to every alt allele of that genotype.
    let gts = diploid_genotypes(n);
    let best = max_element_index(gls);
    let diff = (gls[best] - gls[0]).abs();
    let mut sums = vec![0.0f64; n];
    let (a, b) = gts[best];
    for (allele, sum) in sums.iter_mut().enumerate().skip(1) {
        if a == allele || b == allele {
            *sum += diff;
        }
    }
    // filterToMaxNumberOfAltAllelesBasedOnScores: stable sort by sum, descending.
    let mut alts: Vec<usize> = (1..n).filter(|&i| Some(i) != non_ref).collect();
    alts.sort_by(|&x, &y| sums[y].partial_cmp(&sums[x]).expect("no NaN"));
    let kept: std::collections::HashSet<usize> = alts.into_iter().take(keep).collect();
    (0..n)
        .filter(|&i| i == 0 || Some(i) == non_ref || kept.contains(&i))
        .collect()
}

fn af_calculate(gls: &[f64], alleles: &[String]) -> AfResult {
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
    let mut counts = vec![0.0f64; n];
    let mut log10_af = vec![-(n as f64).java_log10(); n];
    loop {
        // effectiveAlleleCounts
        let post = log10_normalized_posteriors(gls, &log10_af, &gts);
        let mut log10_res = vec![f64::NEG_INFINITY; n];
        for (gi, &(a, b)) in gts.iter().enumerate() {
            if a == b {
                log10_res[a] = log10_sum_log10_2(log10_res[a], post[gi] + 2f64.java_log10());
            } else {
                log10_res[a] = log10_sum_log10_2(log10_res[a], post[gi]);
                log10_res[b] = log10_sum_log10_2(log10_res[b], post[gi]);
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
    let post = log10_normalized_posteriors(gls, &log10_af, &gts);
    let span_del = alleles.iter().position(|a| a == SPAN_DEL);
    let log10_p_no_variant = match span_del {
        None => post[0],
        Some(s) => {
            let idx = [
                diploid_index(0, 0),
                diploid_index(0, s),
                diploid_index(s, s),
            ];
            let v: Vec<f64> = idx.iter().map(|&i| post[i]).collect();
            log10_sum_log10(&v).min(0.0)
        }
    };
    let mut log10_p_absent = vec![0.0f64; n];
    if n == 2 && span_del.is_none() {
        log10_p_absent[1] = log10_p_no_variant;
    } else {
        for (a, slot) in log10_p_absent.iter_mut().enumerate() {
            let v: Vec<f64> = gts
                .iter()
                .enumerate()
                .filter(|(_, &(x, y))| x != a && y != a)
                .map(|(gi, _)| post[gi])
                .collect();
            *slot = log10_sum_log10(&v).min(0.0);
        }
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

// --------------------------------------------------------------- reverse trim

/// `GATKVariantContextUtils.reverseTrimAlleles` (trimAlleles with trimForward=false).
pub(crate) fn reverse_trim_alleles(alleles: &[String]) -> Vec<String> {
    if alleles.len() <= 1 || alleles.iter().any(|a| a.len() == 1 && a != SPAN_DEL) {
        return alleles.to_vec();
    }
    let seqs: Vec<&[u8]> = alleles
        .iter()
        .filter(|a| a.as_str() != SPAN_DEL && a.as_str() != NON_REF)
        .map(|a| a.as_bytes())
        .collect();
    let mut end_trim = 0usize;
    loop {
        if seqs.iter().any(|s| s.len() <= end_trim) {
            break;
        }
        let c = seqs[0][seqs[0].len() - 1 - end_trim];
        if seqs.iter().all(|s| s[s.len() - 1 - end_trim] == c) {
            end_trim += 1;
        } else {
            break;
        }
    }
    let empty = seqs.iter().any(|s| s.len() == end_trim);
    let clip = if empty { end_trim - 1 } else { end_trim };
    alleles
        .iter()
        .map(|a| {
            if a == SPAN_DEL || a == NON_REF {
                a.clone()
            } else {
                a[..a.len() - clip].to_string()
            }
        })
        .collect()
}

// ------------------------------------------------------------------- the walk

/// Per-read annotation decision on the call's `readAlleleLikelihoods` (merged alleles):
/// `bestAllelesBreakingTies` + `isInformative`, classified against the call alleles.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GatkAnnotationDecision {
    pub read_index: usize,
    /// Best allele is the call's REF.
    pub is_ref: bool,
    /// Best allele is one of the call's ALTs.
    pub is_alt: bool,
    pub informative: bool,
}

/// Annotation evidence carried on [`GenotypedSiteCall`].
#[derive(Debug, Clone, Default)]
pub struct GatkCallAnnotationEvidence {
    pub decisions: Vec<GatkAnnotationDecision>,
    pub info_dp: i32,
    pub mq: Option<f64>,
    /// `RMSMappingQuality.annotateRawData` (`RAW_MQandDP`): sum of squared MQs and read count.
    pub mq_raw: (u64, u64),
    /// `StrandBiasBySample` (SB): ref fwd/rev, alt fwd/rev over informative reads.
    pub sb: [i32; 4],
    /// `Genotype.isCalled()`.
    pub is_called: bool,
    /// Physical phasing (`AssemblyBasedCallerUtils.phaseCalls`, reference-confidence mode).
    pub phase: Option<GatkPhase>,
}

/// `phaseVC` attributes of one call.
#[derive(Debug, Clone, PartialEq)]
pub struct GatkPhase {
    /// PID: `start_REF_ALT` of the group's first call.
    pub id: String,
    /// PGT: `"0|1"` or `"1|0"`.
    pub gt: &'static str,
    /// `PhaseGroup.getAltAlleleIndex()`.
    pub alt_allele_index: usize,
    /// PS: start of the group's first call.
    pub set: u64,
}

/// One emitted call before conversion to [`GenotypedSiteCall`].
#[derive(Debug, Clone)]
pub struct GatkCall {
    pub start_1based: u64,
    /// Output alleles after reverse trim (REF first).
    pub alleles: Vec<String>,
    /// Output alleles before reverse trim (annotation keys).
    pub untrimmed_alleles: Vec<String>,
    pub pl: Vec<i32>,
    pub gq: i32,
    pub gt: (usize, usize),
    pub log10_p_error: f64,
    pub ad: Vec<i32>,
    /// MLE allele counts of the output ALTs.
    pub mle_ac: Vec<i32>,
    /// Annotation decisions for FS/SOR/RankSums.
    pub decisions: Vec<GatkAnnotationDecision>,
    /// `Coverage` (INFO DP): retained reads + overlapping filtered reads.
    pub info_dp: i32,
    /// `RMSMappingQuality` over the same evidence (MQ 255 excluded); `None` without reads.
    pub mq: Option<f64>,
    pub mq_raw: (u64, u64),
    pub sb: [i32; 4],
    /// `Genotype.isCalled()` (informative likelihoods: GT assigned from the PLs).
    pub is_called: bool,
    pub phase: Option<GatkPhase>,
    /// Read × haplotype likelihoods of the reads kept by `retainEvidence` (the emit path
    /// marginalizes these itself for annotations).
    pub retained_likelihoods: Vec<RegionReadLikelihood>,
}

/// Inputs of `assignGenotypeLikelihoods` for one region.
pub struct GatkGenotypingInput<'a> {
    pub likelihoods: &'a [RegionReadLikelihood],
    pub reads: &'a [SharedBamRecord],
    pub haplotypes: &'a [Haplotype],
    /// `assemblyResult.getFullReferenceWithPadding()` and its 1-based start.
    pub full_reference: &'a [u8],
    pub full_reference_pad_1based: u64,
    /// `regionForGenotyping.getSpan()`.
    pub active_start_1based: u64,
    pub active_end_1based: u64,
    pub contig: &'a str,
    pub max_mnp_distance: usize,
    pub config: &'a HcGenotypingConfig,
    /// `emitReferenceConfidence` (GVCF): `<NON_REF>` joins every call, all alleles are kept
    /// (`forceKeepAllele`), and `standardConfidenceForCalling` is -0.0.
    pub emit_reference_confidence: bool,
    /// Per read index: passed `filterNonPassingReads` (genotyping evidence). Empty means all.
    pub passing: &'a [bool],
}

/// `GenotypeLikelihoodCalculator.getReadRawReadLikelihoodsByGenotypeIndex` for ploidy 2:
/// per read `log10(2) + L(a)` for a homozygote and `approximateLog10SumLog10(L(a), L(b))` for a
/// heterozygote, summed over reads in order, minus `reads * log10(2)`.
fn diploid_genotype_log10_likelihoods(
    rows: &[(usize, Vec<f64>)],
    gts: &[(usize, usize)],
) -> Vec<f64> {
    let log10_2 = 2f64.java_log10();
    let mut gl = vec![0.0f64; gts.len()];
    for (_, row) in rows {
        for (gi, &(a, b)) in gts.iter().enumerate() {
            gl[gi] += if a == b {
                row[a] + log10_2
            } else {
                crate::activity_scoring::approximate_log10_sum_log10_pair(row[a], row[b])
            };
        }
    }
    let denom = rows.len() as f64 * log10_2;
    for g in &mut gl {
        *g -= denom;
    }
    gl
}

pub fn assign_genotype_likelihoods_gatk(input: &GatkGenotypingInput<'_>) -> Vec<GatkCall> {
    let n_haps = input.haplotypes.len();
    let per_hap = build_per_haplotype_variation_events(
        input.haplotypes,
        input.full_reference,
        input.full_reference_pad_1based,
        input.max_mnp_distance,
        input.contig,
    );
    let hap_events: Vec<&[VariationEvent]> = (0..n_haps).map(|h| per_hap.events_for(h)).collect();

    // Dense read × haplotype matrix (reads in matrix order).
    let n_reads = input
        .likelihoods
        .iter()
        .map(|l| l.read_index.get() + 1)
        .max()
        .unwrap_or(0);
    let mut matrix = vec![f64::NEG_INFINITY; n_reads * n_haps];
    // Reads without any cell were removed from the evidence (e.g. poorly modeled reads);
    // GATK's AlleleLikelihoods no longer contains them.
    let mut in_matrix = vec![false; n_reads];
    for l in input.likelihoods {
        let (r, h) = (l.read_index.get(), l.haplotype_index.get());
        if h < n_haps {
            matrix[r * n_haps + h] = l.log10_likelihood;
            in_matrix[r] = true;
        }
    }

    // Only haplotypes of the likelihood matrix take part (GATK genotypes
    // `readLikelihoods.alleles()`); haplotypes appended after PairHMM have no cells.
    let mut hap_scored = vec![false; n_haps];
    for l in input.likelihoods {
        if l.haplotype_index.get() < n_haps {
            hap_scored[l.haplotype_index.get()] = true;
        }
    }
    let hap_events: Vec<&[VariationEvent]> = hap_events
        .iter()
        .enumerate()
        .filter(|(h, _)| hap_scored[*h])
        .map(|(_, e)| *e)
        .collect();
    let hap_ids: Vec<usize> = (0..n_haps).filter(|h| hap_scored[*h]).collect();
    let mut start_positions: Vec<u64> = hap_events
        .iter()
        .flat_map(|ev| ev.iter().map(|v| v.start_1based.get()))
        .collect();
    start_positions.sort_unstable();
    start_positions.dedup();
    let margin = input.config.informative_read_overlap_margin.max(0) as u64;
    // `GenotypeCalculationArgumentCollection.DEFAULT_STANDARD_CONFIDENCE_FOR_CALLING`.
    let stand_call_conf = crate::genotype_gvcfs::DEFAULT_STAND_CALL_CONF;
    let mut calls = Vec::new();
    let erc = input.emit_reference_confidence;
    // `calledHaplotypes` (indices into `hap_events`).
    let mut called_haplotypes = std::collections::BTreeSet::new();
    for &loc in &start_positions {
        if loc < input.active_start_1based || loc > input.active_end_1based {
            continue;
        }
        let ref_off = (loc - input.full_reference_pad_1based) as usize;
        let Some(&ref_base) = input.full_reference.get(ref_off) else {
            continue;
        };
        let Some(merged) = merged_vc_at(&hap_events, loc, ref_base) else {
            continue;
        };
        let mapper = allele_mapper(&merged, &hap_events, loc);
        if merged.alleles.len() > MAX_ALLELES_DIPLOID_1024 {
            // `removeAltAllelesIfTooManyGenotypes` (needs haplotype scores): not reached at
            // default settings in practice; skip rather than guess.
            continue;
        }
        let vc_end = loc + merged.ref_allele().len() as u64 - 1;
        let ov_start = loc.saturating_sub(margin).max(1);
        let ov_end = vc_end + margin;

        // marginalize + retainEvidence
        let mut rows: Vec<(usize, Vec<f64>)> = Vec::new();
        for r in 0..n_reads {
            if !in_matrix[r] {
                continue;
            }
            let Some(rec) = input.reads.get(r) else {
                continue;
            };
            let rs = (rec.pos() + 1).max(1) as u64;
            let re = (crate::read_unclip::alignment_end_1based(rec).max(1)) as u64;
            if !(ov_start <= re && rs <= ov_end) {
                continue;
            }
            let row: Vec<f64> = mapper
                .iter()
                .map(|haps| {
                    haps.iter()
                        .map(|&h| matrix[r * n_haps + hap_ids[h]])
                        .fold(f64::NEG_INFINITY, f64::max)
                })
                .collect();
            rows.push((r, row));
        }
        // Reads removed by `filterNonPassingReads` are not genotyping evidence: Java adds them
        // to the annotation likelihoods afterwards (`addEvidence(filtered, 0)`, appended).
        let (mut rows, mut filtered_rows): (Vec<_>, Vec<_>) = rows
            .into_iter()
            .partition(|(r, _)| input.passing.get(*r).copied().unwrap_or(true));

        if crate::genotyper_debug::enabled() {
            let dbg: Vec<(&[u8], &[f64])> = rows
                .iter()
                .map(|(r, row)| (input.reads[*r].qname(), row.as_slice()))
                .collect();
            crate::genotyper_debug::event(input.contig, loc, &merged.alleles, &mapper, &dbg);
        }
        let mut merged_alleles = merged.alleles.clone();
        if erc {
            // `addNonRefSymbolicAllele` + `readAlleleLikelihoods.addNonReferenceAllele`.
            for (_, row) in rows.iter_mut() {
                let v = non_ref_likelihood(row);
                row.push(v);
            }
            for (_, row) in filtered_rows.iter_mut() {
                row.push(0.0);
            }
            merged_alleles.push(NON_REF.to_string());
        }
        let n_alleles = merged_alleles.len();

        // calculateGLsForThisEvent
        let gts = diploid_genotypes(n_alleles);
        let gl = diploid_genotype_log10_likelihoods(&rows, &gts);
        let pls = gls_to_pls(&gl);
        // Genotypes carry PLs only: every later step reads -PL/10.
        let pl_gls: Vec<f64> = pls.iter().map(|&p| p as f64 / -10.0).collect();

        // calculateGenotypes: `maxAltAlleles < vc.getAlternateAlleles().size()` (NON_REF counts)
        // reduces the VC to the most likely alleles before the AF calculation.
        let af_keep: Vec<usize> = if n_alleles - 1 > MAX_ALTERNATE_ALLELES {
            calculate_most_likely_alleles(&pl_gls, &merged_alleles, MAX_ALTERNATE_ALLELES)
        } else {
            (0..n_alleles).collect()
        };
        let af_gls: Vec<f64> = if af_keep.len() == n_alleles {
            pl_gls.clone()
        } else {
            // `subsetAlleles`: subsetted, rescaled likelihoods stored as PLs (`gb.PL(double[])`).
            let kept_gts = diploid_genotypes(af_keep.len());
            let mut sub: Vec<f64> = kept_gts
                .iter()
                .map(|&(a, b)| pl_gls[diploid_index(af_keep[a], af_keep[b])])
                .collect();
            let mx = sub.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            for v in &mut sub {
                *v -= mx;
            }
            gls_to_pls(&sub).iter().map(|&p| p as f64 / -10.0).collect()
        };
        let af_alleles: Vec<String> = af_keep.iter().map(|&i| merged_alleles[i].clone()).collect();
        let af_reduced = af_calculate(&af_gls, &af_alleles);
        // Back to merged-allele indices; alleles dropped by the reduction are not genotyped.
        let mut af = AfResult {
            log10_p_no_variant: af_reduced.log10_p_no_variant,
            mle_counts: vec![0; n_alleles],
            log10_p_absent: vec![0.0; n_alleles],
        };
        for (k, &a) in af_keep.iter().enumerate() {
            af.mle_counts[a] = af_reduced.mle_counts[k];
            af.log10_p_absent[a] = af_reduced.log10_p_absent[k];
        }
        // Only a `*` allele reads the answer.
        let covered_by_del = upstream_covered(
            input.contig,
            loc,
            merged_alleles.iter().any(|a| a == SPAN_DEL),
        );
        // GVCF: `standardConfidenceForCalling = -0.0`.
        let stand_call_conf = if erc { -0.0 } else { stand_call_conf };
        let threshold = -stand_call_conf / 10.0; // QualityUtils.qualToErrorProbLog10
        let mut out_alts: Vec<usize> = Vec::new();
        let mut monomorphic = true;
        // `afCalculationResult.getAllelesUsedInGenotyping()`.
        for &a in &af_keep[1..] {
            let plausible = af.log10_p_absent[a] + AF_EPSILON < threshold;
            let spurious = merged_alleles[a] == SPAN_DEL && !covered_by_del;
            monomorphic &= !(plausible && !spurious);
            // `forceKeepAllele` is true for every allele in reference-confidence mode.
            if (plausible || erc) && !spurious {
                out_alts.push(a);
            }
        }
        let log10_conf = if !monomorphic {
            af.log10_p_no_variant + 0.0
        } else {
            log10_one_minus_pow10(af.log10_p_no_variant) + 0.0
        };
        let phred = -10.0 * log10_conf + 0.0;
        // `!passesEmitThreshold && noAllelesOrFirstAlleleIsNotNonRef`.
        let passes_emit = !monomorphic && phred >= stand_call_conf;
        let first_alt_is_non_ref = out_alts
            .first()
            .is_some_and(|&a| merged_alleles[a] == NON_REF);
        if !passes_emit && !first_alt_is_non_ref {
            continue;
        }
        if out_alts.len() == 1 && merged_alleles[out_alts[0]] == SPAN_DEL {
            continue;
        }
        let mut out_idx = vec![0usize];
        out_idx.extend(&out_alts);
        let out_alleles: Vec<String> = out_idx.iter().map(|&i| merged_alleles[i].clone()).collect();

        // recordDeletions
        {
            let ref_len = merged.ref_allele().len();
            // Symbolic `<NON_REF>` has length 0, so Java records it as a deletion too.
            upstream_record(
                input.contig,
                loc,
                out_alleles
                    .iter()
                    .filter(|a| ref_len > allele_length(a))
                    .map(|a| loc + (ref_len - allele_length(a)) as u64),
            );
        }

        // subsetAlleles + makeGenotypeCall (USE_PLS_TO_ASSIGN)
        let out_gts = diploid_genotypes(out_idx.len());
        let mut sub: Vec<f64> = out_gts
            .iter()
            .map(|&(a, b)| pl_gls[diploid_index(out_idx[a], out_idx[b])])
            .collect();
        let mx = sub.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        for v in &mut sub {
            *v -= mx;
        }
        let informative = sub.iter().sum::<f64>() < SUM_GL_THRESH_NOCALL;
        let (gt, gq) = if informative {
            let best = max_element_index(&sub);
            let gq_log10 = gq_log10_from_likelihoods(best, &sub);
            (out_gts[best], (gq_log10 * -10.0).round() as i32)
        } else {
            ((0, 0), -1)
        };
        let sub_pls = gls_to_pls(&sub);

        // `prepareReadAlleleLikelihoodsForAnnotation`: when the call kept fewer alleles than the
        // likelihoods hold, `<NON_REF>` is recomputed over the call's alleles only. The filtered
        // reads are added after this, with zero likelihoods.
        if erc && out_idx.len() != n_alleles {
            let non_ref = n_alleles - 1;
            let consider: Vec<bool> = (0..n_alleles).map(|i| out_idx.contains(&i)).collect();
            for (_, row) in rows.iter_mut() {
                row[non_ref] = non_ref_likelihood_considering(row, non_ref, &consider);
            }
        }

        // Annotation evidence: genotyping reads, then the filtered reads with zero likelihoods.
        let annotation_rows: Vec<(usize, Vec<f64>)> = rows
            .iter()
            .cloned()
            .chain(filtered_rows.iter().cloned())
            .collect();

        // AD (`DepthPerAlleleBySample`): informative best allele among the output alleles.
        let mut ad = vec![0i32; out_idx.len()];
        let mut retained_likelihoods = Vec::with_capacity(annotation_rows.len() * n_haps);
        for (r, row) in &annotation_rows {
            let vals: Vec<f64> = out_idx.iter().map(|&i| row[i]).collect();
            let best = max_element_index(&vals);
            let second = vals
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != best)
                .map(|(_, &v)| v)
                .fold(f64::NEG_INFINITY, f64::max);
            if vals[best] - second > LOG10_INFORMATIVE_THRESHOLD {
                ad[best] += 1;
            }
            for h in 0..n_haps {
                let v = matrix[r * n_haps + h];
                if v != f64::NEG_INFINITY {
                    retained_likelihoods.push(RegionReadLikelihood {
                        read_index: ReadIndex::new(*r),
                        haplotype_index: HaplotypeIndex::new(h),
                        log10_likelihood: v,
                    });
                }
            }
        }

        // Annotation likelihoods (`prepareReadAlleleLikelihoodsForAnnotation`): the genotyping
        // matrix over all merged alleles plus the reads removed by `filterNonPassingReads` with
        // zero likelihoods (`addEvidence(filtered, 0)`), so those count for Coverage / MQ and are
        // uninformative for everything else.
        let mut decisions = Vec::with_capacity(annotation_rows.len());
        let mut mq_sum: u64 = 0;
        let mut mq_n: u64 = 0;
        let mut sb = [0i32; 4];
        for (r, row) in &annotation_rows {
            let best = max_element_index(row);
            let second = row
                .iter()
                .enumerate()
                .filter(|(i, _)| *i != best)
                .map(|(_, &v)| v)
                .fold(f64::NEG_INFINITY, f64::max);
            let decision = GatkAnnotationDecision {
                read_index: *r,
                is_ref: best == 0,
                is_alt: best != 0 && out_alts.contains(&best),
                informative: row[best] - second > LOG10_INFORMATIVE_THRESHOLD,
            };
            if decision.informative && (decision.is_ref || decision.is_alt) {
                let offset = if decision.is_ref { 0 } else { 2 };
                let reverse = usize::from(input.reads[*r].is_reverse());
                sb[offset + reverse] += 1;
            }
            decisions.push(decision);
            let mq = input.reads[*r].mapq();
            if mq != 255 {
                mq_sum += u64::from(mq) * u64::from(mq);
                mq_n += 1;
            }
        }
        let info_dp = annotation_rows.len() as i32;
        let mq = (mq_n > 0).then(|| (mq_sum as f64 / mq_n as f64).sqrt());

        let alleles = if out_alleles.len() == n_alleles {
            out_alleles.clone()
        } else {
            reverse_trim_alleles(&out_alleles)
        };
        if crate::ad_read_dump::enabled() {
            dump_ad_reads(input, loc, &alleles, &out_idx, &annotation_rows);
        }
        calls.push(GatkCall {
            start_1based: loc,
            alleles,
            untrimmed_alleles: out_alleles,
            pl: sub_pls,
            gq,
            gt,
            log10_p_error: log10_conf,
            ad,
            mle_ac: out_alts.iter().map(|&a| af.mle_counts[a]).collect(),
            decisions,
            info_dp,
            mq,
            mq_raw: (mq_sum, mq_n),
            sb,
            is_called: informative,
            phase: None,
            retained_likelihoods,
        });
        if erc {
            // `call.getAlleles().stream().map(alleleMapper::get)`: the untrimmed call (trimming
            // happens in `makeAnnotatedCall`) looked up among the merged alleles; `<NON_REF>` has
            // no haplotypes.
            let call = calls.last().expect("call just pushed");
            for (i, a) in call.untrimmed_alleles.iter().enumerate() {
                let idx = if i == 0 {
                    (merged.alleles[0] == *a).then_some(0)
                } else {
                    merged.alleles[1..]
                        .iter()
                        .position(|x| x == a)
                        .map(|j| j + 1)
                };
                if let Some(idx) = idx {
                    called_haplotypes.extend(mapper[idx].iter().copied());
                }
            }
        }
    }
    if input.emit_reference_confidence {
        phase_calls(&mut calls, &called_haplotypes, &hap_events);
    }
    calls
}

fn is_site_specific_alt(a: &str) -> bool {
    a != NON_REF && a != SPAN_DEL
}

/// `AssemblyBasedCallerUtils.phaseCalls`: `constructHaplotypeMapping`,
/// `constructPhaseSetMapping`, `constructPhaseGroups`.
fn phase_calls(
    calls: &mut [GatkCall],
    called_haplotypes: &std::collections::BTreeSet<usize>,
    hap_events: &[&[VariationEvent]],
) {
    // constructHaplotypeMapping
    let haps_with: Vec<std::collections::BTreeSet<usize>> = calls
        .iter()
        .map(|c| {
            let alts: Vec<&String> = c.alleles[1..]
                .iter()
                .filter(|a| is_site_specific_alt(a))
                .collect();
            if alts.len() != 1 {
                return std::collections::BTreeSet::new();
            }
            let alt = alts[0];
            called_haplotypes
                .iter()
                .copied()
                .filter(|&h| {
                    hap_events[h]
                        .iter()
                        .any(|e| e.start_1based.get() == c.start_1based && e.alt_allele == *alt)
                })
                .collect()
        })
        .collect();
    // constructPhaseSetMapping
    let total: usize = haps_with
        .iter()
        .flatten()
        .collect::<std::collections::BTreeSet<_>>()
        .len();
    #[derive(Clone, Copy, PartialEq)]
    enum Pg {
        P01,
        P10,
    }
    let n = calls.len();
    let mut mapping: Vec<Option<(usize, Pg)>> = vec![None; n];
    let mut unique = 0usize;
    'outer: for i in 0..n.saturating_sub(1) {
        let with_call = &haps_with[i];
        if with_call.is_empty() {
            continue;
        }
        let call_on_all = with_call.len() == total;
        let mut available = with_call.clone();
        for j in i + 1..n {
            let with_comp = &haps_with[j];
            if with_comp.is_empty() {
                continue;
            }
            let comp_on_all = with_comp.len() == total;
            if (with_call.len() == with_comp.len() && with_comp.is_subset(with_call))
                || (call_on_all && with_comp.is_subset(&available))
                || comp_on_all
            {
                if mapping[i].is_none() {
                    if mapping[j].is_some() {
                        mapping.iter_mut().for_each(|m| *m = None);
                        break 'outer;
                    }
                    mapping[i] = Some((unique, Pg::P01));
                    mapping[j] = Some((unique, Pg::P01));
                    available.retain(|h| with_comp.contains(h));
                    unique += 1;
                } else if mapping[j].is_none() {
                    mapping[j] = mapping[i];
                }
            } else if with_call.len() + with_comp.len() == total && with_call.is_disjoint(with_comp)
            {
                if mapping[i].is_none() {
                    if mapping[j].is_some() {
                        mapping.iter_mut().for_each(|m| *m = None);
                        break 'outer;
                    }
                    mapping[i] = Some((unique, Pg::P01));
                    mapping[j] = Some((unique, Pg::P10));
                    unique += 1;
                } else if mapping[j].is_none() {
                    let (id, pg) = mapping[i].expect("mapped");
                    mapping[j] = Some((id, if pg == Pg::P01 { Pg::P10 } else { Pg::P01 }));
                }
            }
        }
    }
    // constructPhaseGroups (`uniqueCounterEndValue` = number of distinct group ids)
    let mut ids: Vec<usize> = mapping.iter().flatten().map(|&(id, _)| id).collect();
    ids.sort_unstable();
    ids.dedup();
    for count in 0..ids.len() {
        let members: Vec<usize> = (0..n)
            .filter(|&k| mapping[k].is_some_and(|(id, _)| id == count))
            .collect();
        let Some(&first) = members.first() else {
            continue;
        };
        let lead = &calls[first];
        let id = format!(
            "{}_{}_{}",
            lead.start_1based, lead.alleles[0], lead.alleles[1]
        );
        let set = lead.start_1based;
        for k in members {
            let (_, pg) = mapping[k].expect("member");
            calls[k].phase = Some(GatkPhase {
                id: id.clone(),
                gt: if pg == Pg::P01 { "0|1" } else { "1|0" },
                alt_allele_index: if pg == Pg::P01 { 1 } else { 0 },
                set,
            });
        }
    }
}

/// Convert to the call type the emit path consumes (REF + first ALT on `event`, rest in
/// `extra_alt_alleles`; PL/AD over all output alleles).
pub fn to_genotyped_site_calls(contig: &str, calls: Vec<GatkCall>) -> Vec<GenotypedSiteCall> {
    calls
        .into_iter()
        .map(|c| {
            let ref_allele = c.alleles[0].clone();
            let start = GenomePosition::new_1based(c.start_1based);
            let end = GenomePosition::new_1based(c.start_1based + ref_allele.len() as u64 - 1);
            let event = VariationEvent {
                contig: contig.to_string(),
                start_1based: start,
                end_1based: end,
                ref_allele,
                alt_allele: c.alleles[1].clone(),
            };
            let dp: i32 = c.ad.iter().sum();
            let format =
                GenotypeFormatFields::from_wire(c.pl.clone(), c.gq.max(0), c.ad.clone(), dp);
            let genotype = RegionGenotypeResult {
                aggregation: HaplotypeLikelihoodAggregation {
                    haplotype_log10_sums: Vec::new(),
                    read_count: dp as usize,
                },
                best_haplotype_index: 0,
                ref_haplotype_index: 0,
                alt_haplotype_index: 0,
                genotype_log10_likelihoods: c.pl.iter().map(|&p| p as f64 / -10.0).collect(),
                format,
            };
            let mut call = GenotypedSiteCall::new(event, genotype);
            call.extra_alt_alleles = c.alleles[2..].to_vec();
            call.qual_log10_p_error = Some(c.log10_p_error);
            call.mle_ac = c.mle_ac;
            call.gatk_annotation = Some(GatkCallAnnotationEvidence {
                decisions: c.decisions,
                info_dp: c.info_dp,
                mq: c.mq,
                mq_raw: c.mq_raw,
                sb: c.sb,
                is_called: c.is_called,
                phase: c.phase,
            });
            call.annotation_likelihoods = c.retained_likelihoods;
            if c.alleles != c.untrimmed_alleles {
                call.annotation_output_alleles = Some((
                    c.untrimmed_alleles[0].clone(),
                    c.untrimmed_alleles[1..].to_vec(),
                ));
            }
            call
        })
        .collect()
}

#[cfg(test)]
mod tests {
    #[test]
    fn most_likely_alleles_keeps_best_genotype_alts_in_original_order() {
        // 8 alts; the best genotype is 3/5, so alleles 3 and 5 get the GL difference and win;
        // the rest tie at 0 and keep their original order (stable sort), filling up to 6.
        let alleles: Vec<String> = (0..9).map(|i| format!("A{i}")).collect();
        let gts = diploid_genotypes(9);
        let mut gls = vec![-50.0f64; gts.len()];
        gls[0] = -30.0;
        gls[diploid_index(3, 5)] = 0.0;
        let keep = calculate_most_likely_alleles(&gls, &alleles, 6);
        assert_eq!(keep, vec![0, 1, 2, 3, 4, 5, 6]);
        let mut gls2 = gls.clone();
        gls2[diploid_index(3, 5)] = -50.0;
        gls2[diploid_index(7, 8)] = 0.0;
        assert_eq!(
            calculate_most_likely_alleles(&gls2, &alleles, 6),
            vec![0, 1, 2, 3, 4, 7, 8]
        );
        // NON_REF is kept and not counted as a proper alt.
        let mut with_nr = alleles[..7].to_vec();
        with_nr.push(NON_REF.to_string());
        let gls3 = vec![0.0f64; diploid_genotypes(8).len()];
        assert_eq!(
            calculate_most_likely_alleles(&gls3, &with_nr, 6),
            (0..8).collect::<Vec<_>>()
        );
    }

    use super::*;

    #[test]
    fn genotype_order_matches_gatk() {
        assert_eq!(
            diploid_genotypes(3),
            vec![(0, 0), (0, 1), (1, 1), (0, 2), (1, 2), (2, 2)]
        );
        assert_eq!(diploid_index(2, 1), 4);
    }

    #[test]
    fn reverse_trim_keeps_one_base() {
        let a = |v: &[&str]| v.iter().map(|s| s.to_string()).collect::<Vec<_>>();
        assert_eq!(reverse_trim_alleles(&a(&["TAA", "TA"])), a(&["TA", "T"]));
        assert_eq!(
            reverse_trim_alleles(&a(&["TAAG", "TAG", "TG"])),
            a(&["TAA", "TA", "T"])
        );
        assert_eq!(reverse_trim_alleles(&a(&["T", "C"])), a(&["T", "C"]));
    }

    #[test]
    fn biallelic_het_qual_is_finite_and_large() {
        // Strong het: PL 300,0,300.
        let gls = [-30.0, 0.0, -30.0];
        let r = af_calculate(&gls, &["A".into(), "C".into()]);
        assert!(r.log10_p_no_variant < -20.0);
        assert_eq!(r.log10_p_absent[1], r.log10_p_no_variant);
    }
}

/// `GATK_RS_AD_READ_DUMP`: the reads of this call's AD computation (observe only).
fn dump_ad_reads(
    input: &GatkGenotypingInput<'_>,
    loc: u64,
    alleles: &[String],
    out_idx: &[usize],
    rows: &[(usize, Vec<f64>)],
) {
    let site = format!(
        "{}:{}:{}:{}",
        input.contig,
        loc,
        alleles[0],
        alleles[1..].join(",")
    );
    let mut reads = Vec::with_capacity(rows.len());
    for (r, row) in rows {
        let Some(rec) = input.reads.get(*r) else {
            continue;
        };
        reads.push(crate::ad_read_dump::DumpRead {
            qname: std::str::from_utf8(rec.qname()).unwrap_or("?"),
            lls: out_idx.iter().map(|&i| row[i]).collect(),
            start_1based: (rec.pos() + 1).max(1) as u64,
            end_1based: crate::read_unclip::alignment_end_1based(rec).max(1) as u64,
            cigar: rec.cigar().to_string(),
        });
    }
    crate::ad_read_dump::record(
        &site,
        "assignGenotypeLikelihoods",
        &reads,
        LOG10_INFORMATIVE_THRESHOLD,
    );
    // Every read of the region's matrix, so the comparison can tell "not evaluated" from
    // "evaluated but not retained at this site".
    let all: Vec<_> = input
        .reads
        .iter()
        .map(|rec| crate::ad_read_dump::DumpRead {
            qname: std::str::from_utf8(rec.qname()).unwrap_or("?"),
            lls: Vec::new(),
            start_1based: (rec.pos() + 1).max(1) as u64,
            end_1based: crate::read_unclip::alignment_end_1based(rec).max(1) as u64,
            cigar: rec.cigar().to_string(),
        })
        .collect();
    crate::ad_read_dump::record(
        &format!("{}:{}:REGION:", input.contig, loc),
        "region",
        &all,
        0.0,
    );
}

#[cfg(test)]
mod phase_tests {
    use super::*;

    fn call(start: u64, alt: &str) -> GatkCall {
        GatkCall {
            start_1based: start,
            alleles: vec!["A".into(), alt.into(), NON_REF.into()],
            untrimmed_alleles: vec!["A".into(), alt.into(), NON_REF.into()],
            pl: vec![],
            gq: 0,
            gt: (0, 1),
            log10_p_error: 0.0,
            ad: vec![],
            mle_ac: vec![],
            decisions: vec![],
            info_dp: 0,
            mq: None,
            mq_raw: (0, 0),
            sb: [0; 4],
            is_called: true,
            phase: None,
            retained_likelihoods: vec![],
        }
    }

    fn ev(start: u64, alt: &str) -> VariationEvent {
        VariationEvent {
            contig: "c".into(),
            start_1based: GenomePosition::new_1based(start),
            end_1based: GenomePosition::new_1based(start),
            ref_allele: "A".into(),
            alt_allele: alt.into(),
        }
    }

    #[test]
    fn cis_and_trans_pairs_get_one_phase_group() {
        // hap 0: ref; hap 1: SNPs at 10 and 20 (cis); hap 2: SNP at 30 (trans to both).
        let h0: Vec<VariationEvent> = vec![];
        let h1 = vec![ev(10, "G"), ev(20, "T")];
        let h2 = vec![ev(30, "C")];
        let hap_events: Vec<&[VariationEvent]> = vec![&h0, &h1, &h2];
        let mut calls = vec![call(10, "G"), call(20, "T"), call(30, "C")];
        let called: std::collections::BTreeSet<usize> = [0, 1, 2].into_iter().collect();
        phase_calls(&mut calls, &called, &hap_events);
        let p: Vec<_> = calls.iter().map(|c| c.phase.clone().unwrap()).collect();
        assert_eq!(p[0].id, "10_A_G");
        assert_eq!((p[0].gt, p[1].gt, p[2].gt), ("0|1", "0|1", "1|0"));
        assert!(p.iter().all(|x| x.set == 10));
    }

    #[test]
    fn heterozygote_gl_uses_the_jacobian_table_like_java() {
        let rows = vec![
            (0usize, vec![-1.23456_f64, -1.0]),
            (1usize, vec![-0.5, -3.1]),
        ];
        let gts = super::diploid_genotypes(2);
        let gl = super::diploid_genotype_log10_likelihoods(&rows, &gts);
        let l2 = 2f64.java_log10();
        let het = crate::activity_scoring::approximate_log10_sum_log10_pair(-1.23456, -1.0)
            + crate::activity_scoring::approximate_log10_sum_log10_pair(-0.5, -3.1)
            - 2.0 * l2;
        let het_index = gts.iter().position(|&(a, b)| a != b).unwrap();
        assert_eq!(gl[het_index], het);
        let exact = super::log10_sum_log10(&[-1.23456, -1.0])
            + super::log10_sum_log10(&[-0.5, -3.1])
            - 2.0 * l2;
        assert_ne!(
            gl[het_index], exact,
            "Java does not use the exact log-sum here"
        );
        assert_eq!(gl[0], (-1.23456 + l2) + (-0.5 + l2) - 2.0 * l2);
    }

    #[test]
    fn call_on_all_alt_haplotypes_narrows_then_trans_partner_joins() {
        // 10 on both alt haplotypes, 20 on the first, 30 on the second. (10, 20) start
        // group 0 as 0|1 and narrow 10's set to the first haplotype; (20, 30) are apart on
        // all alt haplotypes, so 30 joins group 0 as 1|0.
        let h1 = vec![ev(10, "G"), ev(20, "T")];
        let h2 = vec![ev(10, "G"), ev(30, "C")];
        let hap_events: Vec<&[VariationEvent]> = vec![&h1, &h2];
        let mut calls = vec![call(10, "G"), call(20, "T"), call(30, "C")];
        let called: std::collections::BTreeSet<usize> = [0, 1].into_iter().collect();
        phase_calls(&mut calls, &called, &hap_events);
        let gts: Vec<_> = calls
            .iter()
            .map(|c| c.phase.as_ref().map(|p| p.gt))
            .collect();
        assert_eq!(gts, vec![Some("0|1"), Some("0|1"), Some("1|0")]);
    }
}

#[cfg(test)]
mod non_ref_after_call_tests {
    use super::*;

    #[test]
    fn non_ref_is_recomputed_over_the_call_alleles() {
        // HG001 21:10700782 (gVCF): alleles C, *, T, <NON_REF>; the call keeps C, T, <NON_REF>.
        let mut row = vec![
            -2.3154563903808594,
            -2.3384552001953125,
            -2.6160202026367188,
        ];
        row.push(non_ref_likelihood(&row));
        assert!(
            (row[3] - -2.4772377014160156).abs() < 1e-12,
            "median over * and T"
        );
        let consider = [true, false, true, true];
        let v = non_ref_likelihood_considering(&row, 3, &consider);
        assert_eq!(v, -2.6160202026367188, "Java: only T is considered");
    }
}
