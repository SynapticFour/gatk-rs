//! GATK 4.4 `RecalDatum`: observation and mismatch counts for one covariate key, with the
//! Bayesian empirical quality computed on demand.

use crate::java_math::JavaLog10 as _;
/// `SAMUtils.MAX_PHRED_SCORE`.
pub const MAX_RECALIBRATED_Q_SCORE: u8 = 93;
/// `QualityUtils.MAX_REASONABLE_Q_SCORE`.
pub const MAX_REASONABLE_Q_SCORE: usize = 60;
/// `RecalDatum.MAX_GATK_USABLE_Q_SCORE`.
const MAX_GATK_USABLE_Q_SCORE: usize = 40;
const UNINITIALIZED: f64 = -1.0;
/// Mismatches are stored scaled, as in Java (`numMismatches * MULTIPLIER`).
const MULTIPLIER: f64 = 100000.0;
const SMOOTHING_CONSTANT: i64 = 1;
/// `RecalDatum.MAX_NUMBER_OF_OBSERVATIONS`.
const MAX_NUMBER_OF_OBSERVATIONS: i64 = i32::MAX as i64 - 1;

/// `QualityUtils.qualToErrorProb(double)`.
pub fn qual_to_error_prob(qual: f64) -> f64 {
    10f64.powf(qual / -10.0)
}

#[derive(Debug, Clone, PartialEq)]
pub struct RecalDatum {
    estimated_q_reported: f64,
    empirical_quality: f64,
    num_observations: i64,
    num_mismatches_scaled: f64,
}

impl RecalDatum {
    pub fn new(num_observations: i64, num_mismatches: f64, reported_quality: u8) -> Self {
        Self {
            estimated_q_reported: f64::from(reported_quality),
            empirical_quality: UNINITIALIZED,
            num_observations,
            num_mismatches_scaled: num_mismatches * MULTIPLIER,
        }
    }

    /// A datum as `RecalibrationReport.getRecalDatum` reads it back from a table row: counts
    /// and the estimated reported quality only. The table's empirical quality is ignored on
    /// purpose; ApplyBQSR recomputes it under the hierarchical conditional prior.
    pub fn from_report(
        num_observations: i64,
        num_mismatches: f64,
        estimated_q_reported: f64,
    ) -> Self {
        Self {
            estimated_q_reported,
            empirical_quality: UNINITIALIZED,
            num_observations,
            num_mismatches_scaled: num_mismatches * MULTIPLIER,
        }
    }

    /// `combine`: pools another datum; the reported quality becomes the one that predicts the
    /// pooled expected errors.
    pub fn combine(&mut self, other: &RecalDatum) {
        let sum_errors = self.calc_expected_errors() + other.calc_expected_errors();
        self.increment(other.num_observations, other.num_mismatches());
        self.estimated_q_reported =
            -10.0 * (sum_errors / self.num_observations as f64).java_log10();
        self.empirical_quality = UNINITIALIZED;
    }

    fn calc_expected_errors(&self) -> f64 {
        self.num_observations as f64 * qual_to_error_prob(self.estimated_q_reported)
    }

    pub fn increment(&mut self, observations: i64, mismatches: f64) {
        self.num_observations += observations;
        self.num_mismatches_scaled += mismatches * MULTIPLIER;
        self.empirical_quality = UNINITIALIZED;
    }

    pub fn num_observations(&self) -> i64 {
        self.num_observations
    }

    pub fn num_mismatches(&self) -> f64 {
        self.num_mismatches_scaled / MULTIPLIER
    }

    pub fn set_num_mismatches(&mut self, v: f64) {
        self.num_mismatches_scaled = v * MULTIPLIER;
        self.empirical_quality = UNINITIALIZED;
    }

    pub fn estimated_q_reported(&self) -> f64 {
        self.estimated_q_reported
    }

    pub fn set_estimated_q_reported(&mut self, v: f64) {
        self.estimated_q_reported = v;
        self.empirical_quality = UNINITIALIZED;
    }

    pub fn set_empirical_quality(&mut self, v: f64) {
        self.empirical_quality = v;
    }

    /// `getEmpiricalQuality()`: prior = the estimated reported quality.
    pub fn empirical_quality(&mut self) -> f64 {
        let prior = self.estimated_q_reported;
        self.empirical_quality_with_prior(prior)
    }

    /// `getEmpiricalQuality(conditionalPrior)`. Once computed (or read from a report) the value
    /// is cached and the prior is ignored, as in Java.
    pub fn empirical_quality_with_prior(&mut self, conditional_prior: f64) -> f64 {
        if self.empirical_quality == UNINITIALIZED {
            let mismatches = (self.num_mismatches() + 0.5) as i64 + SMOOTHING_CONSTANT;
            let observations = self.num_observations + SMOOTHING_CONSTANT + SMOOTHING_CONSTANT;
            let q =
                bayesian_estimate_of_empirical_quality(observations, mismatches, conditional_prior);
            self.empirical_quality = q.min(f64::from(MAX_RECALIBRATED_Q_SCORE));
        }
        self.empirical_quality
    }
}

fn log10_qemp_prior_cache() -> &'static [f64; MAX_GATK_USABLE_Q_SCORE + 1] {
    static CACHE: std::sync::OnceLock<[f64; MAX_GATK_USABLE_Q_SCORE + 1]> =
        std::sync::OnceLock::new();
    CACHE.get_or_init(|| {
        // Apache commons-math `Gaussian(norm = 0.9, mean = 0.0, sigma = 0.5)`.
        let (norm, mean, sigma) = (0.9f64, 0.0f64, 0.5f64);
        let i2s2 = 1.0 / (2.0 * sigma * sigma);
        let mut out = [0.0; MAX_GATK_USABLE_Q_SCORE + 1];
        for (i, slot) in out.iter_mut().enumerate() {
            let diff = i as f64 - mean;
            let v = norm * (-diff * diff * i2s2).exp();
            let mut l = v.java_log10();
            if l.is_infinite() {
                l = -f64::MAX;
            }
            *slot = l;
        }
        out
    })
}

fn log10_qemp_prior(q_empirical: f64, q_reported: f64) -> f64 {
    let difference = ((q_empirical - q_reported) as i32).unsigned_abs() as usize;
    log10_qemp_prior_cache()[difference.min(MAX_GATK_USABLE_Q_SCORE)]
}

/// `MathUtils.log10Factorial` = log10 Γ(n + 1).
fn log10_factorial(n: i64) -> f64 {
    statrs::function::gamma::ln_gamma(n as f64 + 1.0) * std::f64::consts::LOG10_E
}

/// `MathUtils.log10BinomialProbability(n, k, log10p)`.
fn log10_binomial_probability(n: i64, k: i64, log10p: f64) -> f64 {
    if log10p == f64::NEG_INFINITY {
        return if k == 0 { 0.0 } else { f64::NEG_INFINITY };
    } else if log10p == 0.0 {
        return if k == n { 0.0 } else { f64::NEG_INFINITY };
    }
    let log10_one_minus_p = (1.0 - 10f64.powf(log10p)).java_log10();
    let coef = log10_factorial(n) - log10_factorial(k) - log10_factorial(n - k);
    coef + log10p * k as f64 + log10_one_minus_p * (n - k) as f64
}

fn log10_qemp_likelihood(q_empirical: f64, mut n_observations: i64, mut n_errors: i64) -> f64 {
    if n_observations == 0 {
        return 0.0;
    }
    if n_observations > MAX_NUMBER_OF_OBSERVATIONS {
        let fraction = MAX_NUMBER_OF_OBSERVATIONS as f64 / n_observations as f64;
        n_errors = crate::java_math::round(n_errors as f64 * fraction);
        n_observations = MAX_NUMBER_OF_OBSERVATIONS;
    }
    // `(int)` casts in Java.
    let n = n_observations as i32 as i64;
    let k = n_errors as i32 as i64;
    let mut p = log10_binomial_probability(n, k, q_empirical * -0.1);
    if p.is_infinite() || p.is_nan() {
        p = -f64::MAX;
    }
    p
}

/// `RecalDatum.bayesianEstimateOfEmpiricalQuality`: the MLE bin of prior × binomial likelihood.
pub fn bayesian_estimate_of_empirical_quality(
    n_observations: i64,
    n_errors: i64,
    q_reported: f64,
) -> f64 {
    let mut best = 0usize;
    let mut best_v = f64::NEG_INFINITY;
    for bin in 0..=MAX_REASONABLE_Q_SCORE {
        let q = bin as f64;
        let v =
            log10_qemp_prior(q, q_reported) + log10_qemp_likelihood(q, n_observations, n_errors);
        // `MathUtils.maxElementIndex`: the first maximum.
        if bin == 0 || v > best_v {
            best_v = v;
            best = bin;
        }
    }
    best as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empirical_quality_tracks_error_rate() {
        // 1 error in 1000 observations reported at Q20: the estimate lands near Q30, pulled
        // toward the reported quality by the prior.
        let mut d = RecalDatum::new(1000, 1.0, 20);
        let q = d.empirical_quality();
        assert!((20.0..=30.0).contains(&q), "q={q}");
        // No errors at all, reported Q30: stays at or above the report.
        let mut d = RecalDatum::new(100_000, 0.0, 30);
        assert!(d.empirical_quality() >= 30.0);
    }

    #[test]
    fn combine_pools_expected_errors() {
        let mut a = RecalDatum::new(100, 1.0, 20);
        let b = RecalDatum::new(100, 1.0, 30);
        a.combine(&b);
        assert_eq!(a.num_observations(), 200);
        assert!((a.num_mismatches() - 2.0).abs() < 1e-12);
        let expected = -10.0 * ((100.0 * 0.01 + 100.0 * 0.001) / 200.0f64).java_log10();
        assert!((a.estimated_q_reported() - expected).abs() < 1e-12);
    }
}
