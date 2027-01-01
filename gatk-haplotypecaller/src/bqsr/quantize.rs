//! GATK 4.4 `QuantizationInfo` / `QualQuantizer`: merges adjacent quality bins with the lowest
//! penalty until `nLevels` remain.

use super::datum::{qual_to_error_prob, MAX_RECALIBRATED_Q_SCORE};
use super::engine::RecalTables;
use crate::java_math::JavaLog10 as _;

/// `QualityUtils.MIN_USABLE_Q_SCORE`.
const MIN_INTERESTING_QUAL: i32 = 6;

pub struct QuantizationInfo {
    /// Observations per empirical quality 0..=93.
    pub counts: Vec<i64>,
    /// Original quality → quantized quality.
    pub quantized: Vec<u8>,
}

impl QuantizationInfo {
    pub fn from_tables(tables: &mut RecalTables, levels: usize) -> Self {
        let mut counts = vec![0i64; MAX_RECALIBRATED_Q_SCORE as usize + 1];
        for d in tables.quality.values_mut() {
            let q = d.empirical_quality();
            // `MathUtils.fastRound`.
            let e = if q > 0.0 {
                (q + 0.5) as i32
            } else {
                (q - 0.5) as i32
            };
            counts[e as usize] += d.num_observations();
        }
        let quantized = quantize(&counts, levels);
        Self { counts, quantized }
    }
}

#[derive(Debug, Clone)]
struct Interval {
    q_start: i32,
    q_end: i32,
    n_observations: i64,
    n_errors: i64,
    fixed_qual: i32,
    /// Indices into the arena of the two merged intervals.
    sub: Option<(usize, usize)>,
}

/// `QualityUtils.errorProbToQual`: `boundQual((int) Math.round(-10 log10(p)), 93)`.
fn error_prob_to_qual(p: f64) -> u8 {
    // `final double d = Math.round(...)`, then `(int) d`: long → double → int saturates, so
    // an error rate of 0 (+inf) bounds to the maximum, not to 1.
    let d = crate::java_math::round(-10.0 * p.java_log10()) as f64;
    (d as i32).clamp(1, i32::from(MAX_RECALIBRATED_Q_SCORE)) as u8
}

struct Arena {
    v: Vec<Interval>,
}

impl Arena {
    fn error_rate(&self, i: usize) -> f64 {
        let it = &self.v[i];
        if it.fixed_qual != -1 {
            qual_to_error_prob(f64::from(it.fixed_qual))
        } else if it.n_observations == 0 {
            0.0
        } else {
            (it.n_errors + 1) as f64 / (1.0 * (it.n_observations + 1) as f64)
        }
    }

    fn qual(&self, i: usize) -> u8 {
        let it = &self.v[i];
        if it.fixed_qual != -1 {
            it.fixed_qual as u8
        } else {
            error_prob_to_qual(self.error_rate(i))
        }
    }

    fn penalty_with(&self, i: usize, global: f64) -> f64 {
        if global == 0.0 {
            return 0.0;
        }
        let it = &self.v[i];
        match it.sub {
            None => {
                if it.q_end <= MIN_INTERESTING_QUAL {
                    0.0
                } else {
                    (self.error_rate(i).java_log10() - global.java_log10()).abs()
                        * it.n_observations as f64
                }
            }
            Some((a, b)) => self.penalty_with(a, global) + self.penalty_with(b, global),
        }
    }

    fn penalty(&self, i: usize) -> f64 {
        self.penalty_with(i, self.error_rate(i))
    }

    fn merge(&mut self, left: usize, right: usize) -> usize {
        let (l, r) = (&self.v[left], &self.v[right]);
        let merged = Interval {
            q_start: l.q_start,
            q_end: r.q_end,
            n_observations: l.n_observations + r.n_observations,
            n_errors: l.n_errors + r.n_errors,
            fixed_qual: -1,
            sub: Some((left, right)),
        };
        self.v.push(merged);
        self.v.len() - 1
    }
}

/// `QualQuantizer.quantize` + `intervalsToMap`.
pub fn quantize(counts: &[i64], n_levels: usize) -> Vec<u8> {
    let mut arena = Arena { v: Vec::new() };
    // Intervals in qStart order (the TreeSet).
    let mut intervals: Vec<usize> = Vec::new();
    for (q, &n_obs) in counts.iter().enumerate() {
        let error_rate = qual_to_error_prob(q as f64);
        let n_errors = n_obs as f64 * error_rate;
        arena.v.push(Interval {
            q_start: q as i32,
            q_end: q as i32,
            n_observations: n_obs,
            // `(int) Math.floor(nErrors)`.
            n_errors: i64::from(n_errors.floor() as i32),
            fixed_qual: q as i32,
            sub: None,
        });
        intervals.push(arena.v.len() - 1);
    }
    while intervals.len() > n_levels {
        let mut best: Option<(usize, usize, f64)> = None;
        for w in 0..intervals.len() - 1 {
            let m = arena.merge(intervals[w], intervals[w + 1]);
            let p = arena.penalty(m);
            match best {
                Some((_, _, bp)) if !(p < bp) => {}
                _ => best = Some((w, m, p)),
            }
        }
        let (w, m, _) = best.expect("at least two intervals");
        intervals.splice(w..w + 2, [m]);
    }
    let mut map = vec![0u8; counts.len()];
    for &i in &intervals {
        let q = arena.qual(i);
        let it = &arena.v[i];
        for slot in map
            .iter_mut()
            .take(it.q_end as usize + 1)
            .skip(it.q_start as usize)
        {
            *slot = q;
        }
    }
    map
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_n_levels() {
        let mut counts = vec![0i64; 94];
        for (q, c) in counts.iter_mut().enumerate().take(41).skip(2) {
            *c = 1000 + q as i64 * 37;
        }
        let map = quantize(&counts, 16);
        let mut levels: Vec<u8> = map.clone();
        levels.dedup();
        assert!(levels.len() <= 16, "{levels:?}");
        // Bins that were never merged keep their own quality.
        assert_eq!(map.len(), 94);
        // Empty bins merge into one interval with error rate 0, which bounds to Q93.
        assert_eq!(map[93], 93);
    }
}
