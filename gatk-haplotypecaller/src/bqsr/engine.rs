//! GATK 4.4 `BaseRecalibrationEngine` (base substitutions, no BAQ: the defaults) and the
//! `BaseRecalibrator` read filters.

use super::covariates::{compute_keys, simple_base_to_base_index, CovariateArgs};
use super::datum::RecalDatum;
use crate::read_unclip::{
    hard_clip_adaptor_sequence, hard_clip_soft_clipped_bases, normalize_record_cigar,
};
use rust_htslib::bam;
use rust_htslib::bam::record::Cigar;
use std::collections::BTreeMap;

/// `QualityUtils.MIN_USABLE_Q_SCORE`: `--preserve-qscores-less-than` default.
pub const PRESERVE_QSCORES_LESS_THAN: u8 = 6;
/// `EventType.BASE_SUBSTITUTION.ordinal()`.
pub const BASE_SUBSTITUTION: i32 = 0;

/// The recalibration tables keyed like `NestedIntegerArray` (leaves iterate in key order).
#[derive(Debug, Default, Clone)]
pub struct RecalTables {
    /// `[rg, event]`.
    pub read_group: BTreeMap<(i32, i32), RecalDatum>,
    /// `[rg, qual, event]`.
    pub quality: BTreeMap<(i32, i32, i32), RecalDatum>,
    /// `[rg, qual, context, event]`.
    pub context: BTreeMap<(i32, i32, i32, i32), RecalDatum>,
    /// `[rg, qual, cycle, event]`.
    pub cycle: BTreeMap<(i32, i32, i32, i32), RecalDatum>,
}

/// `RecalUtils.incrementDatumOrPutIfNecessary*`.
fn increment<K: Ord>(table: &mut BTreeMap<K, RecalDatum>, key: K, qual: u8, is_error: f64) {
    match table.get_mut(&key) {
        Some(d) => d.increment(1, is_error),
        None => {
            table.insert(key, RecalDatum::new(1, is_error, qual));
        }
    }
}

/// `BaseRecalibrator.getStandardBQSRReadFilterList` (WellformedReadFilter's checks that a
/// valid BAM record can fail are kept).
pub fn passes_bqsr_read_filters(rec: &bam::Record) -> bool {
    let mapq = rec.mapq();
    if mapq == 0 || mapq == 255 {
        return false;
    }
    if rec.is_unmapped() || rec.tid() < 0 || rec.pos() < 0 {
        return false;
    }
    if rec.is_secondary() || rec.is_duplicate() || rec.is_quality_check_failed() {
        return false;
    }
    // WellformedReadFilter: bases and qualities agree, a non-empty CIGAR that consumes bases.
    let n = rec.seq_len();
    if rec.qual().len() != n {
        return false;
    }
    let cigar = rec.cigar();
    if cigar.iter().next().is_none() {
        return false;
    }
    let read_len: u32 = cigar
        .iter()
        .map(|c| match c {
            Cigar::Match(l)
            | Cigar::Ins(l)
            | Cigar::SoftClip(l)
            | Cigar::Equal(l)
            | Cigar::Diff(l) => *l,
            _ => 0,
        })
        .sum();
    read_len as usize == n
}

/// One known site of variation (1-based, inclusive).
#[derive(Debug, Clone, Copy)]
pub struct Site {
    pub start: i64,
    pub end: i64,
}

fn read_end_1based(rec: &bam::Record) -> i64 {
    rec.cigar().end_pos()
}

/// `ReadUtils.getReadIndexForReferenceCoordinate(softStart, cigar, refCoord)`:
/// `(read index, operator is a deletion)`, or `None` for READ_INDEX_NOT_FOUND.
fn read_index_for_reference_coordinate(
    rec: &bam::Record,
    soft_start: i64,
    ref_coord: i64,
) -> (Option<i64>, bool) {
    if ref_coord < soft_start {
        return (None, false);
    }
    let mut last_read = 0i64;
    let mut last_ref = soft_start;
    for c in rec.cigar().iter() {
        let len = i64::from(c.len());
        let (cr, cf, is_soft, is_del) = match c {
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => (true, true, false, false),
            Cigar::Ins(_) => (true, false, false, false),
            Cigar::SoftClip(_) => (true, false, true, false),
            Cigar::Del(_) => (false, true, false, true),
            Cigar::RefSkip(_) => (false, true, false, false),
            Cigar::HardClip(_) | Cigar::Pad(_) => (false, false, false, false),
        };
        let first_read = last_read;
        let first_ref = last_ref;
        if cr {
            last_read += len;
        }
        if cf || is_soft {
            last_ref += len;
        }
        if first_ref <= ref_coord && ref_coord < last_ref {
            let pos = first_read + if cr { ref_coord - first_ref } else { 0 };
            return (Some(pos), is_del);
        }
    }
    (None, false)
}

/// `BaseRecalibrationEngine.calculateKnownSites`.
fn known_sites_mask(rec: &bam::Record, sites: &[Site]) -> Vec<bool> {
    let n = rec.seq_len() as i64;
    let mut mask = vec![false; n as usize];
    // The read is already hard clipped: soft start/end equal the alignment start/end.
    let soft_start = rec.pos() + 1;
    let soft_end = read_end_1based(rec);
    for s in sites {
        if s.end < soft_start || s.start > soft_end {
            continue;
        }
        let (st, st_del) = read_index_for_reference_coordinate(rec, soft_start, s.start);
        let mut fs = st.unwrap_or(0);
        if st.is_some() && st_del {
            fs -= 1;
        }
        let (en, _) = read_index_for_reference_coordinate(rec, soft_start, s.end);
        let mut fe = en.unwrap_or(n);
        if fs > n {
            fs = n;
            fe = n;
        }
        let lo = fs.max(0);
        let hi = n.min(fe + 1);
        for m in mask.iter_mut().take(hi.max(0) as usize).skip(lo as usize) {
            *m = true;
        }
    }
    mask
}

/// `calculateIsSNPOrIndel` for substitutions: 1 where the read base differs from the reference.
fn snp_array(rec: &bam::Record, ref_bases: &[u8]) -> Vec<f64> {
    let bases = rec.seq().as_bytes();
    let mut out = vec![0.0; bases.len()];
    let mut read_pos = 0usize;
    let mut ref_pos = 0usize;
    for c in rec.cigar().iter() {
        let len = c.len() as usize;
        match c {
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                for _ in 0..len {
                    let same = simple_base_to_base_index(bases[read_pos])
                        == simple_base_to_base_index(ref_bases[ref_pos]);
                    out[read_pos] = if same { 0.0 } else { 1.0 };
                    read_pos += 1;
                    ref_pos += 1;
                }
            }
            Cigar::Del(_) | Cigar::RefSkip(_) => ref_pos += len,
            Cigar::Ins(_) | Cigar::SoftClip(_) => read_pos += len,
            Cigar::HardClip(_) | Cigar::Pad(_) => {}
        }
    }
    out
}

pub struct EngineConfig {
    pub covariates: CovariateArgs,
}

impl Default for EngineConfig {
    fn default() -> Self {
        Self {
            covariates: CovariateArgs::default(),
        }
    }
}

/// `BaseRecalibrationEngine.makeReadTransform`: consolidate the CIGAR, then hard clip the
/// adaptor and the soft-clipped bases.
pub fn transform_read(rec: &bam::Record) -> bam::Record {
    let mut r = rec.clone();
    normalize_record_cigar(&mut r);
    let r = hard_clip_adaptor_sequence(&r);
    hard_clip_soft_clipped_bases(&r)
}

/// `processRead` + `updateRecalTablesForRead` for one filtered read. `ref_bases` covers the
/// transformed read's aligned span; `sites` the known sites overlapping the original read.
pub fn process_read(
    tables: &mut RecalTables,
    transformed: &bam::Record,
    read_group_key: i32,
    ref_bases: &[u8],
    sites: &[Site],
    cfg: &EngineConfig,
) -> Result<(), String> {
    let n = transformed.seq_len();
    if n == 0 {
        return Ok(());
    }
    let snp = snp_array(transformed, ref_bases);
    let keys = compute_keys(transformed, read_group_key, &cfg.covariates)?;
    let known = known_sites_mask(transformed, sites);
    let bases = transformed.seq().as_bytes();
    let quals = transformed.qual();
    for offset in 0..n {
        let skip = simple_base_to_base_index(bases[offset]) == -1
            || quals[offset] < PRESERVE_QSCORES_LESS_THAN
            || known[offset];
        if skip {
            continue;
        }
        let k = keys[offset];
        let qual = quals[offset];
        let is_error = snp[offset];
        increment(
            &mut tables.quality,
            (k[0], k[1], BASE_SUBSTITUTION),
            qual,
            is_error,
        );
        if k[2] >= 0 {
            increment(
                &mut tables.context,
                (k[0], k[1], k[2], BASE_SUBSTITUTION),
                qual,
                is_error,
            );
        }
        if k[3] >= 0 {
            increment(
                &mut tables.cycle,
                (k[0], k[1], k[3], BASE_SUBSTITUTION),
                qual,
                is_error,
            );
        }
    }
    Ok(())
}

/// Java `Math.ulp(double)`.
fn java_ulp(x: f64) -> f64 {
    let a = x.abs();
    if a.is_nan() {
        return f64::NAN;
    }
    if a.is_infinite() {
        return f64::INFINITY;
    }
    if a == f64::MAX {
        return 2f64.powi(971);
    }
    f64::from_bits(a.to_bits() + 1) - a
}

/// `MathUtils.roundToNDecimalPlaces`.
pub fn round_to_n_decimal_places(v: f64, n: i32) -> f64 {
    let mult = 10f64.powi(n);
    crate::java_math::round((v + java_ulp(v)) * mult) as f64 / mult
}

/// `finalizeRecalibrationTables`: the read-group table from the quality table, then
/// `roundTableValues` in Java's order (which leaves the empirical quality to be recomputed
/// from the rounded values).
pub fn finalize_tables(t: &mut RecalTables) {
    for (&(rg, _q, ev), datum) in &t.quality {
        match t.read_group.get_mut(&(rg, ev)) {
            Some(d) => d.combine(datum),
            None => {
                t.read_group.insert((rg, ev), datum.clone());
            }
        }
    }
    fn round_all<'a>(it: impl Iterator<Item = &'a mut RecalDatum>) {
        for d in it {
            d.set_num_mismatches(round_to_n_decimal_places(d.num_mismatches(), 2));
            let eq = d.empirical_quality();
            d.set_empirical_quality(round_to_n_decimal_places(eq, 4));
            d.set_estimated_q_reported(round_to_n_decimal_places(d.estimated_q_reported(), 4));
        }
    }
    round_all(t.read_group.values_mut());
    round_all(t.quality.values_mut());
    round_all(t.context.values_mut());
    round_all(t.cycle.values_mut());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounding_like_java() {
        assert_eq!(round_to_n_decimal_places(1.23455, 4), 1.2346);
        assert_eq!(round_to_n_decimal_places(2.0, 2), 2.0);
        assert_eq!(java_ulp(1.0), f64::EPSILON);
    }
}
