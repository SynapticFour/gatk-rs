//! GATK `PositionalDownsampler` — cap reads per alignment start.
//! Reservoir mode matches GATK `ReservoirDownsampler` + `Utils.getRandomGenerator` (seed `47382911`).

use crate::shared_bam::BamRecordSlot;
use rust_htslib::bam;
use std::cmp::Ordering;
#[cfg(any(feature = "dev-dumps", test))]
use std::io::Write;

/// GATK `Utils.GATK_RANDOM_SEED` — `java.util.Random` used by `ReservoirDownsampler`.
pub const GATK_JAVA_RANDOM_SEED: i64 = 47_382_911;

/// Deprecated alias; use [`GATK_JAVA_RANDOM_SEED`].
pub const GATK_DOWNSAMPLE_RNG_SEED: u64 = GATK_JAVA_RANDOM_SEED as u64;

/// GATK `AssemblyRegionArgumentCollection` typical default when enabled.
pub const GATK_DEFAULT_MAX_READS_PER_ALIGNMENT_START: u32 = 50;

/// `java.util.Random` (48-bit LCG) for parity with GATK `ReservoirDownsampler`.
/// # Invariants
/// Internal seed uses OpenJDK 48-bit LCG (`0x5DEECE66D` multiplier); matches [`GATK_JAVA_RANDOM_SEED`] after reset.
/// [`Self::next_int`] rejects out-of-range draws like OpenJDK 21.
/// # Ownership
/// Owns RNG state; callers hold `&mut Self` across downsampling passes.
/// # Mutation
/// Each `next_*` call advances internal seed; [`Self::reset_gatk_default`] restores GATK seed.
/// # Biological assumptions
/// None documented (deterministic reservoir sampling for read-cap parity).
/// # Java equivalence
/// GATK `Utils.getRandomGenerator` / `java.util.Random` used by `ReservoirDownsampler`.
#[derive(Debug, Clone)]
pub struct GatkJavaRng {
    seed: u64,
    /// Java `Random.haveNextNextGaussian` / `nextNextGaussian` cache.
    next_gaussian_spare: Option<f64>,
}

impl GatkJavaRng {
    pub fn reset_gatk_default() -> Self {
        Self::new(GATK_JAVA_RANDOM_SEED)
    }

    fn new(seed: i64) -> Self {
        const MULTIPLIER: u64 = 0x5DEECE66D;
        const MASK: u64 = (1u64 << 48) - 1;
        Self {
            seed: ((seed as u64) ^ MULTIPLIER) & MASK,
            next_gaussian_spare: None,
        }
    }

    /// `(Random.seed, haveNextNextGaussian)`: the generator state, for draw-order diagnostics.
    pub fn debug_state(&self) -> (u64, bool) {
        (self.seed, self.next_gaussian_spare.is_some())
    }

    fn next(&mut self, bits: u32) -> u32 {
        const MULTIPLIER: u64 = 0x5DEECE66D;
        const ADDEND: u64 = 0xB;
        const MASK: u64 = (1u64 << 48) - 1;
        self.seed = self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND) & MASK;
        (self.seed >> (48 - bits)) as u32
    }

    /// `Random.nextInt(bound)` — OpenJDK 21 (`u - (r = u % bound) + m < 0` rejection).
    pub fn next_int(&mut self, bound: u32) -> u32 {
        assert!(bound > 0, "bound must be positive");
        let mut r = self.next(31);
        let m = bound - 1;
        if (bound & m) == 0 {
            return ((bound as u64 * r as u64) >> 31) as u32;
        }
        loop {
            let u = r;
            r = u % bound;
            if (u as i32).wrapping_sub(r as i32).wrapping_add(m as i32) >= 0 {
                break;
            }
            r = self.next(31);
        }
        r
    }

    /// `java.util.Random.nextDouble`.
    pub fn next_double(&mut self) -> f64 {
        let hi = self.next(26) as u64;
        let lo = self.next(27) as u64;
        ((hi << 27) + lo) as f64 * (1.0 / ((1u64 << 53) as f64))
    }

    /// `java.util.Random.nextGaussian` (Box–Muller, `StrictMath` log/sqrt).
    pub fn next_gaussian(&mut self) -> f64 {
        if let Some(spare) = self.next_gaussian_spare.take() {
            return spare;
        }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let m = (-2.0 * s.ln() / s).sqrt();
                self.next_gaussian_spare = Some(v2 * m);
                return v1 * m;
            }
        }
    }
}

/// Cap on reads sharing the same alignment start (GATK positional downsampler).
/// # Invariants
/// `max_reads_per_alignment_start == 0` disables downsampling ([`Self::disabled`]).
/// `rng_seed` matches GATK Java RNG when using reservoir mode.
/// # Ownership
/// [`Copy`] config passed into downsampling functions.
/// # Mutation
/// Immutable per downsample pass; RNG state lives outside this struct.
/// # Biological assumptions
/// Limits pileup depth spikes at identical alignment starts without biasing toward higher MAPQ.
/// # Java equivalence
/// GATK `PositionalDownsampler` / `ReservoirDownsampler` + `AssemblyRegionArgumentCollection`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PositionalDownsamplerConfig {
    pub max_reads_per_alignment_start: u32,
    pub non_random_downsampling_mode: bool,
    pub rng_seed: u64,
}

impl PositionalDownsamplerConfig {
    pub fn disabled() -> Self {
        Self {
            max_reads_per_alignment_start: 0,
            non_random_downsampling_mode: true,
            rng_seed: GATK_DOWNSAMPLE_RNG_SEED,
        }
    }

    pub fn gatk_haplotype_caller_defaults() -> Self {
        Self {
            max_reads_per_alignment_start: GATK_DEFAULT_MAX_READS_PER_ALIGNMENT_START,
            non_random_downsampling_mode: false,
            rng_seed: GATK_DOWNSAMPLE_RNG_SEED,
        }
    }
}

impl Default for PositionalDownsamplerConfig {
    fn default() -> Self {
        Self::disabled()
    }
}

/// `SAMRecord.getAlignmentStart` (1-based inclusive) as used by `HcFullParityGateDump` TreeMap keys.
#[inline]
pub fn sam_alignment_start_1based_tree_key(rec: &bam::Record) -> i32 {
    if rec.tid() < 0 {
        return 0;
    }
    (rec.pos() + 1) as i32
}

/// `ReadUtils.readHasNoAssignedPosition` for rust_htslib records (SAM / `SAMRecordToGATKReadAdapter` semantics).
pub fn read_has_no_assigned_position(rec: &bam::Record, header: &bam::HeaderView) -> bool {
    if rec.tid() < 0 {
        return true;
    }
    if (rec.tid() as u32) >= header.target_count() {
        return true;
    }
    if header.tid2name(rec.tid() as u32) == b"*" {
        return true;
    }
    sam_alignment_start_1based_tree_key(rec) <= 0
}

/// `ReadUtils.getAssignedReferenceIndex` + `ReadCoordinateComparator.compareCoordinates` (coordinates only).
pub fn compare_read_coordinates_java(
    a: &bam::Record,
    b: &bam::Record,
    header: &bam::HeaderView,
) -> i32 {
    let ai = assigned_reference_index(a, header);
    let bi = assigned_reference_index(b, header);
    if ai == -1 {
        return if bi == -1 { 0 } else { 1 };
    }
    if bi == -1 {
        return -1;
    }
    let rd = ai - bi;
    if rd != 0 {
        return rd.signum();
    }
    match sam_alignment_start_1based_tree_key(a).cmp(&sam_alignment_start_1based_tree_key(b)) {
        Ordering::Less => -1,
        Ordering::Equal => 0,
        Ordering::Greater => 1,
    }
}

fn assigned_reference_index(rec: &bam::Record, header: &bam::HeaderView) -> i32 {
    if rec.tid() < 0 {
        return -1;
    }
    if (rec.tid() as u32) >= header.target_count() {
        return -1;
    }
    if header.tid2name(rec.tid() as u32) == b"*" {
        return -1;
    }
    rec.tid()
}

fn hash_qname_java(qname: &[u8]) -> i32 {
    let mut h: i32 = 0;
    for &b in qname {
        h = h.wrapping_mul(31).wrapping_add(b as i32);
    }
    h
}

/// One `ReservoirDownsampler.submit` step (Java `ReservoirDownsampler` + non-random branch).
fn reservoir_submit_one<S: BamRecordSlot>(
    buf: &mut Vec<S>,
    cap: usize,
    cfg: &PositionalDownsamplerConfig,
    rng: &mut GatkJavaRng,
    total_reads_seen: &mut u32,
    rec: S,
) {
    *total_reads_seen = total_reads_seen.saturating_add(1);
    let t = *total_reads_seen;
    if buf.len() < cap {
        buf.push(rec);
        return;
    }
    let random_slot = if cfg.non_random_downsampling_mode {
        let h = hash_qname_java(rec.as_record().qname());
        (h % t as i32).unsigned_abs()
    } else {
        rng.next_int(t)
    };
    if (random_slot as usize) < cap {
        buf[random_slot as usize] = rec;
    }
}

/// `HcFullParityGateDump.downsamplePositional` semantics for one `TreeMap` bucket (file order preserved).
/// Consumes owned records from `group` slots (taken via `Option::take`) — no `bam::Record` clones.
fn downsample_positional_bucket_java_gate<S: BamRecordSlot>(
    group: &mut [Option<S>],
    header: &bam::HeaderView,
    cap: usize,
    cfg: &PositionalDownsamplerConfig,
    rng: &mut GatkJavaRng,
) -> Vec<S> {
    let mut out = Vec::new();
    let mut reservoir: Vec<S> = Vec::new();
    let mut total_seen = 0u32;
    for slot in group.iter_mut() {
        let rec = slot.take().expect("downsample bucket record");
        if read_has_no_assigned_position(rec.as_record(), header) {
            out.push(rec);
            continue;
        }
        reservoir_submit_one(&mut reservoir, cap, cfg, rng, &mut total_seen, rec);
    }
    out.extend(reservoir);
    out
}

/// Reservoir indices (into `group`) matching GATK `ReservoirDownsampler.submit` when **all** reads are reservoir-eligible.
fn reservoir_keep_indices<S: BamRecordSlot>(
    group: &[Option<S>],
    cap: usize,
    cfg: &PositionalDownsamplerConfig,
    rng: &mut GatkJavaRng,
) -> Vec<usize> {
    let mut slots: Vec<usize> = Vec::with_capacity(cap.min(group.len()));
    let mut total_seen = 0u32;
    for (idx, slot) in group.iter().enumerate() {
        let rec = slot.as_ref().expect("reservoir group record");
        total_seen += 1;
        if slots.len() < cap {
            slots.push(idx);
            continue;
        }
        let random_slot = if cfg.non_random_downsampling_mode {
            let h = hash_qname_java(rec.as_record().qname());
            (h % total_seen as i32).unsigned_abs()
        } else {
            rng.next_int(total_seen)
        };
        if (random_slot as usize) < cap {
            slots[random_slot as usize] = idx;
        }
    }
    slots
}

/// Filter `records` in coordinate order like GATK `PositionalDownsampler` on a sorted stream.
/// With `header: Some`, enforces `ReadCoordinateComparator.compareCoordinates` monotonicity (no `cmp == 1`)
/// and uses coordinate-based run boundaries. With `None`, falls back to `pos`-only grouping (unit tests).
pub fn apply_positional_downsampler<S: BamRecordSlot>(
    records: &mut Vec<S>,
    header: Option<&bam::HeaderView>,
    cfg: &PositionalDownsamplerConfig,
    rng: &mut GatkJavaRng,
) -> Result<(), String> {
    let cap = cfg.max_reads_per_alignment_start as usize;
    if cap == 0 {
        return Ok(());
    }
    if let Some(h) = header {
        for w in records.windows(2) {
            if compare_read_coordinates_java(w[0].as_record(), w[1].as_record(), h) == 1 {
                return Err(format!(
                    "Reads must be coordinate sorted (earlier read {:?} later read {:?})",
                    String::from_utf8_lossy(w[0].as_record().qname()),
                    String::from_utf8_lossy(w[1].as_record().qname())
                ));
            }
        }
    }
    // Take ownership so keep/reservoir paths move records instead of cloning BAM payloads.
    let mut owned: Vec<Option<S>> = std::mem::take(records).into_iter().map(Some).collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < owned.len() {
        let mut j = i + 1;
        if let Some(h) = header {
            while j < owned.len()
                && compare_read_coordinates_java(
                    owned[i].as_ref().expect("coord record").as_record(),
                    owned[j].as_ref().expect("coord record").as_record(),
                    h,
                ) == 0
            {
                j += 1;
            }
            let group = &mut owned[i..j];
            if group.iter().all(|r| {
                !read_has_no_assigned_position(r.as_ref().expect("group record").as_record(), h)
            }) {
                if group.len() <= cap {
                    for slot in group.iter_mut() {
                        out.push(slot.take().expect("keep record"));
                    }
                } else {
                    let keep = reservoir_keep_indices(group, cap, cfg, rng);
                    for idx in keep {
                        out.push(group[idx].take().expect("reservoir keep record"));
                    }
                }
            } else {
                out.extend(downsample_positional_bucket_java_gate(
                    group, h, cap, cfg, rng,
                ));
            }
        } else {
            while j < owned.len()
                && owned[j].as_ref().expect("pos record").as_record().pos()
                    == owned[i].as_ref().expect("pos record").as_record().pos()
            {
                j += 1;
            }
            let group = &mut owned[i..j];
            if group.len() <= cap {
                for slot in group.iter_mut() {
                    out.push(slot.take().expect("keep record"));
                }
            } else {
                let keep = reservoir_keep_indices(group, cap, cfg, rng);
                for idx in keep {
                    out.push(group[idx].take().expect("reservoir keep record"));
                }
            }
        }
        i = j;
    }
    *records = out;
    Ok(())
}

/// One alignment start with more reads than the cap: the only places where
/// `PositionalDownsampler` draws from `Utils.getRandomGenerator()`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct HighDepthStart {
    /// 1-based alignment start.
    pub start_1based: u64,
    /// Half-open index range of the group in the coordinate-sorted record list.
    pub begin: usize,
    pub end: usize,
}

/// Groups of reads sharing one alignment start (`ReadCoordinateComparator.compareCoordinates
/// == 0`) with more than `cap` members. `records` must be coordinate sorted.
pub fn high_depth_starts<S: BamRecordSlot>(
    records: &[S],
    header: &bam::HeaderView,
    cap: usize,
) -> Vec<HighDepthStart> {
    let mut out = Vec::new();
    if cap == 0 {
        return out;
    }
    let mut i = 0;
    while i < records.len() {
        let mut j = i + 1;
        while j < records.len()
            && compare_read_coordinates_java(records[i].as_record(), records[j].as_record(), header)
                == 0
        {
            j += 1;
        }
        if j - i > cap
            && records[i..j]
                .iter()
                .all(|r| !read_has_no_assigned_position(r.as_record(), header))
        {
            out.push(HighDepthStart {
                start_1based: (records[i].as_record().pos() + 1) as u64,
                begin: i,
                end: j,
            });
        }
        i = j;
    }
    out
}

/// `ReservoirDownsampler.submit` over one group of `len` reads: the kept group offsets in
/// reservoir slot order (the order `consumeFinalizedItems` releases them).
pub fn reservoir_draw(len: usize, cap: usize, rng: &mut GatkJavaRng) -> Vec<usize> {
    let mut slots: Vec<usize> = (0..len.min(cap)).collect();
    for idx in cap..len {
        let random_slot = rng.next_int((idx + 1) as u32) as usize;
        if random_slot < cap {
            slots[random_slot] = idx;
        }
    }
    slots
}

/// Apply per-group selections (from [`reservoir_draw`]) to a coordinate-sorted record list.
pub fn apply_downsample_selection<S>(
    records: Vec<S>,
    groups: &[HighDepthStart],
    keep: &[Vec<usize>],
) -> Vec<S> {
    debug_assert_eq!(groups.len(), keep.len());
    if groups.is_empty() {
        return records;
    }
    let mut owned: Vec<Option<S>> = records.into_iter().map(Some).collect();
    let mut out = Vec::with_capacity(owned.len());
    let mut i = 0;
    for (g, sel) in groups.iter().zip(keep) {
        while i < g.begin {
            out.push(owned[i].take().expect("record"));
            i += 1;
        }
        for &k in sel {
            out.push(owned[g.begin + k].take().expect("kept record"));
        }
        i = g.end;
    }
    while i < owned.len() {
        out.push(owned[i].take().expect("record"));
        i += 1;
    }
    out
}

/// Summary after positional downsampling: one row per distinct alignment start (0-based `alignment_start` column).
#[cfg(any(feature = "dev-dumps", test))]
pub fn dump_positional_downsample_summary_tsv(
    alignment_path: &std::path::Path,
    cap: u32,
    non_random_downsampling_mode: bool,
    out: &mut impl Write,
) -> Result<(), String> {
    use rust_htslib::bam::Read as _;
    use std::collections::BTreeMap;
    writeln!(out, "alignment_start\tkept_count\tkept_qnames").map_err(|e| format!("write: {e}"))?;
    let mut reader = bam::Reader::from_path(alignment_path).map_err(|e| format!("open: {e}"))?;
    let header = reader.header().clone();
    let mut by_key: BTreeMap<i32, Vec<bam::Record>> = BTreeMap::new();
    for res in reader.records() {
        let rec = res.map_err(|e| format!("read: {e}"))?;
        let k = sam_alignment_start_1based_tree_key(&rec);
        by_key.entry(k).or_default().push(rec);
    }
    let cfg = PositionalDownsamplerConfig {
        max_reads_per_alignment_start: cap,
        non_random_downsampling_mode,
        rng_seed: GATK_DOWNSAMPLE_RNG_SEED,
    };
    let mut rng = GatkJavaRng::reset_gatk_default();
    for (start1, group) in by_key {
        let alignment_start0 = if start1 <= 0 {
            -1
        } else {
            i64::from(start1 - 1)
        };
        let mut slots: Vec<Option<bam::Record>> = group.into_iter().map(Some).collect();
        let kept = downsample_positional_bucket_java_gate(
            &mut slots,
            &header,
            cap as usize,
            &cfg,
            &mut rng,
        );
        let mut names: Vec<String> = kept
            .iter()
            .map(|r| String::from_utf8_lossy(r.qname()).into_owned())
            .collect();
        names.sort();
        writeln!(
            out,
            "{}\t{}\t{}",
            alignment_start0,
            names.len(),
            names.join(",")
        )
        .map_err(|e| format!("write: {e}"))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::header::HeaderRecord;
    use rust_htslib::bam::{Header, HeaderView, Record};

    fn test_header() -> HeaderView {
        let mut header = Header::new();
        header.push_record(HeaderRecord::new(b"HD").push_tag(b"VN", &"1.6"));
        header.push_record(
            HeaderRecord::new(b"SQ")
                .push_tag(b"SN", &"chr1")
                .push_tag(b"LN", &100),
        );
        HeaderView::from_header(&header)
    }

    fn make_record(header: &HeaderView, qname: &[u8], pos: i64) -> Record {
        let seq = b"AAAAAAAAAA";
        let qual = [30u8; 10];
        let mut rec = Record::new();
        rec.set(qname, None, seq, &qual);
        rec.set_tid(header.tid(b"chr1").unwrap() as i32);
        rec.set_pos(pos);
        rec.set_mapq(60);
        rec
    }

    #[test]
    fn cap_zero_is_noop() {
        let hv = test_header();
        let mut recs = vec![make_record(&hv, b"a", 5), make_record(&hv, b"b", 5)];
        let before = recs.len();
        let mut rng = GatkJavaRng::reset_gatk_default();
        apply_positional_downsampler(
            &mut recs,
            None,
            &PositionalDownsamplerConfig::disabled(),
            &mut rng,
        )
        .unwrap();
        assert_eq!(recs.len(), before);
    }

    #[test]
    fn cap_one_per_alignment_start_keeps_one_read_per_pos() {
        let hv = test_header();
        let mut recs = vec![
            make_record(&hv, b"first", 5),
            make_record(&hv, b"second", 5),
            make_record(&hv, b"other", 10),
        ];
        let mut rng = GatkJavaRng::reset_gatk_default();
        apply_positional_downsampler(
            &mut recs,
            Some(&hv),
            &PositionalDownsamplerConfig {
                max_reads_per_alignment_start: 1,
                non_random_downsampling_mode: true,
                rng_seed: GATK_DOWNSAMPLE_RNG_SEED,
            },
            &mut rng,
        )
        .unwrap();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].pos(), 5);
        assert_eq!(recs[1].pos(), 10);
    }

    #[test]
    fn java_rng_next_int_300_sequence_matches_openjdk_21() {
        let mut rng = GatkJavaRng::reset_gatk_default();
        let expected = [279u32, 185, 297, 53, 215];
        for &e in &expected {
            assert_eq!(rng.next_int(300), e, "next_int(300) mismatch");
        }
    }

    #[test]
    fn six_r41_next_gaussian_first_three_match_java_qd_jitter() {
        let mut rng = GatkJavaRng::reset_gatk_default();
        let printed: Vec<String> = (0..3)
            .map(|_| format!("{:.2}", 30.0 + 3.0 * rng.next_gaussian()))
            .collect();
        assert_eq!(printed, ["25.36", "28.73", "30.97"]);
    }

    #[test]
    fn six_r48_next_gaussian_first_nine_match_java_qd_vcf_precision() {
        let mut rng = GatkJavaRng::reset_gatk_default();
        let gaussians: Vec<f64> = (0..9).map(|_| rng.next_gaussian()).collect();
        let printed: Vec<String> = gaussians
            .iter()
            .map(|g| format!("{:.2}", 30.0 + 3.0 * g))
            .collect();
        assert_eq!(
            printed,
            ["25.36", "28.73", "30.97", "27.24", "28.20", "25.00", "29.56", "30.62", "28.17"]
        );
        assert!(gaussians[0] < 0.0, "first Box–Muller draw is negative");
        assert!(
            (30.0 + 3.0 * gaussians[0] - 25.36).abs() < 0.005,
            "raw gaussian 0 must round to Java QD 25.36"
        );
    }

    #[test]
    fn reservoir_mode_keeps_cap_per_start() {
        let hv = test_header();
        let mut recs = vec![
            make_record(&hv, b"a", 5),
            make_record(&hv, b"b", 5),
            make_record(&hv, b"c", 5),
        ];
        let mut rng = GatkJavaRng::reset_gatk_default();
        apply_positional_downsampler(
            &mut recs,
            Some(&hv),
            &PositionalDownsamplerConfig {
                max_reads_per_alignment_start: 2,
                non_random_downsampling_mode: false,
                rng_seed: GATK_DOWNSAMPLE_RNG_SEED,
            },
            &mut rng,
        )
        .unwrap();
        assert_eq!(recs.len(), 2);
    }

    #[test]
    fn unmapped_star_reads_skip_reservoir_cap() {
        let hv = test_header();
        let seq = b"A";
        let qual = [30u8];
        let mut recs: Vec<Record> = (0..5)
            .map(|i| {
                let name = format!("u{i}");
                let mut rec = Record::new();
                rec.set(name.as_bytes(), None, seq, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_unmapped();
                rec.set_mapq(0);
                rec
            })
            .collect();
        let mut rng = GatkJavaRng::reset_gatk_default();
        apply_positional_downsampler(
            &mut recs,
            Some(&hv),
            &PositionalDownsamplerConfig {
                max_reads_per_alignment_start: 2,
                non_random_downsampling_mode: true,
                rng_seed: GATK_DOWNSAMPLE_RNG_SEED,
            },
            &mut rng,
        )
        .unwrap();
        assert_eq!(
            recs.len(),
            5,
            "reads with no assigned position must not be capped"
        );
    }

    /// 300 reads at one start, cap 50: `nextInt(51)` … `nextInt(300)`, then the first Gaussian.
    #[test]
    fn reservoir_cap_50_advances_process_rng_before_qd_gaussian() {
        let _qd = crate::annotator::plugins::qual_by_depth::hold_process_qd_rng_for_test();
        crate::annotator::plugins::qual_by_depth::reset_gatk_qual_by_depth_rng();

        let hv = test_header();
        let mut recs: Vec<Record> = (0..300)
            .map(|i| {
                let name = format!("r{i}");
                let mut rec = make_record(&hv, name.as_bytes(), 0);
                rec.set_flags(0);
                rec
            })
            .collect();
        let kept = crate::annotator::plugins::qual_by_depth::with_process_qd_rng(|rng| {
            apply_positional_downsampler(
                &mut recs,
                Some(&hv),
                &PositionalDownsamplerConfig::gatk_haplotype_caller_defaults(),
                rng,
            )
            .expect("downsample");
            recs.len()
        });
        assert_eq!(kept, 50);

        let mut replay = GatkJavaRng::reset_gatk_default();
        for total in 51u32..=300 {
            replay.next_int(total);
        }
        let expected = replay.next_gaussian();
        let drawn = crate::annotator::plugins::qual_by_depth::with_process_qd_rng(|rng| {
            rng.next_gaussian()
        });
        assert_eq!(drawn, expected);
        assert_eq!(drawn, -1.1098823554210837);
        let qd = 30.0 + 3.0 * drawn;
        assert_eq!(qd, 26.670352933736748);
        assert_eq!(format!("{qd:.2}"), "26.67");
    }

    #[test]
    fn fresh_gatk_java_rng_and_well19937c_stay_independent_of_process_qd_rng() {
        let _qd = crate::annotator::plugins::qual_by_depth::hold_process_qd_rng_for_test();
        crate::annotator::plugins::qual_by_depth::reset_gatk_qual_by_depth_rng();
        let _advanced = crate::annotator::plugins::qual_by_depth::with_process_qd_rng(|rng| {
            rng.next_gaussian()
        });

        let mut fresh = GatkJavaRng::reset_gatk_default();
        assert_eq!(fresh.next_gaussian(), -1.5453553803199442);
        assert_eq!(format!("{:.2}", 30.0 + 3.0 * -1.5453553803199442), "25.36");

        let mut well = crate::gatk_well_rng::Well19937c::reset_gatk_default();
        let sample = well.sample_indices_without_replacement(10, 3);
        let mut well_again = crate::gatk_well_rng::Well19937c::reset_gatk_default();
        assert_eq!(sample, well_again.sample_indices_without_replacement(10, 3));
    }
}
