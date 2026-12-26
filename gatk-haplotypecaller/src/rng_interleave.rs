//! Java's single `Utils.getRandomGenerator()` stream across downsampling and `fixTooHighQD`.
//!
//! GATK draws from one `java.util.Random` for both:
//! - `ReservoirDownsampler.submit` (`nextInt`) when more than `maxReadsPerAlignmentStart`
//!   reads share an alignment start, and
//! - `QualByDepth.fixTooHighQD` (`nextGaussian`) for every emitted call with QD >= 35.
//!
//! Reads are pulled lazily: the downsampler sees the reads of start `s` when the locus
//! iterator needs them, and a region's QD draws happen when the region is called. So the
//! draws interleave in traversal order. [`RegionDrawBoundary`] gives, for one region, the
//! last alignment start whose reads Java had already submitted when it called the region;
//! [`simulate_shard_draws`] replays one shard's stream in that order.
//!
//! Pull timing (GATK 4.4 `AssemblyRegionIterator`, `IntervalAlignmentContextIterator`,
//! `LocusIteratorByState`, `PushToPullIterator`): the region is polled at pileup locus `P`.
//! By then the alignment-context iterator has produced the next covered locus `Q > P`;
//! producing it submitted every read starting at or before `Q` and peeked the first read
//! starting after `Q` (start `R1`). Releasing that read needs all reads at `R1`; when `R1`
//! holds a single read, `PushToPullIterator`'s one-element lookahead also needs all reads at
//! the next start `R2`.

use crate::read_downsample::{reservoir_draw, GatkJavaRng, HighDepthStart};
use crate::shared_bam::BamRecordSlot;
use rust_htslib::bam::record::Cigar;

/// Where a region sits in the shard's draw stream: `Some(b)` = every alignment start `<= b`
/// was downsampled before the region's QD draws; `None` = the whole shard was (regions
/// polled after the locus iterator is exhausted).
pub type RegionDrawBoundary = Option<u64>;

/// Read geometry of one shard (post-filter reads, coordinate sorted, one contig).
#[derive(Debug, Default)]
pub struct ShardDrawGeometry {
    /// Merged closed 1-based intervals covered by an aligned (M/=/X) base.
    covered: Vec<(u64, u64)>,
    /// Distinct 1-based alignment starts with their read counts, ascending.
    starts: Vec<(u64, usize)>,
}

impl ShardDrawGeometry {
    pub fn from_records<S: BamRecordSlot>(records: &[S]) -> Self {
        let mut blocks: Vec<(u64, u64)> = Vec::new();
        let mut starts: Vec<(u64, usize)> = Vec::new();
        for slot in records {
            let rec = slot.as_record();
            let start = (rec.pos() + 1) as u64;
            match starts.last_mut() {
                Some((s, n)) if *s == start => *n += 1,
                _ => starts.push((start, 1)),
            }
            let mut ref_pos = start;
            for op in rec.cigar().iter() {
                match op {
                    Cigar::Match(l) | Cigar::Equal(l) | Cigar::Diff(l) => {
                        if *l > 0 {
                            blocks.push((ref_pos, ref_pos + u64::from(*l) - 1));
                        }
                        ref_pos += u64::from(*l);
                    }
                    Cigar::Del(l) | Cigar::RefSkip(l) => ref_pos += u64::from(*l),
                    _ => {}
                }
            }
        }
        starts.sort_unstable();
        starts.dedup_by(|b, a| {
            if a.0 == b.0 {
                a.1 += b.1;
                true
            } else {
                false
            }
        });
        blocks.sort_unstable();
        let mut covered: Vec<(u64, u64)> = Vec::with_capacity(blocks.len());
        for (s, e) in blocks {
            match covered.last_mut() {
                Some((_, ce)) if s <= *ce + 1 => *ce = (*ce).max(e),
                _ => covered.push((s, e)),
            }
        }
        Self { covered, starts }
    }

    /// First covered locus strictly after `p`.
    fn next_covered_after(&self, p: u64) -> Option<u64> {
        let i = self.covered.partition_point(|&(_, e)| e <= p);
        self.covered.get(i).map(|&(s, _)| s.max(p + 1))
    }

    /// Index of the first distinct start strictly after `x`.
    fn first_start_after(&self, x: u64) -> usize {
        self.starts.partition_point(|&(s, _)| s <= x)
    }

    /// Draw boundary for a region polled at pileup locus `p` (see module docs).
    pub fn boundary_for_poll_locus(&self, p: u64) -> RegionDrawBoundary {
        // No covered locus after P: the iterator drained every remaining read.
        let q = self.next_covered_after(p)?;
        let i = self.first_start_after(q);
        let (r1, n1) = *self.starts.get(i)?;
        if n1 >= 2 {
            return Some(r1);
        }
        match self.starts.get(i + 1) {
            Some(&(r2, _)) => Some(r2),
            None => None,
        }
    }
}

/// One region's share of the stream: its boundary and the raw QD values (>= 35) that draw,
/// in emit order.
#[derive(Debug, Clone)]
pub struct RegionDraws {
    pub boundary: RegionDrawBoundary,
    pub qd: Vec<f64>,
}

/// Result of replaying one shard.
#[derive(Debug, Clone)]
pub struct ShardDrawReplay {
    /// Kept group offsets per high-depth start (see [`reservoir_draw`]).
    pub selection: Vec<Vec<usize>>,
    /// Jittered QD per region, parallel to [`RegionDraws::qd`].
    pub jittered_qd: Vec<Vec<f64>>,
    /// Generator state after the shard.
    pub rng_after: GatkJavaRng,
}

/// Downsampling with no QD draws in between (the first guess for a shard).
pub fn selection_without_qd(
    rng: &GatkJavaRng,
    groups: &[HighDepthStart],
    cap: usize,
) -> Vec<Vec<usize>> {
    let mut rng = rng.clone();
    groups
        .iter()
        .map(|g| reservoir_draw(g.end - g.begin, cap, &mut rng))
        .collect()
}

/// Replay one shard's draws in Java order: before each region's QD draws, every high-depth
/// start up to the region's boundary; the rest after the last region.
pub fn simulate_shard_draws(
    rng: &GatkJavaRng,
    groups: &[HighDepthStart],
    cap: usize,
    regions: &[RegionDraws],
) -> ShardDrawReplay {
    let mut rng = rng.clone();
    let mut selection = Vec::with_capacity(groups.len());
    let mut jittered_qd = Vec::with_capacity(regions.len());
    let mut gi = 0;
    for region in regions {
        while gi < groups.len() && region.boundary.is_none_or(|b| groups[gi].start_1based <= b) {
            let g = &groups[gi];
            selection.push(reservoir_draw(g.end - g.begin, cap, &mut rng));
            gi += 1;
        }
        jittered_qd.push(
            region
                .qd
                .iter()
                .map(|_| {
                    crate::annotator::plugins::qual_by_depth::IDEAL_HIGH_QD
                        + rng.next_gaussian()
                            * crate::annotator::plugins::qual_by_depth::JITTER_SIGMA
                })
                .collect(),
        );
    }
    for g in &groups[gi..] {
        selection.push(reservoir_draw(g.end - g.begin, cap, &mut rng));
    }
    ShardDrawReplay {
        selection,
        jittered_qd,
        rng_after: rng,
    }
}

/// Generator state before each region's QD draws in the replayed order (diagnostics:
/// `GATK_RS_RNG_CHECKPOINTS`, compared with Java's `Random` state before `callRegion`).
pub fn shard_checkpoints(
    rng: &GatkJavaRng,
    groups: &[HighDepthStart],
    cap: usize,
    regions: &[RegionDraws],
) -> Vec<(u64, bool)> {
    let mut rng = rng.clone();
    let mut out = Vec::with_capacity(regions.len());
    let mut gi = 0;
    for region in regions {
        while gi < groups.len() && region.boundary.is_none_or(|b| groups[gi].start_1based <= b) {
            let g = &groups[gi];
            let _ = reservoir_draw(g.end - g.begin, cap, &mut rng);
            gi += 1;
        }
        out.push(rng.debug_state());
        for _ in &region.qd {
            let _ = rng.next_gaussian();
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn geom(covered: &[(u64, u64)], starts: &[(u64, usize)]) -> ShardDrawGeometry {
        ShardDrawGeometry {
            covered: covered.to_vec(),
            starts: starts.to_vec(),
        }
    }

    #[test]
    fn boundary_is_first_start_after_next_covered_locus() {
        let g = geom(
            &[(100, 300)],
            &[(100, 3), (150, 2), (205, 4), (260, 1), (270, 60)],
        );
        // P=200 -> Q=201 -> R1=205 (4 reads)
        assert_eq!(g.boundary_for_poll_locus(200), Some(205));
        // P=250 -> Q=251 -> R1=260 has one read -> lookahead to R2=270
        assert_eq!(g.boundary_for_poll_locus(250), Some(270));
        // P=280 -> no later start: everything submitted
        assert_eq!(g.boundary_for_poll_locus(280), None);
    }

    #[test]
    fn uncovered_poll_locus_uses_next_covered_locus() {
        let g = geom(&[(100, 120), (400, 500)], &[(100, 2), (400, 2), (420, 2)]);
        // P=200 is uncovered -> Q=400 -> R1=420
        assert_eq!(g.boundary_for_poll_locus(200), Some(420));
    }

    #[test]
    fn replay_interleaves_groups_and_qd_draws() {
        let rng = GatkJavaRng::reset_gatk_default();
        let groups = vec![
            HighDepthStart {
                start_1based: 100,
                begin: 0,
                end: 60,
            },
            HighDepthStart {
                start_1based: 900,
                begin: 60,
                end: 120,
            },
        ];
        let regions = vec![RegionDraws {
            boundary: Some(500),
            qd: vec![40.0],
        }];
        let r = simulate_shard_draws(&rng, &groups, 50, &regions);
        // Same as drawing group 1, then one gaussian, then group 2 on one stream.
        let mut s = rng.clone();
        let g1 = reservoir_draw(60, 50, &mut s);
        let q = crate::annotator::plugins::qual_by_depth::IDEAL_HIGH_QD
            + s.next_gaussian() * crate::annotator::plugins::qual_by_depth::JITTER_SIGMA;
        let g2 = reservoir_draw(60, 50, &mut s);
        assert_eq!(r.selection, vec![g1, g2]);
        assert_eq!(r.jittered_qd, vec![vec![q]]);
        // Without the QD draw the second group differs.
        assert_ne!(selection_without_qd(&rng, &groups, 50)[1], r.selection[1]);
    }
}
