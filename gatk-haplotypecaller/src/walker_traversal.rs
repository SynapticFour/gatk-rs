//! GATK4 `AssemblyRegionWalker#traverse` orchestration.
//! Chains B.1 read shards → B.2 [`AssemblyRegionIterator`] → B.3 [`WalkerApplyStats`].

use crate::assembly_region_iterator::{
    AssemblyRegion, AssemblyRegionIterator, AssemblyRegionIteratorConfig,
};
use crate::feature_context::FeatureDataSources;
use crate::read_downsample::{GatkJavaRng, PositionalDownsamplerConfig};
use crate::read_model::ReadFilterParams;
use crate::read_transformer::{apply_shard_read_pipeline, ShardReadPipelineConfig};
use crate::walker::{make_read_shards, ReadShard};
use crate::walker_apply::WalkerApplyStats;
use gatk_common::GatkResult;
use gatk_core::reference::{IntervalSpec, SequenceDictionary};
use std::path::Path;

/// Walker-level configuration (shard padding + iterator + optional downsampling).
/// # Invariants
/// `assembly_region_padding` equals iterator `assemblyRegionExtension` in GATK defaults helper.
/// Shard pipeline and downsample configs stay consistent when using production preset.
/// # Ownership
/// Owns nested iterator, pipeline, and optional feature source handles.
/// # Mutation
/// Immutable for a traversal pass; regions and stats are output separately.
/// # Biological assumptions
/// Padding/extension must cover reads influencing activity and assembly near interval edges.
/// # Java equivalence
/// GATK `AssemblyRegionWalker` + `AssemblyRegionArgumentCollection` + HC read-transform/downsample hooks.
#[derive(Debug, Clone)]
pub struct WalkerTraversalConfig {
    pub assembly_region_padding: u64,
    pub iterator: AssemblyRegionIteratorConfig,
    pub downsample: PositionalDownsamplerConfig,
    /// Pre/post transform + downsampling order for shard record load (B.4).
    pub shard_pipeline: ShardReadPipelineConfig,
    /// GATK `assemblyRegionArgs.forceActive` (applied when building iterator config).
    pub force_active: bool,
    pub feature_sources: Option<FeatureDataSources>,
    /// GATK `shouldTrackPileupsForAssemblyRegions`.
    pub track_pileups: bool,
}

impl WalkerTraversalConfig {
    /// GATK uses the same value for read-shard padding and `assemblyRegionExtension` on the iterator.
    pub fn gatk_haplotype_caller_defaults(padding: u64) -> Self {
        let mut iterator = AssemblyRegionIteratorConfig::gatk_haplotype_caller_defaults();
        iterator.assembly_region_extension = padding.min(u32::MAX as u64) as u32;
        Self {
            assembly_region_padding: padding,
            iterator,
            downsample: PositionalDownsamplerConfig::disabled(),
            shard_pipeline: ShardReadPipelineConfig::parity_l1_goldens(),
            force_active: false,
            feature_sources: None,
            track_pileups: false,
        }
    }

    /// HC production defaults: IUPAC pre-transform, filter, positional DS cap 50 (B.4.1–B.4.3).
    pub fn gatk_haplotype_caller_production(padding: u64) -> Self {
        let mut cfg = Self::gatk_haplotype_caller_defaults(padding);
        let pipeline = ShardReadPipelineConfig::gatk_haplotype_caller_production();
        cfg.downsample = pipeline.downsample;
        cfg.shard_pipeline = pipeline;
        cfg
    }
}

/// Regions emitted for one B.1 [`ReadShard`].
/// # Invariants
/// `regions` preserves iterator emission order for the shard's padded spans.
/// `shard` metadata matches the shard used to load reads and build the iterator.
/// # Ownership
/// Owns shard copy and full region vector including embedded reads.
/// # Mutation
/// Immutable traversal result per shard after drain completes.
/// # Biological assumptions
/// None documented (structural walker output).
/// # Java equivalence
/// GATK per-shard assembly region list from `AssemblyRegionIterator`.
#[derive(Debug, Clone)]
pub struct WalkerShardTraversal {
    pub shard: ReadShard,
    pub regions: Vec<AssemblyRegion>,
}

/// Full walker pass over all shards for the given intervals.
/// # Invariants
/// `apply_stats.total_apply` equals the sum of regions across all shards when built via
/// [`traverse_assembly_region_walker`].
/// Shard order follows reference dictionary among contigs in user intervals.
/// # Ownership
/// Owns shard traversals and aggregate apply stats.
/// # Mutation
/// Immutable result of a complete walker traversal.
/// # Biological assumptions
/// None documented (orchestration container).
/// # Java equivalence
/// GATK `AssemblyRegionWalker#traverse` over all read shards.
#[derive(Debug, Clone)]
pub struct WalkerTraversal {
    pub shards: Vec<WalkerShardTraversal>,
    pub apply_stats: WalkerApplyStats,
}

/// Drain all assembly regions for one shard (shared by parity dumps and traversal).
pub fn drain_assembly_regions_for_shard(
    shard: &ReadShard,
    dictionary: &SequenceDictionary,
    reference_fasta: &Path,
    alignment_path: &Path,
    read_filters: &ReadFilterParams,
    iterator_cfg: &AssemblyRegionIteratorConfig,
    shard_pipeline: &ShardReadPipelineConfig,
    rng: &mut GatkJavaRng,
) -> GatkResult<Vec<AssemblyRegion>> {
    let (header, mut records) =
        crate::assembly_region_iterator::load_records_for_shard_raw(alignment_path, shard)?;
    apply_shard_read_pipeline(
        &mut records,
        Some(&header),
        read_filters,
        shard_pipeline,
        rng,
    )?;
    let mut iter = AssemblyRegionIterator::try_new(
        shard,
        dictionary,
        reference_fasta,
        records,
        header,
        *read_filters,
        iterator_cfg.clone(),
    )?;
    let mut out = Vec::new();
    while let Some(r) = iter.next_region()? {
        out.push(r);
    }
    Ok(out)
}

/// `AssemblyRegionWalker` over `interval_specs`: one iterator pass per dictionary-order shard.
pub fn traverse_assembly_region_walker(
    dictionary: &SequenceDictionary,
    interval_specs: &[IntervalSpec],
    reference_fasta: &Path,
    alignment_path: &Path,
    read_filters: &ReadFilterParams,
    cfg: &WalkerTraversalConfig,
) -> GatkResult<WalkerTraversal> {
    let read_shards = make_read_shards(dictionary, interval_specs, cfg.assembly_region_padding)?;
    let mut iterator_cfg = cfg.iterator.clone();
    iterator_cfg.force_active = cfg.force_active;
    iterator_cfg.feature_sources = cfg.feature_sources.clone();
    iterator_cfg.track_pileups = cfg.track_pileups;
    let mut per_shard = Vec::with_capacity(read_shards.len());
    let mut apply_stats = WalkerApplyStats::default();
    for shard in &read_shards {
        // Same process Random as QualByDepth. Lock only covers reservoir draws;
        // annotation jitter runs later and must be able to lock this mutex.
        let regions = crate::annotator::plugins::qual_by_depth::with_process_qd_rng(|rng| {
            drain_assembly_regions_for_shard(
                shard,
                dictionary,
                reference_fasta,
                alignment_path,
                read_filters,
                &iterator_cfg,
                &cfg.shard_pipeline,
                rng,
            )
        })?;
        // R4-1: accumulate stats without cloning region.reads (was O(regions) BAM clones).
        let shard_stats = WalkerApplyStats::from_regions(&regions);
        apply_stats.total_apply += shard_stats.total_apply;
        apply_stats.inactive_fast_path += shard_stats.inactive_fast_path;
        apply_stats.active_full += shard_stats.active_full;
        per_shard.push(WalkerShardTraversal {
            // CLONE: needed because shard owned by parallel/worker task.
            shard: shard.clone(),
            regions,
        });
    }
    Ok(WalkerTraversal {
        shards: per_shard,
        apply_stats,
    })
}

/// All [`AssemblyRegion`] values in shard order (clones; prefer [`into_assembly_regions`] in production).
pub fn flatten_assembly_regions(walk: &WalkerTraversal) -> Vec<AssemblyRegion> {
    walk.shards
        .iter()
        .flat_map(|s| s.regions.iter().cloned())
        .collect()
}

/// Stream assembly regions shard-by-shard, invoking `on_region` as each region is finalized.
///
/// Unlike [`collect_assembly_regions`] / [`into_assembly_regions`], this does **not** retain
/// prior regions (and their owned BAM record clones) for the whole interval — peak memory stays
/// near one shard's `all_records` plus the in-flight region(s) the callback holds.
///
/// Peak-RSS: clears the iterator's previous-region Arc pin before the callback so
/// `finalizeRegion` can `into_unique` without a second deep BAM copy, then commits the
/// region's reads afterward for GATK overlap reuse on the next fill.
pub fn for_each_assembly_region<F>(
    dictionary: &SequenceDictionary,
    interval_specs: &[IntervalSpec],
    reference_fasta: &Path,
    alignment_path: &Path,
    read_filters: &ReadFilterParams,
    cfg: &WalkerTraversalConfig,
    mut on_region: F,
) -> GatkResult<()>
where
    F: FnMut(usize, &mut AssemblyRegion) -> GatkResult<()>,
{
    let read_shards = make_read_shards(dictionary, interval_specs, cfg.assembly_region_padding)?;
    let mut iterator_cfg = cfg.iterator.clone();
    iterator_cfg.force_active = cfg.force_active;
    iterator_cfg.feature_sources = cfg.feature_sources.clone();
    iterator_cfg.track_pileups = cfg.track_pileups;
    let mut region_index = 0usize;
    for shard in &read_shards {
        let (header, mut records) =
            crate::assembly_region_iterator::load_records_for_shard_raw(alignment_path, shard)?;
        // Release the process RNG before `on_region`: merge-time QualByDepth locks it.
        crate::annotator::plugins::qual_by_depth::with_process_qd_rng(|rng| {
            apply_shard_read_pipeline(
                &mut records,
                Some(&header),
                read_filters,
                &cfg.shard_pipeline,
                rng,
            )
        })?;
        let mut iter = AssemblyRegionIterator::try_new(
            shard,
            dictionary,
            reference_fasta,
            records,
            header,
            *read_filters,
            iterator_cfg.clone(),
        )?;
        while let Some(mut region) = iter.next_region()? {
            // Drop fill-time previous pin so region.reads are uniquely owned during callRegion.
            iter.clear_previous_region_reads();
            on_region(region_index, &mut region)?;
            iter.commit_previous_region_reads(std::mem::take(&mut region.reads));
            region_index += 1;
        }
    }
    Ok(())
}

/// Receiver of one shard's regions for [`for_each_assembly_region_interleaved`].
///
/// A shard may be walked more than once: each attempt hands over its regions, then either
/// [`Self::commit_shard`] or [`Self::discard_shard`] is called.
pub trait InterleavedRegionSink {
    /// One region of the current shard attempt.
    fn region(&mut self, region_index: usize, region: &mut AssemblyRegion) -> GatkResult<()>;
    /// Every region of the attempt has been handed over. Finish them and return, for each
    /// region with QD draws, its index and the raw QD values (>= 35) that draw, in emit order.
    fn shard_qd_draws(&mut self) -> GatkResult<Vec<(usize, Vec<f64>)>>;
    /// Keep the attempt; `jittered[i]` replaces the values of entry `i` of
    /// [`Self::shard_qd_draws`].
    fn commit_shard(&mut self, jittered: Vec<Vec<f64>>) -> GatkResult<()>;
    /// Drop the attempt; the shard is walked again with another downsampling selection.
    fn discard_shard(&mut self);
}

/// Upper bound on walks per shard while the downsampling selection settles.
const MAX_SHARD_ATTEMPTS: usize = 64;

/// [`for_each_assembly_region`] with Java's single `Utils.getRandomGenerator()` order
/// ([`crate::rng_interleave`]): positional downsampling and `fixTooHighQD` draw from one
/// stream, interleaved as GATK's lazy read pull does. A shard is walked with a guessed
/// selection for its high-depth starts, its draws are replayed in Java order, and the walk
/// is repeated with the replayed selection until both agree.
pub fn for_each_assembly_region_interleaved(
    dictionary: &SequenceDictionary,
    interval_specs: &[IntervalSpec],
    reference_fasta: &Path,
    alignment_path: &Path,
    read_filters: &ReadFilterParams,
    cfg: &WalkerTraversalConfig,
    sink: &mut dyn InterleavedRegionSink,
) -> GatkResult<()> {
    use crate::annotator::plugins::qual_by_depth::with_process_qd_rng;
    use crate::read_downsample::{apply_downsample_selection, high_depth_starts};
    use crate::rng_interleave::{
        selection_without_qd, simulate_shard_draws, RegionDraws, ShardDrawGeometry,
    };

    let read_shards = make_read_shards(dictionary, interval_specs, cfg.assembly_region_padding)?;
    let mut iterator_cfg = cfg.iterator.clone();
    iterator_cfg.force_active = cfg.force_active;
    iterator_cfg.feature_sources = cfg.feature_sources.clone();
    iterator_cfg.track_pileups = cfg.track_pileups;
    let ds = &cfg.shard_pipeline.downsample;
    let cap = if ds.non_random_downsampling_mode {
        0
    } else {
        ds.max_reads_per_alignment_start as usize
    };
    let mut pipeline = cfg.shard_pipeline.clone();
    if cap > 0 {
        pipeline.downsample = PositionalDownsamplerConfig::disabled();
    }
    let mut region_index = 0usize;
    for shard in &read_shards {
        let (header, mut records) =
            crate::assembly_region_iterator::load_records_for_shard_raw(alignment_path, shard)?;
        // Filters / transforms draw nothing; with `cap == 0` a non-random downsampler may
        // still run here (it draws nothing either).
        with_process_qd_rng(|rng| {
            apply_shard_read_pipeline(&mut records, Some(&header), read_filters, &pipeline, rng)
        })?;
        // The downsampler sees the shard's read stream: reads overlapping its padded spans.
        records.retain(|r| {
            shard.padded_spans.iter().any(|&(rs, re)| {
                crate::read_binding::record_overlaps_closed_interval_1based(
                    r,
                    &header,
                    &shard.contig,
                    rs,
                    re,
                    read_filters,
                )
            })
        });
        let groups = if cap > 0 {
            high_depth_starts(&records, &header, cap)
        } else {
            Vec::new()
        };
        if std::env::var_os("GATK_RS_DOWNSAMPLE_TRACE").is_some() {
            // Shard read stream as the downsampler sees it: starts with >= 40 reads.
            eprintln!(
                "dsshard\t{}\t{:?}\treads={}\tgroups={}",
                shard.contig,
                shard.padded_spans,
                records.len(),
                groups.len()
            );
            let mut i = 0;
            while i < records.len() {
                let mut j = i + 1;
                while j < records.len()
                    && crate::read_downsample::compare_read_coordinates_java(
                        &records[i],
                        &records[j],
                        &header,
                    ) == 0
                {
                    j += 1;
                }
                if j - i >= 40 {
                    eprintln!(
                        "dsstart\t{}\t{}\t{}",
                        shard.contig,
                        records[i].pos() + 1,
                        j - i
                    );
                }
                i = j;
            }
        }
        let geometry = (!groups.is_empty()).then(|| ShardDrawGeometry::from_records(&records));
        let rng0 = with_process_qd_rng(|rng| rng.clone());
        let mut selection = selection_without_qd(&rng0, &groups, cap);
        let first_index = region_index;
        for attempt in 0..MAX_SHARD_ATTEMPTS {
            let shard_records = apply_downsample_selection(records.clone(), &groups, &selection);
            let mut iter = AssemblyRegionIterator::try_new(
                shard,
                dictionary,
                reference_fasta,
                shard_records,
                header.clone(),
                *read_filters,
                iterator_cfg.clone(),
            )?;
            region_index = first_index;
            let mut boundaries = std::collections::HashMap::new();
            let mut spans: Vec<(usize, String, u64, u64, bool)> = Vec::new();
            while let Some(mut region) = iter.next_region()? {
                spans.push((
                    region_index,
                    region.contig.to_string(),
                    region.start.get(),
                    region.end.get(),
                    region.is_active,
                ));
                iter.clear_previous_region_reads();
                let boundary = match (&geometry, iter.last_poll_locus()) {
                    (Some(g), Some(p)) => g.boundary_for_poll_locus(p),
                    _ => None,
                };
                // GATK `AssemblyRegionIterator.next()` returns region N only after
                // `loadNextAssemblyRegion()` has loaded region N+1, so the reads pulled (and
                // downsampled) before `callRegion(N)` reach the poll locus of region N+1.
                if region_index > first_index {
                    boundaries.insert(region_index - 1, boundary);
                }
                sink.region(region_index, &mut region)?;
                iter.commit_previous_region_reads(std::mem::take(&mut region.reads));
                region_index += 1;
            }
            // The last region's `next()` found no further region: the locus iterator and the
            // reads under it were drained before its `callRegion`.
            if region_index > first_index {
                boundaries.insert(region_index - 1, None);
            }
            let qd_pairs = sink.shard_qd_draws()?;
            let draws: Vec<RegionDraws> = qd_pairs
                .iter()
                .map(|(idx, qd)| RegionDraws {
                    boundary: boundaries.get(idx).copied().flatten(),
                    qd: qd.clone(),
                })
                .collect();
            let replay = simulate_shard_draws(&rng0, &groups, cap, &draws);
            let settled = replay.selection == selection;
            if (settled || attempt + 1 == MAX_SHARD_ATTEMPTS)
                && std::env::var_os("GATK_RS_RNG_CHECKPOINTS").is_some()
            {
                let qd_by_index: std::collections::HashMap<usize, &Vec<f64>> =
                    qd_pairs.iter().map(|(i, q)| (*i, q)).collect();
                let all: Vec<RegionDraws> = spans
                    .iter()
                    .map(|(idx, ..)| RegionDraws {
                        boundary: boundaries.get(idx).copied().flatten(),
                        qd: qd_by_index
                            .get(idx)
                            .map(|v| (*v).clone())
                            .unwrap_or_default(),
                    })
                    .collect();
                let cps = crate::rng_interleave::shard_checkpoints(&rng0, &groups, cap, &all);
                for ((_, contig, start, end, active), (seed, spare)) in spans.iter().zip(cps) {
                    if *active {
                        eprintln!("rng\t{contig}\t{start}\t{end}\t{seed}\t{spare}");
                    }
                }
            }
            if settled || attempt + 1 == MAX_SHARD_ATTEMPTS {
                if !settled {
                    eprintln!(
                        "gatk-rs: downsampling selection for {}:{:?} did not settle after {} walks",
                        shard.contig, shard.padded_spans, MAX_SHARD_ATTEMPTS
                    );
                }
                sink.commit_shard(replay.jittered_qd)?;
                with_process_qd_rng(|rng| *rng = replay.rng_after);
                break;
            }
            sink.discard_shard();
            selection = replay.selection;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::walker::GATK_DEFAULT_ASSEMBLY_REGION_PADDING;
    use gatk_core::reference::parse_intervals_cli_string;

    #[test]
    fn traversal_matches_direct_drain_on_chr1_fixture() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../parity/fixtures");
        let ref_fa = root.join("reference.fa");
        let bam = root.join("sample.bam");
        let dict = SequenceDictionary::from_fasta_path(&ref_fa).unwrap();
        let specs = parse_intervals_cli_string(&dict, "chr1:5-15").unwrap();
        let filters = ReadFilterParams::default();
        let iter_cfg = AssemblyRegionIteratorConfig::gatk_haplotype_caller_defaults();
        let pipeline = ShardReadPipelineConfig::parity_l1_goldens();
        let shards = make_read_shards(&dict, &specs, GATK_DEFAULT_ASSEMBLY_REGION_PADDING).unwrap();
        assert_eq!(shards.len(), 1);
        let mut rng = crate::read_downsample::GatkJavaRng::reset_gatk_default();
        let direct = drain_assembly_regions_for_shard(
            &shards[0], &dict, &ref_fa, &bam, &filters, &iter_cfg, &pipeline, &mut rng,
        )
        .unwrap();
        let walk = traverse_assembly_region_walker(
            &dict,
            &specs,
            &ref_fa,
            &bam,
            &filters,
            &WalkerTraversalConfig::gatk_haplotype_caller_defaults(
                GATK_DEFAULT_ASSEMBLY_REGION_PADDING,
            ),
        )
        .unwrap();
        assert_eq!(walk.shards.len(), 1);
        assert_eq!(walk.shards[0].regions, direct);
        assert_eq!(walk.apply_stats, WalkerApplyStats::from_regions(&direct));
    }
}
