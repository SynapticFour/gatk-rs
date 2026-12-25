//! HaplotypeCaller engine: traversal scaffold + `callRegion` assembly + likelihoods.

use crate::active_region::{tile_closed_interval, TraversalTile, DEFAULT_TRAVERSAL_TILE_BP};
use crate::allele_filtering::{ensure_reference_haplotype, filter_assembly_and_likelihoods};
use crate::assembly_based_caller::{call_region_assemble, AssembleReadsArgs};
use crate::assembly_region_iterator::AssemblyRegion;
use crate::assembly_region_trimmer::{
    AssemblyRegionTrimmer, AssemblyRegionTrimmerConfig, TrimVariant,
};
use crate::assembly_result_set::AssemblyResultSet;
use crate::event_map::collect_variation_events;
use crate::genome_loc::GenomePosition;
use crate::genotyping::EmitMode;
use crate::given_alleles::{
    given_alleles_to_trim_variants, merge_given_alleles_into_assembly, GatkGivenAllele,
};
use crate::haplotype::Haplotype;
use crate::hc_genotyping_engine::{
    read_overlaps_variant, GenotypedSiteCall, HcGenotypingConfig, RegionGenotypeResult,
};
use crate::likelihood_engine::HcLikelihoodEngineConfig;
use crate::pileup_detection::PileupDetectionConfig;
use crate::read_assembly_filter::{filter_non_passing_reads, AssemblyReadFilterConfig};
use crate::read_event_discovery::{
    active_region_has_read_variation, supplement_assembly_events_from_reads,
    supplement_assembly_snps_from_reads, supplement_genotype_emit_events_from_reads,
};
use crate::read_model::ReadFilterParams;
use crate::read_pre_len::unclipped_read_length;
use crate::read_realignment::realign_reads_to_best_haplotype;
use crate::ref_confidence::{
    reference_model_for_no_variation_region, InactiveReferenceModelOutcome,
    ReferenceConfidenceConfig,
};
use crate::reference_context::ReferenceContext;
use gatk_common::{GatkError, GatkResult};
use gatk_core::reference::{IntervalSpec, ReferenceWindowCache, SequenceDictionary};
use std::path::Path;

#[cfg(test)]
#[path = "engine_call_region_audit.rs"]
mod call_region_audit;

#[cfg(test)]
pub use call_region_audit::{
    take_call_region_audit, AuditEvent, AuditTrimVar, CallRegionAuditSnap,
};

#[path = "engine_observe.rs"]
pub(crate) mod engine_observe;
use engine_observe::{
    apply_forensic_6r294_padded_span, capture_hap_list_stage, capture_hap_list_trim_span,
    capture_likelihood_pipeline_stage, capture_scored_likelihood_pipeline, capture_trim_calc,
    forensic_6r306_exclude_zero_row, forensic_6r306_note_pre_filter_reads,
    note_forensic_6r307_records, note_production_failed_mate_exclusion,
    observe_poorly_modeled_haplotypes, production_failed_mate_key, realign_observe_on,
    record_poorly_modeled_filter_read, record_poorly_modeled_hap_columns, record_realign_observe,
    snapshot_realign_orig, start_poorly_modeled_filter_pass,
};

/// Engine state after resolving intervals into traversal tiles.
/// # Invariants
/// `tiles` cover `interval_specs` as non-overlapping fixed-width closed intervals.
/// # Ownership
/// Owns resolved interval specs and traversal tiles; `call_region` takes external region/args.
/// # Mutation
/// Prepared once via [`Self::prepare_traversal`]; region calling does not mutate engine tiles.
/// # Biological assumptions
/// Scaffold for HC interval traversal; adaptive active regions come from the assembly-region iterator.
/// # Java equivalence
/// Rust-native engine shell; `call_region` targets GATK 4.4 `HaplotypeCallerEngine.callRegion`.
#[derive(Debug, Clone)]
pub struct HaplotypeCallerEngine {
    /// Original closed intervals (one entry per `-L` / genome segment).
    pub interval_specs: Vec<IntervalSpec>,
    /// Fixed-width tiles covering those intervals (scaffold for future active-region logic).
    pub tiles: Vec<TraversalTile>,
}

/// How closely `call_region` follows pinned GATK 4.4 `HaplotypeCallerEngine.callRegion`.
/// # Invariants
/// `StrictJava` is the default and only release-surface mode.
/// Parity/legacy modes require `cfg(test)` or `parity_harness` feature.
/// # Ownership
/// [`Copy`] enum on [`CallRegionArgs::mode`].
/// # Mutation
/// Fixed for each `call_region` invocation via args snapshot.
/// # Biological assumptions
/// Strict mode uses EventMap + hap CIGAR genotyping without read-bridge supplements.
/// # Java equivalence
/// Rust-native pipeline mode; `StrictJava` targets GATK 4.4 `HaplotypeCallerEngine.callRegion`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CallRegionMode {
    /// EventMap + hap CIGAR only; no read spine, harvest, P12 inject, or genotype/emit bridges.
    #[default]
    StrictJava,
    /// Transitional parity (narrow spine/harvest/cluster hooks) — test/comparison only.
    /// Sprint **L-4**: not on the release surface (needs `cfg(test)` or `--features parity_harness`).
    #[cfg(any(test, feature = "parity_harness"))]
    #[deprecated(
        note = "Use CallRegionArgs::strict_java() for production; parity_aligned() is for tests only"
    )]
    ParityAligned,
    /// N1 read-pileup supplements + legacy genotyping/emit bridges.
    #[cfg(any(test, feature = "parity_harness"))]
    LegacyReadBridges,
}

/// Arguments for [`HaplotypeCallerEngine::call_region`].
/// # Invariants
/// Sub-configs (`assemble`, `trimmer`, `likelihood`, `genotyping`) must be mutually consistent with [`Self::mode`].
/// Production default from [`Self::strict_java`] enables allele filtering and disables parity bridges.
/// # Ownership
/// Cloneable bundle of nested configs; borrows nothing across `call_region`.
/// # Mutation
/// Built once per region call; engine reads fields immutably during orchestration.
/// # Biological assumptions
/// Encodes full HC active-region pipeline: assemble → trim → PairHMM → genotype → emit.
/// # Java equivalence
/// Rust-native args aggregate mirroring GATK `HaplotypeCallerEngine.callRegion` parameter surface.
#[derive(Debug, Clone)]
pub struct CallRegionArgs {
    pub mode: CallRegionMode,
    pub assemble: AssembleReadsArgs,
    pub trimmer: AssemblyRegionTrimmerConfig,
    /// GATK `disableOptimizations` — when false, no-variation after trim skips genotyping.
    pub disable_optimizations: bool,
    pub likelihood: HcLikelihoodEngineConfig,
    pub compute_read_likelihoods: bool,
    pub genotyping: HcGenotypingConfig,
    pub run_genotyping: bool,
    /// GATK `filterNonPassingReads` before genotyping.
    pub read_filter: AssemblyReadFilterConfig,
    /// GATK `-alleles` / `addGivenAlleles` (applied after trim, before PairHMM).
    pub given_alleles: Vec<GatkGivenAllele>,
    /// A1 pileup-style read event supplement (strict gates).
    pub pileup_detection: PileupDetectionConfig,
    /// N1: `read_event_discovery` post-trim supplements (legacy / env only).
    pub enable_read_event_supplement: bool,
    /// GATK `AlleleFilteringHC.filterAlleles` before genotyping (parity default on).
    pub enable_allele_filtering: bool,
    /// P12 cluster `TTC/T` + `A/ATG` via ref-motif inject (`ensure_assembly_cluster_*`).
    pub enable_assembly_cluster_indel_inject: bool,
}

impl Default for CallRegionArgs {
    fn default() -> Self {
        Self::strict_java()
    }
}

impl CallRegionArgs {
    pub fn is_strict_java(&self) -> bool {
        self.mode == CallRegionMode::StrictJava
    }

    /// Prefer over raw mode checks when branching genotyping/emit behavior.
    #[inline]
    pub fn is_java_compatible(&self) -> bool {
        self.genotyping.is_java_compatible()
    }

    /// GATK 4.4 `callRegion` — single path, no parity bridges (see `PARITY_FREEZE.md`).
    pub fn strict_java() -> Self {
        let mut assemble = AssembleReadsArgs::default();
        assemble.pileup_detection = PileupDetectionConfig::gatk_haplotype_caller_defaults();
        assemble.strict_java_assembly = true;
        assemble.assembler.dangling_java_exact = true;
        Self {
            mode: CallRegionMode::StrictJava,
            assemble,
            trimmer: AssemblyRegionTrimmerConfig::gatk_defaults(),
            disable_optimizations: false,
            likelihood: HcLikelihoodEngineConfig::gatk_haplotype_caller_production(),
            compute_read_likelihoods: true,
            genotyping: HcGenotypingConfig::strict_java()
                .with_call_region_mode(CallRegionMode::StrictJava),
            run_genotyping: true,
            read_filter: AssemblyReadFilterConfig::gatk_defaults(),
            // H2-1: production ignores `GATK_RS_HC_GIVEN_VCF`; use CLI `-alleles` via `run.rs` only.
            given_alleles: Vec::new(),
            pileup_detection: PileupDetectionConfig::gatk_haplotype_caller_defaults(),
            enable_read_event_supplement: false,
            enable_allele_filtering: true,
            enable_assembly_cluster_indel_inject: false,
        }
    }

    /// Transitional parity: spine/harvest/cluster materialize (comparison only).
    /// Sprint **L-4**: `cfg(test)` or `--features parity_harness` only.
    #[cfg(any(test, feature = "parity_harness"))]
    #[deprecated(
        note = "Use CallRegionArgs::strict_java() for production; parity_aligned() is for tests only"
    )]
    #[allow(deprecated)]
    pub fn parity_aligned() -> Self {
        let given_alleles = crate::given_alleles::given_alleles_from_env();
        let mut assemble = AssembleReadsArgs::default();
        assemble.given_alleles = given_alleles.clone();
        assemble.strict_java_assembly = false;
        Self {
            mode: CallRegionMode::ParityAligned,
            assemble,
            trimmer: AssemblyRegionTrimmerConfig::gatk_defaults(),
            disable_optimizations: false,
            likelihood: HcLikelihoodEngineConfig::gatk_haplotype_caller_production(),
            compute_read_likelihoods: true,
            genotyping: HcGenotypingConfig::parity_aligned()
                .with_call_region_mode(CallRegionMode::ParityAligned),
            run_genotyping: true,
            read_filter: AssemblyReadFilterConfig::gatk_defaults(),
            given_alleles,
            pileup_detection: PileupDetectionConfig::gatk_haplotype_caller_defaults(),
            enable_read_event_supplement: Self::read_supplement_from_env(),
            enable_allele_filtering: true,
            enable_assembly_cluster_indel_inject:
                crate::read_event_discovery::assembly_cluster_inject_enabled(),
        }
    }

    /// Legacy N1 bridges until assembly/EventMap parity is complete.
    /// Sprint **L-4**: `cfg(test)` or `--features parity_harness` only.
    #[cfg(any(test, feature = "parity_harness"))]
    #[allow(deprecated)]
    pub fn legacy_read_bridges() -> Self {
        let mut args = Self::parity_aligned();
        args.mode = CallRegionMode::LegacyReadBridges;
        args.enable_read_event_supplement = true;
        args.enable_assembly_cluster_indel_inject = true;
        args.genotyping = HcGenotypingConfig::legacy_read_bridges()
            .with_call_region_mode(CallRegionMode::LegacyReadBridges);
        args.pileup_detection.enable_event_supplement = true;
        args
    }

    #[cfg(any(test, feature = "parity_harness"))]
    fn read_supplement_from_env() -> bool {
        crate::parity_harness::env_flag_true("GATK_RS_ENABLE_READ_SUPPLEMENT")
    }
}

/// GATK `EventMap.buildEventMapsForHaplotypes` + regen variation list before genotyping.
fn rebuild_variation_events_for_genotyping(
    assembly: &mut AssemblyResultSet,
    contig: &str,
    merge_read_supplements: bool,
    preserved_supplement: &[crate::event_map::VariationEvent],
    event_map_only: bool,
) {
    let (full_ref, full_pad) = assembly.event_map_reference();
    let prior = assembly.variation_events.clone();
    assembly.variation_events = crate::event_map_rebuild::rebuild_variation_events(
        &assembly.haplotypes,
        full_ref,
        full_pad,
        contig,
        assembly.max_mnp_distance(),
        &prior,
        preserved_supplement,
        crate::event_map_rebuild::RebuildVariationEventsOpts {
            event_map_only,
            merge_read_supplements,
        },
    );
}

fn union_genotyped_calls_into_variation_events(
    assembly: &mut AssemblyResultSet,
    calls: &[GenotypedSiteCall],
) {
    let mut events = assembly.variation_events.clone();
    for call in calls {
        if !events
            .iter()
            .any(|e| crate::read_event_discovery::events_match(e, &call.event))
        {
            // CLONE: needed because owned element into collection.
            events.push(call.event.clone());
        }
    }
    events.sort_by_key(|e| e.start_1based);
    events.dedup_by(|a, b| {
        a.start_1based == b.start_1based
            && a.ref_allele == b.ref_allele
            && a.alt_allele == b.alt_allele
    });
    assembly.variation_events = events;
}

pub use crate::region_read_likelihood::RegionReadLikelihood;

/// GATK `AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING`.
pub const GATK_MINIMUM_READ_LENGTH_AFTER_TRIMMING: usize = 10;

/// Drop reads shorter than Java `callRegion` stub removal after trim.
pub fn remove_read_stubs_after_trim(region: &mut AssemblyRegion) {
    region
        .reads
        .retain(|r| unclipped_read_length(r) >= GATK_MINIMUM_READ_LENGTH_AFTER_TRIMMING);
}

/// GATK `HaplotypeCallerEngine.callRegion` slice: assembly + optional PairHMM matrix.
/// # Invariants
/// `read_likelihoods` indices match `genotyping_reads` and assembly haplotypes when PairHMM ran.
/// `genotyped_calls` come from `assignGenotypeLikelihoods` when genotyping is enabled.
/// # Ownership
/// Owns assembly set, likelihood matrix, genotyping reads, and call lists for the region.
/// # Mutation
/// Built as the return value of `call_region`; consumers treat it as immutable.
/// # Biological assumptions
/// Full local-assembly + likelihood + genotype product for one assembly region.
/// # Java equivalence
/// GATK `HaplotypeCallerEngine.callRegion` outcomes (assembly + ReadLikelihoods + genotypes).
#[derive(Debug, Clone)]
pub struct CallRegionOutcome {
    pub assembly: AssemblyResultSet,
    pub read_likelihoods: Vec<RegionReadLikelihood>,
    /// Reads used for PairHMM + `retainEvidence` (post-trim / realign); indices match `read_likelihoods`.
    pub genotyping_reads: Vec<crate::shared_bam::SharedBamRecord>,
    /// Region-level summary (dominant REF/ALT haplotypes).
    pub genotype: Option<RegionGenotypeResult>,
    /// Per-site calls from `assignGenotypeLikelihoods` (Java path).
    pub genotyped_calls: Vec<GenotypedSiteCall>,
}

impl HaplotypeCallerEngine {
    /// Build traversal tiles from validated interval specs and the sequence dictionary.
    pub fn prepare_traversal(
        dictionary: &SequenceDictionary,
        interval_specs: Vec<IntervalSpec>,
        tile_bp: u64,
    ) -> GatkResult<Self> {
        if tile_bp == 0 {
            return Err(GatkError::argument("Traversal tile size must be >= 1"));
        }
        let mut tiles = Vec::new();
        for spec in &interval_specs {
            let (c, s, e) = spec.resolve_closed_ends(dictionary)?;
            tiles.extend(tile_closed_interval(&c, s, e, tile_bp));
        }
        Ok(Self {
            interval_specs,
            tiles,
        })
    }

    /// Same as [`Self::prepare_traversal`] with [`DEFAULT_TRAVERSAL_TILE_BP`].
    pub fn prepare_traversal_default(
        dictionary: &SequenceDictionary,
        interval_specs: Vec<IntervalSpec>,
    ) -> GatkResult<Self> {
        Self::prepare_traversal(dictionary, interval_specs, DEFAULT_TRAVERSAL_TILE_BP)
    }

    pub fn tile_count(&self) -> usize {
        self.tiles.len()
    }

    /// GATK4 `AssemblyRegionWalker.makeReadShards` — (`docs/ARCHITECTURE.md`): one shard per
    /// contig present in [`Self::interval_specs`], in sequence-dictionary order, with merged + padded spans.
    pub fn read_shards(
        &self,
        dictionary: &SequenceDictionary,
        assembly_region_padding: u64,
    ) -> GatkResult<Vec<crate::walker::ReadShard>> {
        crate::walker::make_read_shards(dictionary, &self.interval_specs, assembly_region_padding)
    }

    /// [`Self::read_shards`] using `AssemblyRegionArgumentCollection.DEFAULT_ASSEMBLY_REGION_PADDING` (100).
    pub fn read_shards_default_padding(
        &self,
        dictionary: &SequenceDictionary,
    ) -> GatkResult<Vec<crate::walker::ReadShard>> {
        self.read_shards(
            dictionary,
            crate::walker::GATK_DEFAULT_ASSEMBLY_REGION_PADDING,
        )
    }

    /// Same counts as Java `AssemblyRegionWalker.apply` + `HaplotypeCallerEngine.callRegion` branch
    /// ([`crate::walker_apply::WalkerApplyStats`]).
    pub fn walker_apply_stats(
        regions: &[crate::assembly_region_iterator::AssemblyRegion],
    ) -> crate::walker_apply::WalkerApplyStats {
        crate::walker_apply::WalkerApplyStats::from_regions(regions)
    }

    /// Full `AssemblyRegionWalker` traversal (all read shards → regions → apply stats).
    pub fn traverse_assembly_regions(
        &self,
        dictionary: &SequenceDictionary,
        reference_fasta: &std::path::Path,
        alignment_path: &std::path::Path,
        read_filters: &crate::read_model::ReadFilterParams,
        cfg: &crate::walker_traversal::WalkerTraversalConfig,
    ) -> GatkResult<crate::walker_traversal::WalkerTraversal> {
        crate::walker_traversal::traverse_assembly_region_walker(
            dictionary,
            &self.interval_specs,
            reference_fasta,
            alignment_path,
            read_filters,
            cfg,
        )
    }

    /// `HaplotypeCallerEngine.callRegion` — inactive → `None`; else assembly + PairHMM slice.
    ///
    /// Clones the region (cheap Arc read list) so dump/test callers can pass `&AssemblyRegion`.
    /// Production sequential walk uses [`Self::call_region_mut`] to avoid the Arc dual during finalize.
    pub fn call_region(
        region: &AssemblyRegion,
        dictionary: &SequenceDictionary,
        reference_fasta: &Path,
        args: &CallRegionArgs,
    ) -> GatkResult<Option<CallRegionOutcome>> {
        let mut owned = region.clone();
        Self::call_region_mut(&mut owned, dictionary, reference_fasta, args)
    }

    /// Like [`Self::call_region`] but takes `&mut` so assemble can `into_unique` without a
    /// second deep BAM copy when previous-region pins were cleared.
    /// GATK `HaplotypeCallerEngine.callRegion` without Rust-only hooks: assemble, trim on the
    /// assembled events, `trimTo`, read filter, PairHMM, realign, normalize/filter,
    /// `assignGenotypeLikelihoods`.
    fn call_region_gatk(
        region: &mut AssemblyRegion,
        dictionary: &SequenceDictionary,
        reference_fasta: &Path,
        args: &CallRegionArgs,
    ) -> GatkResult<Option<CallRegionOutcome>> {
        let mut ref_cache = ReferenceWindowCache::new(reference_fasta.to_path_buf(), 4);
        let mut assemble_args = args.assemble.clone();
        assemble_args.given_alleles = args.given_alleles.clone();
        assemble_args.pileup_detection = args.pileup_detection;
        assemble_args.strict_java_assembly = args.is_java_compatible();
        let Some(assembled) =
            call_region_assemble(region, dictionary, &mut ref_cache, &assemble_args)?
        else {
            return Ok(None);
        };
        let mut untrimmed = assembled.assembly;
        let assemble_finalized = assembled.finalized_reads;
        let apply_pad_u = untrimmed
            .haplotypes
            .iter()
            .find(|h| h.is_reference)
            .and_then(|h| h.genome_loc.map(|g| g.start_1based()))
            .unwrap_or_else(|| untrimmed.padded_reference_start_1based());
        let sw = &args.assemble.assembler.haplotype_to_reference_sw;
        if untrimmed.variation_events.is_empty() {
            crate::read_event_discovery::sync_assembly_events_from_haplotype_cigars_with_harvest(
                &mut untrimmed,
                &region.contig,
                sw,
                crate::read_event_discovery::SyncAssemblyOptions {
                    harvest_trim_snps: false,
                    strict_event_map_only: true,
                },
            );
        }
        let ref_ctx = ReferenceContext::from_interval(
            dictionary,
            &mut ref_cache,
            &region.contig,
            region.extended_start.get(),
            region.extended_end.get(),
        )?;
        // AssemblyRegionTrimmer.trim(region, allVariationEvents): assembled events + given alleles.
        let mut trim_variants: Vec<TrimVariant> = untrimmed
            .variation_events()
            .iter()
            .map(|e| TrimVariant {
                contig: e.contig.clone(),
                start: e.start_1based.get(),
                end: e.end_1based.get(),
                is_indel: e.is_indel(),
                ref_allele: e.ref_allele.clone(),
                alt_allele: e.alt_allele.clone(),
            })
            .collect();
        given_alleles_to_trim_variants(&args.given_alleles, &region.contig, &mut trim_variants);
        let trimmer = AssemblyRegionTrimmer::new(args.trimmer.clone(), dictionary, &region.contig);
        for h in &mut untrimmed.haplotypes {
            if h.cigar.is_none() && !h.bases.is_empty() {
                let mut c = crate::cigar::Cigar::new();
                c.push(h.bases.len(), crate::cigar::CigarOperator::Match);
                h.cigar = Some(c);
            }
        }
        crate::haplotype::Haplotype::tag_padded_reference_span(
            &mut untrimmed.haplotypes,
            apply_pad_u,
        );
        let trim_result = trimmer.trim(region, &trim_variants, Some(&ref_ctx));
        if !trim_result.variation_present && !args.disable_optimizations {
            return Ok(None);
        }
        let mut region_for_genotyping = AssemblyRegionTrimmer::apply_trim(region, &trim_result);
        remove_read_stubs_after_trim(&mut region_for_genotyping);
        let mut assembly = untrimmed.trim_to(&region_for_genotyping)?;
        ensure_reference_haplotype(&mut assembly.haplotypes);
        if !args.given_alleles.is_empty() {
            merge_given_alleles_into_assembly(&args.given_alleles, &mut assembly)?;
        }
        filter_non_passing_reads(&mut region_for_genotyping, &args.read_filter);
        if region_for_genotyping.reads.is_empty() && !args.disable_optimizations {
            return Ok(None);
        }
        let mut read_likelihoods = Vec::new();
        if args.compute_read_likelihoods {
            crate::smith_waterman::release_sw_tls_scratch();
            let (ll, scored) = compute_region_read_likelihoods(
                &region_for_genotyping,
                &assembly.haplotypes,
                &args.likelihood,
                false,
                Some(assemble_finalized),
            )?;
            read_likelihoods = ll;
            if !scored.is_empty() {
                region_for_genotyping.reads = scored;
            }
            let (_realigned, best_hap_per_read) = realign_reads_to_best_haplotype(
                region_for_genotyping.reads.as_mut_slice(),
                &assembly.haplotypes,
                &read_likelihoods,
                assembly.padded_reference_start_1based(),
                sw,
            )?;
            read_likelihoods = crate::read_realignment::change_evidence_to_best_haplotype(
                read_likelihoods,
                &best_hap_per_read,
            );
            if !read_likelihoods.is_empty() {
                apply_java_order_normalize_and_filter(
                    &mut read_likelihoods,
                    &assembly.haplotypes,
                    &region_for_genotyping.reads,
                    (region.start.get(), region.end.get()),
                );
            }
        }
        let genotyped_calls = if args.run_genotyping && !read_likelihoods.is_empty() {
            let calls =
                crate::hc_genotyping_engine::gatk_genotyping::assign_genotype_likelihoods_gatk(
                    &crate::hc_genotyping_engine::gatk_genotyping::GatkGenotypingInput {
                        likelihoods: &read_likelihoods,
                        reads: &region_for_genotyping.reads,
                        haplotypes: &assembly.haplotypes,
                        full_reference: assembly.reference_bases(),
                        full_reference_pad_1based: assembly.padded_reference_start_1based(),
                        active_start_1based: region_for_genotyping.start.get(),
                        active_end_1based: region_for_genotyping.end.get(),
                        contig: &region.contig,
                        max_mnp_distance: assembly.max_mnp_distance(),
                        config: &args.genotyping,
                    },
                );
            crate::hc_genotyping_engine::gatk_genotyping::to_genotyped_site_calls(
                &region.contig,
                calls,
            )
        } else {
            Vec::new()
        };
        if !genotyped_calls.is_empty() {
            union_genotyped_calls_into_variation_events(&mut assembly, &genotyped_calls);
        }
        Ok(Some(CallRegionOutcome {
            assembly,
            read_likelihoods,
            genotyping_reads: region_for_genotyping.reads.clone(),
            genotype: None,
            genotyped_calls,
        }))
    }

    pub fn call_region_mut(
        region: &mut AssemblyRegion,
        dictionary: &SequenceDictionary,
        reference_fasta: &Path,
        args: &CallRegionArgs,
    ) -> GatkResult<Option<CallRegionOutcome>> {
        Self::call_region_gatk(region, dictionary, reference_fasta, args)
    }

    /// Assembly-only hook (legacy parity name).
    /// Inactive `callRegion` → `referenceModelForNoVariation` (no assembly).
    pub fn call_region_inactive_reference(
        region: &AssemblyRegion,
        header: &rust_htslib::bam::HeaderView,
        dictionary: &SequenceDictionary,
        reference_fasta: &Path,
        emit_mode: EmitMode,
        read_filters: &ReadFilterParams,
        ref_confidence_config: &ReferenceConfidenceConfig,
    ) -> GatkResult<InactiveReferenceModelOutcome> {
        let mut ref_cache = ReferenceWindowCache::new(reference_fasta.to_path_buf(), 4);
        reference_model_for_no_variation_region(
            region,
            header,
            ref_confidence_config,
            read_filters,
            &mut ref_cache,
            dictionary,
            emit_mode,
        )
    }

    /// Assembly-only hook (legacy parity name).
    pub fn call_region_assemble(
        region: &AssemblyRegion,
        dictionary: &SequenceDictionary,
        reference_fasta: &Path,
        args: &AssembleReadsArgs,
    ) -> GatkResult<Option<AssemblyResultSet>> {
        let mut owned = region.clone();
        let mut ref_cache = ReferenceWindowCache::new(reference_fasta.to_path_buf(), 4);
        Ok(call_region_assemble(&mut owned, dictionary, &mut ref_cache, args)?.map(|a| a.assembly))
    }

    /// GATK `HaplotypeCallerEngine.shutdown` — native PairHMM teardown hook (J.1.2).
    pub fn shutdown() {
        // Native LIBS PairHMM has no persistent global state in gatk-rs yet.
    }
}

fn reads_overlapping_active_span(
    reads: &[crate::shared_bam::SharedBamRecord],
    active_start_1based: u64,
    active_end_1based: u64,
) -> Vec<crate::shared_bam::SharedBamRecord> {
    reads
        .iter()
        .filter(|r| read_overlaps_variant(r, active_start_1based, active_end_1based, 0))
        .cloned()
        .collect()
}

fn refresh_region_read_likelihoods(
    region: &AssemblyRegion,
    source_reads: &[crate::shared_bam::SharedBamRecord],
    haplotypes: &[Haplotype],
    padded_reference_start_1based: u64,
    config: &HcLikelihoodEngineConfig,
    sw: &crate::alignment::SwParameters,
    apply_normalize: bool,
) -> GatkResult<(
    Vec<RegionReadLikelihood>,
    Vec<crate::shared_bam::SharedBamRecord>,
)> {
    if haplotypes.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let mut work = region.clone();
    work.reads = reads_overlapping_active_span(source_reads, region.start.get(), region.end.get());
    if work.reads.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    // Refresh uses a different overlapping subset — re-finalize (no assemble buffer).
    let (ll, scored) =
        compute_region_read_likelihoods(&work, haplotypes, config, apply_normalize, None)?;
    if ll.is_empty() {
        return Ok((ll, work.reads));
    }
    let mut scored_reads = if !scored.is_empty() {
        scored
    } else {
        work.reads
    };
    let (_realigned, best_hap_per_read) = realign_reads_to_best_haplotype(
        scored_reads.as_mut_slice(),
        haplotypes,
        &ll,
        padded_reference_start_1based,
        sw,
    )?;
    let ll = crate::read_realignment::change_evidence_to_best_haplotype(ll, &best_hap_per_read);
    Ok((ll, scored_reads))
}

/// Java `normalizeLikelihoods` then `filterPoorlyModeledEvidence` on the current
/// haplotype columns. Reused after allele filter and after the last P12 refresh.
fn apply_java_order_normalize_and_filter(
    read_likelihoods: &mut Vec<RegionReadLikelihood>,
    haplotypes: &[Haplotype],
    reads: &[crate::shared_bam::SharedBamRecord],
    active_span: (u64, u64),
) {
    if read_likelihoods.is_empty() || haplotypes.is_empty() {
        return;
    }
    let norm_haps: Vec<usize> = (0..haplotypes.len()).collect();
    normalize_region_read_likelihoods(read_likelihoods, &norm_haps);
    capture_likelihood_pipeline_stage("normalize", read_likelihoods, haplotypes);
    observe_poorly_modeled_haplotypes(haplotypes);
    // Java drops poorly modeled reads even when that leaves none.
    *read_likelihoods =
        filter_normalized_region_read_likelihoods(read_likelihoods, reads, Some(active_span));
    capture_likelihood_pipeline_stage("filter", read_likelihoods, haplotypes);
}

/// GATK `--phred-scaled-global-read-mismapping-rate` default 45 → log10 error prob.
const LOG10_GLOBAL_READ_MISMATCHING_RATE: f64 = -4.5;
const EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;
const READ_DISQUALIFICATION_LOG10_PER_ERROR: f64 = -4.0;

/// Per-read max log10 likelihood in one pass (O(|LL|), not O(R²H)).
fn best_ll_per_read(ll: &[RegionReadLikelihood]) -> Vec<f64> {
    let max_read = ll.iter().map(|e| e.read_index.get()).max().unwrap_or(0);
    let mut best = vec![f64::NEG_INFINITY; max_read + 1];
    for e in ll {
        let i = e.read_index.get();
        if e.log10_likelihood > best[i] {
            best[i] = e.log10_likelihood;
        }
    }
    best
}

fn compact_likelihoods_for_kept_reads(
    ll: &[RegionReadLikelihood],
    keep: &[bool],
) -> Vec<RegionReadLikelihood> {
    ll.iter()
        .filter(|e| keep.get(e.read_index.get()).copied().unwrap_or(false))
        .cloned()
        .collect()
}

/// Java `ReadLikelihoodCalculationEngine.log10MinTrueLikelihood` (capLikelihoods=true).
fn log10_min_true_likelihood_for_read(read_len: usize) -> f64 {
    let max_errors = (read_len as f64 * EXPECTED_ERROR_RATE_PER_BASE)
        .ceil()
        .min(2.0);
    max_errors * READ_DISQUALIFICATION_LOG10_PER_ERROR
}

/// Hap indices eligible for PairHMM normalize max (drop spillover alts far longer than ref).
fn pairhmm_eligible_haplotype_indices(haplotypes: &[Haplotype]) -> Vec<usize> {
    // GATK scores every haplotype.
    (0..haplotypes.len()).collect()
}

/// Java `AlleleLikelihoods.normalizeLikelihoods` per read (symmetric ref allowed).
fn normalize_region_read_likelihoods(
    ll: &mut [RegionReadLikelihood],
    eligible_hap_indices: &[usize],
) {
    if ll.is_empty() {
        return;
    }
    let max_read = ll.iter().map(|e| e.read_index.get()).max().unwrap_or(0);
    let max_hap = ll
        .iter()
        .map(|e| e.haplotype_index.get())
        .max()
        .unwrap_or(0);
    let mut eligible = vec![false; max_hap + 1];
    for &i in eligible_hap_indices {
        if i < eligible.len() {
            eligible[i] = true;
        }
    }
    let mut best = vec![f64::NEG_INFINITY; max_read + 1];
    for entry in ll.iter() {
        if eligible
            .get(entry.haplotype_index.get())
            .copied()
            .unwrap_or(false)
            && entry.log10_likelihood > best[entry.read_index.get()]
        {
            best[entry.read_index.get()] = entry.log10_likelihood;
        }
    }
    for entry in ll.iter() {
        let i = entry.read_index.get();
        if !best[i].is_finite() && entry.log10_likelihood > best[i] {
            best[i] = entry.log10_likelihood;
        }
    }
    for entry in ll.iter_mut() {
        let b = best[entry.read_index.get()];
        if !b.is_finite() {
            continue;
        }
        let floor = b + LOG10_GLOBAL_READ_MISMATCHING_RATE;
        if entry.log10_likelihood < floor {
            entry.log10_likelihood = floor;
        }
    }
}

/// Java `AlleleLikelihoods.filterPoorlyModeledEvidence` (static threshold, dynamic off).
fn filter_poorly_modeled_region_read_likelihoods<
    R: std::borrow::Borrow<rust_htslib::bam::Record>,
>(
    ll: &[RegionReadLikelihood],
    reads: &[R],
    _active_span: Option<(u64, u64)>,
) -> Vec<RegionReadLikelihood> {
    if ll.is_empty() {
        return Vec::new();
    }
    let observe_pass = start_poorly_modeled_filter_pass();
    record_poorly_modeled_hap_columns(observe_pass);
    let best = best_ll_per_read(ll);
    let mut keep = vec![false; best.len()];
    for (read_idx, &best_ll) in best.iter().enumerate() {
        let Some(rec) = reads.get(read_idx) else {
            continue;
        };
        let rec = rec.borrow();
        let qual_len = rec.qual().len().max(1);
        let threshold = log10_min_true_likelihood_for_read(qual_len);
        let java_equiv_keep = best_ll.is_finite() && best_ll >= threshold;
        // Java keeps exactly the reads that pass the static threshold. (The marginal P12
        // upstream / sparse soft-clip retains that used to sit here kept reads Java drops.)
        let retain = java_equiv_keep;
        record_poorly_modeled_filter_read(
            observe_pass,
            ll,
            rec,
            read_idx,
            best_ll,
            threshold,
            java_equiv_keep,
            retain,
        );
        if retain {
            keep[read_idx] = true;
        }
    }
    compact_likelihoods_for_kept_reads(ll, &keep)
}

fn filter_normalized_region_read_likelihoods<R: std::borrow::Borrow<rust_htslib::bam::Record>>(
    ll: &[RegionReadLikelihood],
    reads: &[R],
    active_span: Option<(u64, u64)>,
) -> Vec<RegionReadLikelihood> {
    // Java `filterPoorlyModeledEvidence`: the reads that pass, nothing more (no fallbacks).
    filter_poorly_modeled_region_read_likelihoods(ll, reads, active_span)
}

fn post_process_pairhmm_likelihoods<R: std::borrow::Borrow<rust_htslib::bam::Record>>(
    mut ll: Vec<RegionReadLikelihood>,
    reads: &[R],
    haplotypes: &[Haplotype],
    apply_normalize: bool,
    active_span: Option<(u64, u64)>,
) -> Vec<RegionReadLikelihood> {
    let _prof = crate::hc_profile::begin(crate::hc_profile::Stage::LikelihoodProcessing);
    if !apply_normalize {
        // strict_java: normalize + filter after allele filtering (Java order).
        return ll;
    }
    let eligible = pairhmm_eligible_haplotype_indices(haplotypes);
    normalize_region_read_likelihoods(&mut ll, &eligible);
    observe_poorly_modeled_haplotypes(haplotypes);
    filter_normalized_region_read_likelihoods(&ll, reads, active_span)
}

#[path = "engine_likelihoods.rs"]
mod engine_likelihoods;
use engine_likelihoods::compute_region_read_likelihoods;

#[cfg(test)]
#[path = "engine_pairhmm_post_process_tests.rs"]
mod pairhmm_post_process_tests;
