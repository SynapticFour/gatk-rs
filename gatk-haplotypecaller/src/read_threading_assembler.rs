//! GATK `ReadThreadingAssembler` production path on [`crate::assembly::AssemblyGraph`].

use crate::alignment::SwParameters;
use crate::assembly::{
    AssemblyGraph, AssemblyGraphParams, AssemblyGraphPruningParams, AssemblyRead,
};
use crate::assembly_dangling_recovery::{DanglingRecoveryParams, DanglingRecoverySwParams};
use crate::assembly_events::refresh_alt_haplotype_indel_cigars;
use crate::cigar::{Cigar, CigarOperator};
use crate::event_map::EventMap;
use crate::haplotype::{HapSeqSet, Haplotype};
use crate::kbest_haplotype::{find_best_haplotypes_for_assembly, KBestPath};
use crate::read_threading_graph::{
    assembly_graph_from_ref_and_reads_threading_with_summary, reference_has_non_unique_kmers,
};
use crate::seq_graph::{SeqGraph, SeqGraphCleanupStatus};
use crate::seq_kbest_haplotype::find_best_haplotypes_seq_graph;
use gatk_common::GatkResult;
use std::collections::HashSet;

pub const DEFAULT_NUM_BEST_HAPLOTYPES_PER_GRAPH: usize = 128;
pub const MIN_HAPLOTYPE_REFERENCE_LENGTH: usize = 30;

fn cigar_refresh_pad(args: &ReadThreadingAssemblerArgs) -> u64 {
    args.padded_reference_start_1based.unwrap_or(1)
}

/// GATK `createGraph` for each entry in `kmerSizes`: `allowLowComplexityGraphs` = `dontIncreaseKmerSizesForCycles`.
fn allow_low_complexity_configured_kmer(args: &ReadThreadingAssemblerArgs) -> bool {
    args.dont_increase_kmer_sizes_for_cycles || args.allow_low_complexity_graphs
}

/// GATK `createGraph` for each entry in `kmerSizes`: `allowNonUniqueKmersInRef` from assembler args only.
fn allow_non_unique_configured_kmer(args: &ReadThreadingAssemblerArgs) -> bool {
    args.allow_non_unique_kmers_in_ref
}

/// GATK expanded-kmer loop: both flags use `lastAttempt` on the final iteration.
pub(crate) fn allow_low_complexity_expanded_kmer(
    args: &ReadThreadingAssemblerArgs,
    is_last_expanded_attempt: bool,
) -> bool {
    is_last_expanded_attempt
        || args.dont_increase_kmer_sizes_for_cycles
        || args.allow_low_complexity_graphs
}

pub(crate) fn allow_non_unique_expanded_kmer(
    args: &ReadThreadingAssemblerArgs,
    is_last_expanded_attempt: bool,
) -> bool {
    is_last_expanded_attempt || args.allow_non_unique_kmers_in_ref
}

/// GATK `ReadThreadingAssembler` + `ReadThreadingAssemblerArgumentCollection` defaults.
/// # Invariants
/// `kmer_sizes` are tried in order; expanded attempts may relax non-unique / low-complexity gates.
/// `num_best_haplotypes_per_graph` caps KBest extraction per graph (default 128).
/// # Ownership
/// [`Clone`] args bundle SW parameters, optional scoring context, and k-mer size list.
/// # Mutation
/// Immutable per assembly invocation; local clones may disable dangling for audits.
/// # Biological assumptions
/// Read threading de Bruijn graphs recover local haplotypes from overlapping Illumina reads.
/// # Java equivalence
/// GATK `ReadThreadingAssembler` + `ReadThreadingAssemblerArgumentCollection` (HC defaults).
#[derive(Debug, Clone)]
pub struct ReadThreadingAssemblerArgs {
    pub kmer_sizes: Vec<usize>,
    pub min_base_quality: u8,
    pub min_prune_factor: u32,
    pub use_adaptive_pruning: bool,
    pub prune_before_cycle_counting: bool,
    pub recover_dangling_branches: bool,
    pub recover_dangling_heads: bool,
    pub recover_all_dangling_branches: bool,
    pub min_dangling_branch_length: usize,
    /// GATK `minMatchingBasesToDanglingEndRecovery` (HC default -1).
    pub min_matching_bases_to_dangling_end_recovery: i32,
    pub allow_non_unique_kmers_in_ref: bool,
    pub dont_increase_kmer_sizes_for_cycles: bool,
    pub allow_low_complexity_graphs: bool,
    pub remove_paths_not_connected_to_ref: bool,
    /// When true, skip post-dangling `apply_pruning` (RT k-best supplement only).
    pub skip_post_dangling_prune: bool,
    /// GATK default `generateSeqGraph` (`!useLinkedDeBruijnGraph`).
    pub use_seq_graph: bool,
    /// GATK `createGraph`: skip k-mer when `generateSeqGraph && hasCycles` (parity dumps keep false).
    pub abort_seq_graph_on_cycles: bool,
    /// When false, keep KBest `is_reference` flags (parity `assembly-haplotypes` dump).
    pub ensure_reference_in_result: bool,
    pub num_best_haplotypes_per_graph: usize,
    pub haplotype_to_reference_sw: SwParameters,
    pub dangling_end_sw: DanglingRecoverySwParams,
    /// 1-based start of the padded graph reference (CIGAR refresh coordinates).
    pub padded_reference_start_1based: Option<u64>,
}

impl Default for ReadThreadingAssemblerArgs {
    fn default() -> Self {
        Self {
            kmer_sizes: vec![10, 25],
            min_base_quality: 10,
            min_prune_factor: 2,
            use_adaptive_pruning: false,
            prune_before_cycle_counting: true,
            recover_dangling_branches: true,
            recover_dangling_heads: true,
            recover_all_dangling_branches: false,
            min_dangling_branch_length: 4,
            min_matching_bases_to_dangling_end_recovery: -1,
            allow_non_unique_kmers_in_ref: false,
            // GATK `ReadThreadingAssemblerArgumentCollection.dontIncreaseKmerSizesForCycles` default false.
            dont_increase_kmer_sizes_for_cycles: false,
            allow_low_complexity_graphs: false,
            remove_paths_not_connected_to_ref: true,
            skip_post_dangling_prune: false,
            use_seq_graph: true,
            abort_seq_graph_on_cycles: true,
            ensure_reference_in_result: true,
            num_best_haplotypes_per_graph: DEFAULT_NUM_BEST_HAPLOTYPES_PER_GRAPH,
            haplotype_to_reference_sw: SwParameters::gatk_haplotype_to_reference(),
            dangling_end_sw: DanglingRecoverySwParams::gatk_defaults(),
            padded_reference_start_1based: None,
        }
    }
}

/// Outcome category for one local assembly attempt.
/// # Invariants
/// `Failed` yields empty haplotype/event lists; success variants carry at least reference handling downstream.
/// # Ownership
/// [`Copy`] status tag on [`AssemblyResult`].
/// # Mutation
/// Immutable once assembly completes.
/// # Biological assumptions
/// Distinguishes reference-only assembly from graphs with alt variation vs hard failure.
/// # Java equivalence
/// GATK `AssemblyResult` / `ReadThreadingAssembler` status (`ASSEMBLED_SOME_VARIATION`, etc.).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AssemblyStatus {
    AssembledSomeVariation,
    JustAssembledReference,
    Failed,
}

/// Haplotypes and EventMaps produced by one assembly graph attempt.
/// # Invariants
/// `event_maps` may be empty in production (EventMap rebuilt from CIGARs later); tests may fill it.
/// `kmer_size` records the winning k-mer attempt for this result.
/// # Ownership
/// Owns haplotype and event-map vectors; consumed by genotyping and trim stages.
/// # Mutation
/// Assembly helpers may append/supplement haplotypes in place before returning.
/// # Biological assumptions
/// Haplotypes cover padded active region; reference haplotype included when configured.
/// # Java equivalence
/// GATK `AssemblyResult` from `ReadThreadingAssembler.runLocalAssembly`.
#[derive(Debug, Clone)]
pub struct AssemblyResult {
    pub status: AssemblyStatus,
    pub kmer_size: usize,
    pub haplotypes: Vec<Haplotype>,
    pub event_maps: Vec<EventMap>,
}

/// Java `HcFullParityGateDump.assemblyAssemble` / `tryAssembleKmer` multi-kmer RT loop (no SeqGraph).
#[cfg(any(feature = "dev-dumps", test))]
pub fn assemble_for_java_gate_dump(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
) -> GatkResult<AssemblyResult> {
    let mut args = ReadThreadingAssemblerArgs::default();
    args.use_seq_graph = false;
    args.dont_increase_kmer_sizes_for_cycles = false;
    let kmers = [10usize, 25];
    let mut last_fail = None;
    for &kmer_size in &kmers {
        if reference.bases.len() < kmer_size {
            last_fail = Some(AssemblyResult {
                status: AssemblyStatus::Failed,
                kmer_size,
                haplotypes: Vec::new(),
                event_maps: Vec::new(),
            });
            continue;
        }
        let attempt = match try_assemble_kmer(reference, reads, kmer_size, &args, false, false)? {
            Some(result) => result,
            None => AssemblyResult {
                status: AssemblyStatus::JustAssembledReference,
                kmer_size,
                haplotypes: Vec::new(),
                event_maps: Vec::new(),
            },
        };
        if attempt.status != AssemblyStatus::Failed {
            return Ok(attempt);
        }
        last_fail = Some(attempt);
    }
    Ok(last_fail.unwrap_or(AssemblyResult {
        status: AssemblyStatus::Failed,
        kmer_size: kmers[0],
        haplotypes: Vec::new(),
        event_maps: Vec::new(),
    }))
}

/// Test-only: how many times [`assemble_from_ref_and_reads_seq_graph`] ran on this thread.
#[cfg(test)]
pub(crate) mod seq_graph_assemble_probe {
    use std::cell::Cell;
    thread_local! {
        static COUNT: Cell<usize> = const { Cell::new(0) };
    }
    pub fn reset() {
        COUNT.with(|c| c.set(0));
    }
    pub fn get() -> usize {
        COUNT.with(|c| c.get())
    }
    pub(super) fn bump() {
        COUNT.with(|c| c.set(c.get() + 1));
    }
}

/// Assemble from reference + reads (GATK `runLocalAssembly`: SeqGraph + `GraphBasedKBestHaplotypeFinder` by default).
pub fn assemble_from_ref_and_reads(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
) -> GatkResult<AssemblyResult> {
    crate::rt_region_cache::begin_assemble_region();
    let out = assemble_from_ref_and_reads_inner(reference, reads, args);
    crate::rt_region_cache::end_assemble_region();
    out
}

fn assemble_from_ref_and_reads_inner(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
) -> GatkResult<AssemblyResult> {
    // Java 4.4 default HC: `generateSeqGraph = true` -> `assembleKmerGraphsAndHaplotypeCall`
    // -> SeqGraph -> `findBestPaths`; the result is returned as is.
    assemble_from_ref_and_reads_seq_graph(reference, reads, args)
}

/// GATK `assembleKmerGraphsAndHaplotypeCall`: all kmer SeqGraphs with variation → `findBestPaths`.
fn assemble_from_ref_and_reads_seq_graph(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
) -> GatkResult<AssemblyResult> {
    #[cfg(test)]
    seq_graph_assemble_probe::bump();
    let mut kmer_sizes = args.kmer_sizes.clone();
    kmer_sizes.sort_unstable();
    kmer_sizes.dedup();

    let mut variation_kmers: Vec<usize> = Vec::new();
    let mut last_just_ref: Option<AssemblyResult> = None;
    let mut haplotypes = Vec::new();
    let mut seen = HapSeqSet::new();

    let mut ref_hap = Haplotype::new(reference.bases.as_slice(), true);
    let mut ref_cigar = Cigar::new();
    ref_cigar.push(ref_hap.bases.len(), CigarOperator::Match);
    ref_hap.cigar = Some(ref_cigar);
    let ref_cigar_len = ref_hap.cigar.as_ref().unwrap().reference_length();

    let ingest_seq_graph = |seq: SeqGraph,
                            kmer: usize,
                            variation_kmers: &mut Vec<usize>,
                            haplotypes: &mut Vec<Haplotype>,
                            seen: &mut HapSeqSet,
                            ref_hap: &Haplotype|
     -> GatkResult<()> {
        variation_kmers.push(kmer);
        crate::runtime_config::rss_trace_checkpoint(
            "seq_kbest_begin",
            &format!("kmer={kmer} seq_nodes={}", seq.node_count()),
        );
        if let Ok(dump) = std::env::var("GATK_RS_GRAPH_DUMP") {
            // Diagnostics: the seq graph k-best runs on (GATK `--graph-output` on Java).
            use std::io::Write as _;
            if let Ok(mut f) = std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(dump)
            {
                let _ = writeln!(f, "graph\tkmer={kmer}");
                for e in seq.edges() {
                    let _ = writeln!(
                        f,
                        "e\t{}\t{}\t{}\t{}",
                        String::from_utf8_lossy(seq.vertex_sequence(e.from)),
                        String::from_utf8_lossy(seq.vertex_sequence(e.to)),
                        e.support,
                        e.is_ref
                    );
                }
            }
        }
        let paths = find_best_haplotypes_seq_graph(&seq, args.num_best_haplotypes_per_graph)?;
        crate::runtime_config::rss_trace_checkpoint(
            "seq_kbest_done",
            &format!("kmer={kmer} paths={}", paths.len()),
        );
        let mut batch = extract_haplotypes_from_seq_kbest_paths(
            &paths,
            &seq,
            kmer,
            ref_hap,
            ref_cigar_len,
            &args.haplotype_to_reference_sw,
        )?;
        if let Ok(dump) = std::env::var("GATK_RS_KBEST_DUMP") {
            // Diagnostics: production k-best haplotypes per k with their path scores, in the
            // order they are offered to the result set (`seqgraph-kbest-at-loc` on Java).
            use std::io::Write as _;
            if let Ok(mut f) = std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(dump)
            {
                for (i, h) in batch.iter().enumerate() {
                    let _ = writeln!(
                        f,
                        "kbest\tkmer={kmer}\tidx={i}\tisRef={}\tscore={:?}\tbits={:016x}\tseq={}",
                        h.is_reference,
                        h.score,
                        h.score.to_bits(),
                        String::from_utf8_lossy(&h.bases)
                    );
                }
            }
        }
        // Peak-RSS: free SeqGraph before next kmer / PairHMM (clear maps via take).
        let _seq_freed = seq;
        // Keep SW TLS warm across SeqGraph k-mers; released once before PairHMM.
        for h in batch.drain(..) {
            seen.insert(haplotypes, h);
        }
        Ok(())
    };

    // GATK `ReadThreadingAssembler.assemble`: try every configured k-mer; only when all
    // of them returned null, walk larger k-mers (+10, at most 6, the last one allowing
    // low-complexity graphs and non-unique ref k-mers) until one returns a result. A
    // JUST_ASSEMBLED_REFERENCE or FAILED result counts as a result and stops the walk.
    // No early stop, no skipped expansion (C7 off).
    let mut attempt = |kmer: usize,
                       allow_lc: bool,
                       allow_nu: bool,
                       variation_kmers: &mut Vec<usize>,
                       haplotypes: &mut Vec<Haplotype>,
                       seen: &mut HapSeqSet|
     -> GatkResult<bool> {
        debug_kmer_graph_steps(reference, reads, kmer, args)?;
        CORE_GATK_NULL.with(|c| c.set(false));
        core_reason("");
        match try_build_seq_graph_kmer(reference, reads, kmer, args, allow_lc, allow_nu)? {
            Some((seq, _status, k)) => {
                let before = haplotypes.len();
                ingest_seq_graph(seq, k, variation_kmers, haplotypes, seen, &ref_hap)?;
                crate::genotyper_debug::kmer_attempt(
                    kmer,
                    allow_lc,
                    allow_nu,
                    &format!("variation new_haps={}", haplotypes.len() - before),
                );
                Ok(true)
            }
            None => {
                crate::genotyper_debug::kmer_attempt(
                    kmer,
                    allow_lc,
                    allow_nu,
                    CORE_REASON.with(|c| c.get()),
                );
                let gatk_null = CORE_GATK_NULL.with(|c| c.get());
                if !gatk_null {
                    last_just_ref = Some(just_reference_result(kmer, reference));
                }
                Ok(!gatk_null)
            }
        }
    };
    let mut any_result = false;
    for &kmer_size in &kmer_sizes {
        any_result |= attempt(
            kmer_size,
            allow_low_complexity_configured_kmer(args),
            allow_non_unique_configured_kmer(args),
            &mut variation_kmers,
            &mut haplotypes,
            &mut seen,
        )?;
    }
    if !any_result && !args.dont_increase_kmer_sizes_for_cycles {
        let mut kmer_size = *kmer_sizes.last().unwrap_or(&25) + 10;
        for iter in 1..=6 {
            let last = iter == 6;
            if attempt(
                kmer_size,
                allow_low_complexity_expanded_kmer(args, last),
                allow_non_unique_expanded_kmer(args, last),
                &mut variation_kmers,
                &mut haplotypes,
                &mut seen,
            )? {
                break;
            }
            kmer_size += 10;
        }
    }

    if variation_kmers.is_empty() {
        return Ok(last_just_ref.unwrap_or_else(|| {
            just_reference_result(kmer_sizes.first().copied().unwrap_or(10), reference)
        }));
    }

    let min_kmer = variation_kmers.iter().copied().min().unwrap_or(10);
    crate::runtime_config::rss_trace_checkpoint(
        "before_merge_rt",
        &format!(
            "variation_kmers={} min_kmer={} haps={}",
            variation_kmers.len(),
            min_kmer,
            haplotypes.len()
        ),
    );
    crate::runtime_config::rss_trace_checkpoint(
        "after_merge_rt",
        &format!("haps={}", haplotypes.len()),
    );
    let pad = cigar_refresh_pad(args);
    refresh_alt_haplotype_indel_cigars(
        &mut haplotypes,
        reference.bases.as_slice(),
        pad,
        &args.haplotype_to_reference_sw,
    );
    // Keep SW TLS warm for caller EventMap / realign; released once before PairHMM.
    if args.ensure_reference_in_result {
        ensure_reference_haplotype(&mut haplotypes, &ref_hap);
    }
    let status =
        finalize_assembly_haplotypes(&mut haplotypes, &ref_hap, args.ensure_reference_in_result);
    // Production rebuilds EventMap from haplotype CIGARs later; skip unused per-hap maps.
    let event_maps = Vec::new();
    // Parent [`assemble_from_ref_and_reads`] runs RT-supplement once; do not double-walk here.
    Ok(AssemblyResult {
        status,
        kmer_size: min_kmer,
        haplotypes,
        event_maps,
    })
}

/// One k-mer attempt through threading graph → SeqGraph cleanup (parity diagnostics).
/// # Invariants
/// `phase` labels the assembly attempt stage for dump ordering.
/// `outcome` summarizes success/failure reason as a display string for parity logs.
/// # Ownership
/// Owns diagnostic strings and numeric graph stats; no graph handles retained.
/// # Mutation
/// Immutable row appended to probe traces during assembly attempts.
/// # Biological assumptions
/// None documented (diagnostic probe, not genotype input).
/// # Java equivalence
/// Rust-native parity diagnostics for threading → SeqGraph pipeline.
#[derive(Debug, Clone)]
pub struct SeqGraphKmerProbeRow {
    pub phase: &'static str,
    pub kmer_size: usize,
    pub allow_low_complexity: bool,
    pub allow_non_unique_ref: bool,
    pub outcome: String,
    pub thread_nodes: usize,
    pub thread_edges: usize,
    pub cleanup_status: String,
    pub has_ref_source: bool,
    pub has_ref_sink: bool,
    pub ref_path_matches: bool,
    pub kbest_paths: usize,
    pub extracted_haps: usize,
    pub non_ref_haps: usize,
    pub path_bases_len: usize,
    pub path_eq_ref_bases: bool,
}

fn try_build_seq_graph_kmer(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
) -> GatkResult<Option<(SeqGraph, SeqGraphCleanupStatus, usize)>> {
    let Some(graph) = build_threading_graph_for_seq_assembly(
        reference,
        reads,
        kmer_size,
        args,
        allow_low_complexity,
        allow_non_unique_ref,
    )?
    else {
        return Ok(None);
    };
    crate::runtime_config::rss_trace_checkpoint(
        "seq_rt_built",
        &format!(
            "kmer={kmer_size} nodes={} edges={}",
            graph.node_count(),
            graph.edge_count()
        ),
    );
    let mut seq = SeqGraph::from_assembly_graph(&graph);
    drop(graph); // Peak-RSS: free RT graph before SeqGraph cleanup / k-best
    seq.clean_non_ref_paths();
    // GATK `assembleKmerGraphsAndHaplotypeCall`: only graphs with ASSEMBLED_SOME_VARIATION enter `nonRefSeqGraphs`.
    let status = seq.cleanup_seq_graph();
    if status == SeqGraphCleanupStatus::JustAssembledReference {
        core_reason("seq_just_assembled_reference");
        CORE_GATK_NULL.with(|c| c.set(false));
        return Ok(None);
    }
    // Do not pass graphs with lost ref endpoints to `findBestPaths` (Java `sanityCheckGraph`).
    // GATK `assembleKmerGraphsAndHaplotypeCall`: admit graphs with ASSEMBLED_SOME_VARIATION only
    // (Java does not require KBest path bytes != reference before `nonRefSeqGraphs.add`).
    if seq.reference_source_vertex().is_none() || seq.reference_sink_vertex().is_none() {
        core_reason("seq_no_ref_endpoints");
        return Ok(None);
    }
    crate::runtime_config::rss_trace_checkpoint(
        "seq_ready",
        &format!(
            "kmer={kmer_size} seq_nodes={} seq_edges={}",
            seq.node_count(),
            seq.edge_count()
        ),
    );
    Ok(Some((seq, status, kmer_size)))
}

fn probe_seq_graph_kmer_one(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
    phase: &'static str,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
) -> GatkResult<SeqGraphKmerProbeRow> {
    let mut row = SeqGraphKmerProbeRow {
        phase,
        kmer_size,
        allow_low_complexity,
        allow_non_unique_ref,
        outcome: String::new(),
        thread_nodes: 0,
        thread_edges: 0,
        cleanup_status: String::new(),
        has_ref_source: false,
        has_ref_sink: false,
        ref_path_matches: false,
        kbest_paths: 0,
        extracted_haps: 0,
        non_ref_haps: 0,
        path_bases_len: 0,
        path_eq_ref_bases: false,
    };

    if reference.bases.len() < kmer_size {
        row.outcome = "ref_shorter_than_kmer".into();
        return Ok(row);
    }

    if !allow_non_unique_ref
        && !args.allow_non_unique_kmers_in_ref
        && reference_has_non_unique_kmers(reference, kmer_size)
    {
        row.outcome = "skip_non_unique_ref_kmers".into();
        return Ok(row);
    }

    let Some(graph) = build_threading_graph_for_haplotype_dump(
        reference,
        reads,
        kmer_size,
        args,
        allow_low_complexity,
        allow_non_unique_ref,
    )?
    else {
        row.outcome = "no_threading_graph".into();
        return Ok(row);
    };
    row.thread_nodes = graph.node_count();
    row.thread_edges = graph.edge_count();

    let mut seq = SeqGraph::from_assembly_graph(&graph);
    seq.clean_non_ref_paths();
    let status = seq.cleanup_seq_graph();
    row.cleanup_status = match status {
        SeqGraphCleanupStatus::AssembledSomeVariation => "assembled_some_variation",
        SeqGraphCleanupStatus::JustAssembledReference => "just_assembled_reference",
    }
    .into();
    row.has_ref_source = seq.reference_source_vertex().is_some();
    row.has_ref_sink = seq.reference_sink_vertex().is_some();
    row.ref_path_matches = seq
        .reference_path_bytes()
        .map(|b| b == reference.bases.as_slice())
        .unwrap_or(false);

    if status == SeqGraphCleanupStatus::JustAssembledReference {
        row.outcome = "cleanup_just_assembled_reference".into();
        return Ok(row);
    }
    if !row.has_ref_source || !row.has_ref_sink {
        row.outcome = "dropped_no_ref_endpoints".into();
        return Ok(row);
    }

    let paths = find_best_haplotypes_seq_graph(&seq, args.num_best_haplotypes_per_graph)?;
    row.kbest_paths = paths.len();

    let mut ref_hap = Haplotype::new(reference.bases.as_slice(), true);
    let mut ref_cigar = Cigar::new();
    ref_cigar.push(ref_hap.bases.len(), CigarOperator::Match);
    ref_hap.cigar = Some(ref_cigar);
    let ref_cigar_len = ref_hap.cigar.as_ref().unwrap().reference_length();
    let haps = extract_haplotypes_from_seq_kbest_paths(
        &paths,
        &seq,
        kmer_size,
        &ref_hap,
        ref_cigar_len,
        &args.haplotype_to_reference_sw,
    )?;
    row.extracted_haps = haps.len();
    row.non_ref_haps = haps.iter().filter(|h| !h.is_reference).count();
    if let Some(path) = paths.first() {
        let bases = seq.path_bases_bytes(path.start, &path.edges);
        row.path_bases_len = bases.len();
        row.path_eq_ref_bases = bases == reference.bases.as_slice();
    }
    row.outcome = if row.path_eq_ref_bases {
        "variation_graph_kbest_path_is_ref_bases".into()
    } else if row.non_ref_haps > 0 {
        "variation_graph_with_alt_haps".into()
    } else if row.kbest_paths > 1 {
        "variation_graph_kbest_no_extracted_alts".into()
    } else {
        "variation_graph_ref_only_kbest".into()
    };
    Ok(row)
}

/// Probe every configured (and optional expanded) k-mer through SeqGraph assembly.
pub fn probe_seq_graph_kmer_attempts(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
) -> GatkResult<Vec<SeqGraphKmerProbeRow>> {
    let mut rows = Vec::new();
    let mut kmer_sizes = args.kmer_sizes.clone();
    kmer_sizes.sort_unstable();
    kmer_sizes.dedup();

    for &kmer_size in &kmer_sizes {
        rows.push(probe_seq_graph_kmer_one(
            reference,
            reads,
            kmer_size,
            args,
            "configured",
            allow_low_complexity_configured_kmer(args),
            allow_non_unique_configured_kmer(args),
        )?);
    }

    if !args.dont_increase_kmer_sizes_for_cycles {
        let mut kmer_size = *kmer_sizes.last().unwrap_or(&25) + 10;
        for iter in 1..=6 {
            let last = iter == 6;
            rows.push(probe_seq_graph_kmer_one(
                reference,
                reads,
                kmer_size,
                args,
                "expanded",
                allow_low_complexity_expanded_kmer(args, last),
                allow_non_unique_expanded_kmer(args, last),
            )?);
            kmer_size += 10;
        }
    }
    Ok(rows)
}

pub(crate) fn haplotypes_have_alt_bases(haplotypes: &[Haplotype], ref_bytes: &[u8]) -> bool {
    haplotypes.iter().any(|h| h.bases.as_slice() != ref_bytes)
}

fn haplotype_cigar_has_indel(cigar: &Cigar) -> bool {
    cigar.elements.iter().any(|e| e.operator.is_indel())
}

fn haplotypes_have_indel_cigar(haplotypes: &[Haplotype]) -> bool {
    haplotypes
        .iter()
        .any(|h| h.cigar.as_ref().is_some_and(haplotype_cigar_has_indel))
}

fn kmer_sizes_for_rt_merge(
    args: &ReadThreadingAssemblerArgs,
    variation_kmers: &[usize],
) -> Vec<usize> {
    let mut sizes: Vec<usize> = args.kmer_sizes.clone();
    sizes.extend_from_slice(variation_kmers);
    if !args.dont_increase_kmer_sizes_for_cycles {
        let mut kmer = *sizes.last().unwrap_or(&25) + 10;
        for _ in 1..=6 {
            sizes.push(kmer);
            kmer += 10;
        }
    }
    sizes.sort_unstable();
    sizes.dedup();
    sizes
}

/// RT graph for supplement: dangling recovery on, but keep off-spine branches until k-best (ASM-2).
pub fn extract_rt_haplotypes_before_remove_paths(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
    kmer_size: usize,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
) -> GatkResult<Vec<Haplotype>> {
    extract_rt_haplotypes_from_built_graph(
        reference,
        reads,
        args,
        kmer_size,
        allow_low_complexity,
        allow_non_unique_ref,
        true,
    )
}

fn extract_rt_haplotypes_from_built_graph(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
    kmer_size: usize,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
    before_remove_paths: bool,
) -> GatkResult<Vec<Haplotype>> {
    // Java `createGraph`: `if (generateSeqGraph && rtgraph.hasCycles()) return null`
    // before dangling recovery.
    let abort_cyclic_before_dangling = args.use_seq_graph && args.abort_seq_graph_on_cycles;
    let cache_key = crate::rt_region_cache::RtExtractKey {
        kmer_size,
        allow_low_complexity,
        allow_non_unique_ref,
        before_remove_paths,
        abort_cyclic_before_dangling,
    };
    if let Some(cached) = crate::rt_region_cache::get_cached(&cache_key) {
        crate::runtime_config::rss_trace_checkpoint(
            "rt_extract_cache_hit",
            &format!(
                "kmer={kmer_size} before_remove={before_remove_paths} abort_cyclic={abort_cyclic_before_dangling} haps={}",
                cached.len()
            ),
        );
        return Ok(cached);
    }

    let mut local_args = args.clone();
    if before_remove_paths {
        local_args.remove_paths_not_connected_to_ref = false;
        local_args.skip_post_dangling_prune = true;
    }
    crate::runtime_config::rss_trace_checkpoint(
        "rt_graph_build_begin",
        &format!(
            "kmer={kmer_size} before_remove_paths={before_remove_paths} abort_cyclic={abort_cyclic_before_dangling}"
        ),
    );
    let Some(graph) = build_threading_graph_core(
        reference,
        reads,
        kmer_size,
        &local_args,
        allow_low_complexity,
        allow_non_unique_ref,
        abort_cyclic_before_dangling,
    )?
    else {
        crate::runtime_config::rss_trace_checkpoint(
            "rt_graph_build_none",
            &format!("kmer={kmer_size}"),
        );
        return Ok(crate::rt_region_cache::put_cached(cache_key, Vec::new()));
    };
    crate::runtime_config::rss_trace_checkpoint(
        "rt_graph_built",
        &format!(
            "kmer={kmer_size} nodes={} edges={}",
            graph.node_count(),
            graph.edge_count()
        ),
    );
    let mut ref_hap = Haplotype::new(reference.bases.as_slice(), true);
    let mut ref_cigar = Cigar::new();
    ref_cigar.push(ref_hap.bases.len(), CigarOperator::Match);
    ref_hap.cigar = Some(ref_cigar);
    let ref_cigar_len = ref_hap.cigar.as_ref().unwrap().reference_length();
    let (paths, mut graph) =
        find_best_haplotypes_for_assembly(graph, args.num_best_haplotypes_per_graph)?;
    let haps = extract_haplotypes_from_kbest_paths(
        &paths,
        &graph,
        &ref_hap,
        ref_cigar_len,
        &args.haplotype_to_reference_sw,
    )?;
    // Peak-RSS: clear RT topology before dangling-merge SW / PairHMM.
    let _rt_freed = std::mem::take(&mut graph);
    // 6R.164: Java-exact path keeps the graph splice but does not materialize
    // dangling `path_bases` as an independent Haplotype.
    // Keep SW TLS warm for further k-mer extracts in this region; PairHMM path
    // releases SW once before likelihoods (`engine` before_pairhmm).
    // CIGAR indel refresh is deferred to one end-of-assemble pass
    // (`assemble_reads_with_finalized`) so RT-first / merge_rt / supplement do not
    // pay SW repeatedly on the same alts.
    let cached = crate::rt_region_cache::put_cached(cache_key, haps);
    Ok(cached)
}

/// Optional `only_kmer` limits RT merge to one kmer (Java `AssemblyResultSet` minimum-kmer graph).
pub fn merge_rt_kbest_pre_remove_paths_at_kmer(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    args: &ReadThreadingAssemblerArgs,
    variation_kmers: &[usize],
    haplotypes: &mut Vec<Haplotype>,
    only_kmer: Option<usize>,
) -> GatkResult<()> {
    let ref_bytes = reference.bases.as_slice();
    let mut ref_hap = Haplotype::new(ref_bytes, true);
    let mut ref_cigar = Cigar::new();
    ref_cigar.push(ref_hap.bases.len(), CigarOperator::Match);
    ref_hap.cigar = Some(ref_cigar);

    let mut seen = HapSeqSet::from_haps(haplotypes);
    let configured: HashSet<usize> = args.kmer_sizes.iter().copied().collect();

    for kmer_size in kmer_sizes_for_rt_merge(args, variation_kmers) {
        if only_kmer.is_some_and(|k| kmer_size != k) {
            continue;
        }
        // Soft-land before another RT assemble+k-best when Peak already blew the budget.
        if crate::runtime_config::hc_rss_abort_triggered() {
            return Err(crate::runtime_config::rss_abort_memory_error());
        }
        let is_expanded = !configured.contains(&kmer_size);
        // RT-first already proved this configured before_remove extract empty — do not rebuild.
        if !is_expanded && crate::rt_region_cache::configured_kmer_already_empty(kmer_size) {
            crate::runtime_config::rss_trace_checkpoint(
                "merge_rt_skip_empty_configured",
                &format!("kmer={kmer_size}"),
            );
            continue;
        }
        let allow_lc = if is_expanded {
            allow_low_complexity_expanded_kmer(args, true)
        } else {
            allow_low_complexity_configured_kmer(args)
        };
        let allow_nu = if is_expanded {
            allow_non_unique_expanded_kmer(args, true)
        } else {
            allow_non_unique_configured_kmer(args)
        };
        // Match Java-oriented historical merge and L2 `g2-subset-live`: before-remove keeps
        // off-spine alt branches that after-remove drops on tiny synthetic graphs.
        // Peak-RSS on bushy non-P12 loci is gated by early-stop once alts appear (below),
        // not by switching extract mode here.
        let batch = extract_rt_haplotypes_before_remove_paths(
            reference, reads, args, kmer_size, allow_lc, allow_nu,
        )?;
        for h in batch {
            seen.insert(haplotypes, h);
        }
        // Peak-RSS: once we have alt+ref, further expanded k-mers on bushy loci dominate RSS.
        // L2 tiny fixtures often need a later/earlier k-mer than `min(variation)` before alts
        // appear — so only stop after success, never after empty extracts alone.
        if only_kmer.is_none() && haplotypes.iter().any(|h| !h.is_reference) && haplotypes.len() > 1
        {
            crate::runtime_config::rss_trace_checkpoint(
                "merge_rt_early_stop",
                &format!("kmer={kmer_size} haps={}", haplotypes.len()),
            );
            break;
        }
    }
    if args.ensure_reference_in_result {
        ensure_reference_haplotype(haplotypes, &ref_hap);
    }
    Ok(())
}

pub fn extract_haplotypes_from_seq_kbest_paths(
    paths: &[KBestPath],
    graph: &SeqGraph,
    kmer_size: usize,
    ref_haplotype: &Haplotype,
    ref_cigar_length: usize,
    sw: &SwParameters,
) -> GatkResult<Vec<Haplotype>> {
    let ref_bytes = &ref_haplotype.bases;
    let mut out = Vec::new();
    let mut seen = HapSeqSet::new();
    let (mut dup, mut sw_none, mut short, mut ref_len_mismatch) = (0usize, 0usize, 0usize, 0usize);

    for path in paths {
        let bases = graph.path_bases_bytes(path.start, &path.edges);
        if seen.contains(&out, &bases, path.is_reference) {
            dup += 1;
            continue;
        }
        // GATK `KBestHaplotype.haplotype` — `isReference` from path edges only, not base equality.
        let mut h = Haplotype::new(bases, path.is_reference);
        h.score = path.score;
        h.kmer_size = kmer_size;

        // GATK `findBestPaths`: SOFTCLIP CIGAR or drop; every kept haplotype gets the
        // reference haplotype's `alignmentStartHapwrtRef` (`activeRegionStart`).
        let cigar = match crate::haplotype_cigar::calculate_haplotype_cigar_find_best_paths_reason(
            ref_bytes,
            &h.bases,
            ref_cigar_length,
            MIN_HAPLOTYPE_REFERENCE_LENGTH,
            sw,
        ) {
            Ok(c) => c,
            Err(crate::haplotype_cigar::FindBestPathsDrop::SwNone) => {
                sw_none += 1;
                continue;
            }
            Err(crate::haplotype_cigar::FindBestPathsDrop::Short) => {
                short += 1;
                continue;
            }
            Err(crate::haplotype_cigar::FindBestPathsDrop::RefLengthMismatch) => {
                ref_len_mismatch += 1;
                continue;
            }
        };
        h.cigar = Some(cigar);
        h.alignment_start_hap_wrt_ref = ref_haplotype.alignment_start_hap_wrt_ref;
        seen.insert(&mut out, h);
    }
    crate::genotyper_debug::extract_summary(
        kmer_size,
        paths.len(),
        dup,
        sw_none,
        short,
        ref_len_mismatch,
        out.len(),
    );
    Ok(out)
}

fn try_assemble_kmer(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
) -> GatkResult<Option<AssemblyResult>> {
    if crate::runtime_config::hc_rss_abort_triggered() {
        return Err(crate::runtime_config::rss_abort_memory_error());
    }
    if reference.bases.len() < kmer_size {
        return Ok(Some(AssemblyResult {
            status: AssemblyStatus::Failed,
            kmer_size,
            haplotypes: Vec::new(),
            event_maps: Vec::new(),
        }));
    }

    if !allow_non_unique_ref
        && !args.allow_non_unique_kmers_in_ref
        && reference_has_non_unique_kmers(reference, kmer_size)
    {
        return Ok(None);
    }

    let Some(graph) = build_threading_graph_for_haplotype_dump(
        reference,
        reads,
        kmer_size,
        args,
        allow_low_complexity,
        allow_non_unique_ref,
    )?
    else {
        return Ok(None);
    };

    crate::runtime_config::rss_trace_checkpoint(
        "rt_primary_built",
        &format!(
            "kmer={kmer_size} nodes={} edges={}",
            graph.node_count(),
            graph.edge_count()
        ),
    );

    let mut ref_hap = Haplotype::new(reference.bases.as_slice(), true);
    let mut ref_cigar = Cigar::new();
    ref_cigar.push(ref_hap.bases.len(), CigarOperator::Match);
    ref_hap.cigar = Some(ref_cigar);
    let ref_cigar_len = ref_hap.cigar.as_ref().unwrap().reference_length();

    let (paths, mut graph) =
        find_best_haplotypes_for_assembly(graph, args.num_best_haplotypes_per_graph)?;
    let mut haplotypes = extract_haplotypes_from_kbest_paths(
        &paths,
        &graph,
        &ref_hap,
        ref_cigar_len,
        &args.haplotype_to_reference_sw,
    )?;
    // Peak-RSS: clear RT topology before dangling-merge SW / PairHMM.
    let _rt_freed = std::mem::take(&mut graph);
    // 6R.164: Java-exact path keeps the graph splice but does not materialize
    // dangling `path_bases` as an independent Haplotype.
    if args.ensure_reference_in_result {
        ensure_reference_haplotype(&mut haplotypes, &ref_hap);
    }
    refresh_alt_haplotype_indel_cigars(
        &mut haplotypes,
        reference.bases.as_slice(),
        1,
        &args.haplotype_to_reference_sw,
    );
    if args.ensure_reference_in_result {
        ensure_reference_haplotype(&mut haplotypes, &ref_hap);
    }

    let status =
        finalize_assembly_haplotypes(&mut haplotypes, &ref_hap, args.ensure_reference_in_result);

    // Production rebuilds EventMap from haplotype CIGARs later; skip unused per-hap maps.
    let event_maps = Vec::new();

    Ok(Some(AssemblyResult {
        status,
        kmer_size,
        haplotypes,
        event_maps,
    }))
}

/// Production SeqGraph path: GATK `createGraph` aborts cyclic k-mers before dangling recovery.
pub fn build_threading_graph_for_seq_assembly(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
) -> GatkResult<Option<AssemblyGraph>> {
    let graph = build_threading_graph_core(
        reference,
        reads,
        kmer_size,
        args,
        allow_low_complexity,
        allow_non_unique_ref,
        true,
    )?;
    Ok(graph)
}

/// Pruned + dangling-recovered threading graph for parity dumps (`HcFullParityGateDump.assemblyHaplotypes`).
#[doc(hidden)]
pub fn build_threading_graph_for_haplotype_dump(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
) -> GatkResult<Option<AssemblyGraph>> {
    build_threading_graph_core(
        reference,
        reads,
        kmer_size,
        args,
        allow_low_complexity,
        allow_non_unique_ref,
        false,
    )
}

thread_local! {
    /// Set by [`build_threading_graph_core`] when it returns `None`: `true` where GATK
    /// `createGraph` returns `null` (non-unique ref k-mers, low complexity, cycles), `false`
    /// where GATK would still return a result (ref shorter than k: FAILED; missing ref
    /// endpoints; Rust's size cap). GATK's k-mer expansion depends on this difference.
    static CORE_GATK_NULL: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
    /// Why [`build_threading_graph_core`] returned `None` (genotyper debug only).
    static CORE_REASON: std::cell::Cell<&'static str> = const { std::cell::Cell::new("") };
}

fn core_reason(r: &'static str) {
    CORE_REASON.with(|c| c.set(r));
}

/// Genotyper debug: GATK `createGraph` steps for one k-mer, all evaluated (Java harness
/// `production-kmer-graphs` analogue): non-unique ref, threaded / pruned graph size,
/// `hasCycles`, `isLowQualityGraph`.
fn debug_kmer_graph_steps(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
) -> GatkResult<()> {
    if !crate::genotyper_debug::enabled() {
        return Ok(());
    }
    if reference.bases.len() < kmer_size {
        crate::genotyper_debug::kmer_graph_steps(kmer_size, "outer=ref_shorter_than_kmer");
        return Ok(());
    }
    let non_unique = reference_has_non_unique_kmers(reference, kmer_size);
    let params = AssemblyGraphParams {
        kmer_size: crate::bio_ids::KmerSize::try_from_usize(kmer_size)?,
        min_base_quality: args.min_base_quality,
        min_edge_weight: 1,
        dangling_path_max_nodes: 0,
        max_haplotypes: args.num_best_haplotypes_per_graph,
        max_haplotype_bases: 4096,
        start_threading_only_at_existing_vertex: !args.recover_dangling_branches,
    };
    let (mut graph, summary) =
        assembly_graph_from_ref_and_reads_threading_with_summary(reference, reads, &params)?;
    let built = format!("{}/{}", graph.node_count(), graph.edge_count());
    let mut pruning = AssemblyGraphPruningParams::gatk_haplotype_caller_defaults();
    pruning.min_prune_factor = args.min_prune_factor;
    pruning.use_adaptive_pruning = args.use_adaptive_pruning;
    graph.apply_pruning(&pruning);
    let line = format!(
        "nonunique={non_unique}\tbuilt={built}\tpruned={}/{}\tcycles={}\tlowq={}\tnu={}\tkv={}\treads={}",
        graph.node_count(),
        graph.edge_count(),
        graph.has_cycle(),
        summary.non_unique_kmer_count * 4 > graph.kmer_index_len(),
        summary.non_unique_kmer_count,
        graph.kmer_index_len(),
        reads.len()
    );
    crate::genotyper_debug::kmer_graph_steps(kmer_size, &line);
    Ok(())
}

fn build_threading_graph_core(
    reference: &AssemblyRead,
    reads: &[AssemblyRead],
    kmer_size: usize,
    args: &ReadThreadingAssemblerArgs,
    allow_low_complexity: bool,
    allow_non_unique_ref: bool,
    abort_cyclic_before_dangling: bool,
) -> GatkResult<Option<AssemblyGraph>> {
    if reference.bases.len() < kmer_size {
        core_reason("ref_shorter_than_kmer");
        CORE_GATK_NULL.with(|c| c.set(false));
        return Ok(None);
    }

    let params = AssemblyGraphParams {
        kmer_size: crate::bio_ids::KmerSize::try_from_usize(kmer_size)?,
        min_base_quality: args.min_base_quality,
        min_edge_weight: 1,
        dangling_path_max_nodes: 0,
        max_haplotypes: args.num_best_haplotypes_per_graph,
        max_haplotype_bases: 4096,
        start_threading_only_at_existing_vertex: !args.recover_dangling_branches,
    };

    if !allow_non_unique_ref
        && !args.allow_non_unique_kmers_in_ref
        && reference_has_non_unique_kmers(reference, kmer_size)
    {
        core_reason("non_unique_ref_kmers");
        CORE_GATK_NULL.with(|c| c.set(true));
        return Ok(None);
    }

    crate::runtime_config::rss_trace_checkpoint(
        "rt_build_threading_begin",
        &format!("kmer={kmer_size}"),
    );
    let (mut graph, summary) =
        assembly_graph_from_ref_and_reads_threading_with_summary(reference, reads, &params)?;
    crate::runtime_config::rss_trace_checkpoint(
        "rt_build_threading_done",
        &format!(
            "kmer={kmer_size} nodes={} edges={} low_complexity={}",
            graph.node_count(),
            graph.edge_count(),
            summary.is_low_complexity
        ),
    );

    let mut pruning = AssemblyGraphPruningParams::gatk_haplotype_caller_defaults();
    pruning.min_prune_factor = args.min_prune_factor;
    pruning.use_adaptive_pruning = args.use_adaptive_pruning;

    if args.prune_before_cycle_counting {
        graph.apply_pruning(&pruning);
        crate::runtime_config::rss_trace_checkpoint(
            "rt_build_after_prune",
            &format!(
                "kmer={kmer_size} nodes={} edges={}",
                graph.node_count(),
                graph.edge_count()
            ),
        );
    }

    if abort_cyclic_before_dangling
        && args.use_seq_graph
        && args.abort_seq_graph_on_cycles
        && graph.has_cycle()
    {
        crate::runtime_config::rss_trace_checkpoint(
            "rt_build_abort_cyclic_before_dangling",
            &format!("kmer={kmer_size}"),
        );
        core_reason("cycles_after_prune");
        CORE_GATK_NULL.with(|c| c.set(true));
        return Ok(None);
    }

    // GATK `isLowQualityGraph` after pruning and the cycle check:
    // `nonUniqueKmers.size() * 4 > kmerToVertexMap.size()`, where pruning removed the
    // pruned vertices' k-mers from `kmerToVertexMap`.
    if !allow_low_complexity
        && !args.allow_low_complexity_graphs
        && summary.non_unique_kmer_count * 4 > graph.kmer_index_len()
    {
        core_reason("low_quality_graph");
        CORE_GATK_NULL.with(|c| c.set(true));
        return Ok(None);
    }

    if args.recover_dangling_branches && !graph.ref_nodes.is_empty() {
        let dangling = DanglingRecoveryParams::from_assembler_args(args);
        let sinks = (0..graph.node_count())
            .filter(|&v| graph.outgoing_nodes(v).is_empty() && !graph.is_ref_sink_vertex(v))
            .count();
        crate::runtime_config::rss_trace_checkpoint(
            "rt_build_dangling_begin",
            &format!(
                "kmer={kmer_size} nodes={} sinks={}",
                graph.node_count(),
                sinks
            ),
        );
        let _ = graph.recover_dangling_branches(&dangling)?;
        crate::runtime_config::rss_trace_checkpoint(
            "rt_build_after_dangling",
            &format!(
                "kmer={kmer_size} nodes={} edges={}",
                graph.node_count(),
                graph.edge_count()
            ),
        );
    }

    if args.recover_all_dangling_branches && graph.has_cycle() {
        core_reason("cycles_after_dangling");
        CORE_GATK_NULL.with(|c| c.set(true));
        return Ok(None);
    }

    if !args.skip_post_dangling_prune && !args.prune_before_cycle_counting {
        graph.apply_pruning(&pruning);
    }

    if args.remove_paths_not_connected_to_ref {
        if graph.reference_source_vertex().is_none() || graph.reference_sink_vertex().is_none() {
            core_reason("rt_no_ref_endpoints");
            CORE_GATK_NULL.with(|c| c.set(false));
            return Ok(None);
        }
        graph.remove_paths_not_connected_to_ref()?;
    }

    if graph.reference_source_vertex().is_none() || graph.reference_sink_vertex().is_none() {
        core_reason("rt_no_ref_endpoints_after_remove");
        CORE_GATK_NULL.with(|c| c.set(false));
        return Ok(None);
    }

    Ok(Some(graph))
}

/// ASM-1 parity probe: edge count before/after dangling recovery on a pruned RT graph.
/// # Invariants
/// `edges_after` ≥ `edges_before` when dangling recovery adds edges.
/// Attempt counts partition tail vs head dangling recovery attempts.
/// # Ownership
/// [`Copy`] audit snapshot returned from [`audit_threading_dangling_recovery`].
/// # Mutation
/// Immutable probe result; graph is discarded after audit.
/// # Biological assumptions
/// Dangling branch recovery reconnects dead-end paths to the reference backbone.
/// # Java equivalence
/// GATK read-threading dangling recovery (`recoverDanglingBranches` / heads) — ASM-1 audit slice.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ThreadingDanglingAudit {
    pub edges_before: u32,
    pub edges_after: u32,
    pub tails_recovered: u32,
    pub tails_attempted: u32,
    pub heads_recovered: u32,
    pub heads_attempted: u32,
}

pub(crate) fn just_reference_result(kmer_size: usize, reference: &AssemblyRead) -> AssemblyResult {
    // Observable Java contract: JustAssembledReference haplotypes carry a full-span match
    // CIGAR (`{len}M`). RT-first / merge_rt seed from this result; without a CIGAR the seed
    // ref wins dedup and E2E dumps show an empty cigar column (p5_indel_chrindel).
    let mut ref_hap = Haplotype::new(reference.bases.as_slice(), true);
    let mut ref_cigar = Cigar::new();
    ref_cigar.push(ref_hap.bases.len(), CigarOperator::Match);
    ref_hap.cigar = Some(ref_cigar);
    AssemblyResult {
        status: AssemblyStatus::JustAssembledReference,
        kmer_size,
        haplotypes: vec![ref_hap],
        event_maps: vec![EventMap::default()],
    }
}

/// Why a KBest path was not emitted (CIGAR-EX diagnostic).
/// # Invariants
/// Each variant corresponds to one SW/CIGAR gate in KBest haplotype extraction.
/// `TooDivergent` is reserved for paths whose CIGAR would contain `N` (currently disabled).
/// # Ownership
/// [`Copy`] reject reason embedded in [`KbestExtractAuditRow::outcome`].
/// # Mutation
/// Immutable enum tag for audit rows.
/// # Biological assumptions
/// Extracted haplotypes must align to reference with GATK SW parameters and minimum ref length.
/// # Java equivalence
/// GATK `findBestPaths` rejection reasons (`pathIsTooDivergentFromReference`, duplicate bases, etc.).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KbestExtractReject {
    DuplicateBasesLabel,
    SwFailed,
    RefLengthTooShort,
    TooDivergent,
}

/// Per-path extract outcome for parity dumps.
/// # Invariants
/// `path_index` indexes the KBest path list passed to [`audit_kbest_extract`].
/// `outcome` is `Ok()` when the path would be emitted, else carries [`KbestExtractReject`].
/// # Ownership
/// Owns scalar path metadata; borrows no graph data after audit completes.
/// # Mutation
/// Immutable audit row collected per KBest path.
/// # Biological assumptions
/// None documented (extract audit for assembly parity dumps).
/// # Java equivalence
/// Rust-native audit aligned with GATK KBest → haplotype extraction gates.
#[derive(Debug, Clone)]
pub struct KbestExtractAuditRow {
    pub path_index: usize,
    pub is_reference: bool,
    pub bases_len: usize,
    pub eq_ref_bases: bool,
    pub outcome: Result<(), KbestExtractReject>,
}

/// GATK `pathIsTooDivergentFromReference` — skip paths whose SW CIGAR would contain `N`.
pub fn path_is_too_divergent_from_reference(_cigar: &Cigar) -> bool {
    false
}

/// SW + CIGAR filter on KBest paths (GATK `findBestPaths` cigar checks).
pub fn extract_haplotypes_from_kbest_paths(
    paths: &[KBestPath],
    graph: &AssemblyGraph,
    ref_haplotype: &Haplotype,
    ref_cigar_length: usize,
    sw: &SwParameters,
) -> GatkResult<Vec<Haplotype>> {
    let ref_bytes = &ref_haplotype.bases;
    let mut out = Vec::new();
    let mut seen = HapSeqSet::new();

    for path in paths {
        let bases = path.bases(graph);
        if seen.contains(&out, &bases, path.is_reference) {
            continue;
        }
        let mut h = Haplotype::new(bases, path.is_reference);
        h.score = path.score;
        h.kmer_size = graph.kmer_size;

        // GATK 4.4 `findBestPaths`: SOFTCLIP cigar; a path whose SOFTCLIP alignment does not span
        // the reference is dropped when the INDEL strategy would span it (window too small to
        // resolve the event), and is an alignment failure otherwise. Every kept haplotype gets
        // the reference haplotype's `alignmentStartHapwrtRef`.
        let Some(cigar) = crate::haplotype_cigar::calculate_haplotype_cigar_with_strategy(
            ref_bytes,
            &h.bases,
            sw,
            crate::smith_waterman::SwOverhangStrategy::SoftClip,
        ) else {
            continue;
        };
        if cigar.elements.is_empty() {
            return Err(gatk_common::GatkError::algorithm(format!(
                "Smith-Waterman alignment failure. Cigar = {} with reference length 0 but expecting reference length of {ref_cigar_length}",
                cigar.to_gatk_string()
            )));
        }
        if path_is_too_divergent_from_reference(&cigar) {
            continue;
        }
        if ref_cigar_length >= MIN_HAPLOTYPE_REFERENCE_LENGTH
            && cigar.reference_length() < MIN_HAPLOTYPE_REFERENCE_LENGTH
        {
            continue;
        }
        if cigar.reference_length() != ref_cigar_length {
            let indel = crate::haplotype_cigar::calculate_haplotype_cigar_with_strategy(
                ref_bytes,
                &h.bases,
                sw,
                crate::smith_waterman::SwOverhangStrategy::Indel,
            );
            if indel.as_ref().map(|c| c.reference_length()) == Some(ref_cigar_length) {
                continue;
            }
            return Err(gatk_common::GatkError::algorithm(format!(
                "Smith-Waterman alignment failure. Cigar = {} with reference length {} but expecting reference length of {ref_cigar_length}",
                cigar.to_gatk_string(),
                cigar.reference_length()
            )));
        }
        h.cigar = Some(cigar);
        h.alignment_start_hap_wrt_ref = ref_haplotype.alignment_start_hap_wrt_ref;
        seen.insert(&mut out, h);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::AssemblyRead;

    fn read(seq: &str, q: u8) -> AssemblyRead {
        AssemblyRead {
            bases: seq.as_bytes().to_vec(),
            base_quals: vec![q; seq.len()],
        }
    }

    #[test]
    fn ref_byte_non_ref_label_collapses_before_variation_present() {
        let ref_bases = b"ACGTACGT".to_vec();
        // CLONE: needed because haplotype constructor takes owned bases.
        let mut ref_hap = Haplotype::new(ref_bases.clone(), true);
        let mut ref_cigar = Cigar::new();
        ref_cigar.push(ref_bases.len(), CigarOperator::Match);
        ref_hap.cigar = Some(ref_cigar);

        // CLONE: needed because haplotype constructor takes owned bases.
        let mut haps = vec![Haplotype::new(ref_bases.clone(), false)];
        let status = finalize_assembly_haplotypes(&mut haps, &ref_hap, true);
        assert_eq!(haps.len(), 1);
        assert!(haps[0].is_reference);
        assert!(matches!(status, AssemblyStatus::JustAssembledReference));
    }

    #[test]
    fn p5_case1_assembler_emits_reference_haplotype() {
        let reference = read("ACGTT", 30);
        let reads = vec![
            read("ACGTT", 30),
            read("ACGTT", 30),
            read("ACGTT", 30),
            read("ACGTA", 30),
            read("ACGTA", 30),
        ];
        let mut args = ReadThreadingAssemblerArgs::default();
        args.kmer_sizes = vec![3];
        args.min_prune_factor = 2;
        args.allow_low_complexity_graphs = true;
        let result = assemble_from_ref_and_reads(&reference, &reads, &args).unwrap();
        assert!(result
            .haplotypes
            .iter()
            .any(|h| h.is_reference && h.sequence_string() == "ACGTT"));
    }
}

/// Ensure a reference-labeled haplotype is present (GATK `findBestPaths` adds `refHaplotype` to the set).
/// When KBest marks a ref-byte path as non-reference (non-ref edges on spine), keep that alt entry so
/// `is_variation_present` can see both alleles; do not collapse by sequence alone.
fn ensure_reference_haplotype(haplotypes: &mut Vec<Haplotype>, ref_hap: &Haplotype) {
    if let Some(existing) = haplotypes
        .iter_mut()
        .find(|h| h.is_reference && h.bases == ref_hap.bases)
    {
        // Keep an already-present ref, but never leave it cigarless (`{len}M`).
        if existing.cigar.is_none() {
            let mut c = Cigar::new();
            c.push(existing.bases.len(), CigarOperator::Match);
            existing.cigar = Some(c);
        }
        return;
    }
    // CLONE: needed because owned haplotypes for scoring call.
    let mut rh = ref_hap.clone();
    if rh.cigar.is_none() {
        let mut c = Cigar::new();
        c.push(rh.bases.len(), CigarOperator::Match);
        rh.cigar = Some(c);
    }
    haplotypes.push(rh);
}

fn assembly_status_from_haplotype_list(haplotypes: &[Haplotype]) -> AssemblyStatus {
    if haplotypes.iter().any(|h| !h.is_reference) && haplotypes.len() > 1 {
        AssemblyStatus::AssembledSomeVariation
    } else if haplotypes.len() <= 1 {
        AssemblyStatus::JustAssembledReference
    } else {
        AssemblyStatus::JustAssembledReference
    }
}

pub(crate) fn finalize_assembly_haplotypes(
    haplotypes: &mut Vec<Haplotype>,
    ref_hap: &Haplotype,
    ensure_ref: bool,
) -> AssemblyStatus {
    crate::haplotype::normalize_ref_equivalent_haplotypes(haplotypes, &ref_hap.bases);
    if ensure_ref {
        ensure_reference_haplotype(haplotypes, ref_hap);
    }
    assembly_status_from_haplotype_list(haplotypes)
}
