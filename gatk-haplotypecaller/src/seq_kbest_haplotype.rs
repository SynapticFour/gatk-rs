//! GATK `GraphBasedKBestHaplotypeFinder` on [`SeqGraph`] (`Path.getBases` stitching).

use crate::kbest_haplotype::{cmp_graph_kbest_score, log_penalty, KBestPath};
use crate::seq_graph::SeqGraph;
use crate::seq_kbest_resource_policy::{
    SeqKbestResourcePolicy, SeqKbestRunDiagnostics, LEGACY_MAX_HEAP_PATHS,
};
use gatk_common::{GatkError, GatkResult};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashSet};

/// Heap-length refusal used only by explicit `legacy_1024`. The unset default does not.
const MAX_KBEST_HEAP_PATHS: usize = LEGACY_MAX_HEAP_PATHS;
const MAX_KBEST_PATH_EDGES: usize = 4_096;

#[derive(Debug, Clone)]
struct PathState {
    start: usize,
    edges: Vec<(usize, usize)>,
    last: usize,
    score: f64,
    is_reference: bool,
    /// Edge count as a cheap heap tie-break (full bases sort happens at the end).
    edge_count: usize,
}

impl PathState {
    fn new(start: usize) -> Self {
        Self {
            start,
            edges: Vec::new(),
            last: start,
            score: 0.0,
            is_reference: false,
            edge_count: 0,
        }
    }

    fn extend(&self, graph: &SeqGraph, to: usize, edge_support: u32, total_outgoing: u32) -> Self {
        // Same as read-threading k-best: no `Vec::clone` on the frontier path.
        let mut edges = Vec::with_capacity(self.edges.len() + 1);
        edges.extend_from_slice(&self.edges);
        edges.push((self.last, to));
        let penalty = log_penalty(edge_support, total_outgoing);
        Self {
            start: self.start,
            edges,
            last: to,
            score: self.score + penalty,
            is_reference: self.is_reference && graph.edge_is_ref(self.last, to),
            edge_count: self.edge_count + 1,
        }
    }
}

struct HeapItem {
    score: f64,
    tie: usize,
    path: PathState,
}

impl Ord for HeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_graph_kbest_score(self.score, other.score).then_with(|| other.tie.cmp(&self.tie))
    }
}

impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for HeapItem {
    fn eq(&self, other: &Self) -> bool {
        cmp_graph_kbest_score(self.score, other.score).is_eq() && self.tie == other.tie
    }
}

impl Eq for HeapItem {}

const EDGE_PAIR_BYTES: usize = std::mem::size_of::<(usize, usize)>();

/// Instrumented SeqGraph k-best result (paths + resource diagnostics).
#[derive(Debug, Clone)]
pub struct SeqKbestPolicyReport {
    pub paths: Vec<KBestPath>,
    pub diagnostics: SeqKbestRunDiagnostics,
}

#[derive(Clone, Copy)]
struct CopiedFrontierSnap {
    heap_entries: usize,
    frontier_bytes: usize,
    pathstate_bytes: usize,
    payload_cap_bytes: usize,
    payload_len_bytes: usize,
    heap_vec_capacity_bytes: usize,
}

fn snap_copied_frontier(heap: &BinaryHeap<HeapItem>) -> CopiedFrontierSnap {
    let mut payload_cap = 0usize;
    let mut payload_len = 0usize;
    for it in heap.iter() {
        payload_cap =
            payload_cap.saturating_add(it.path.edges.capacity().saturating_mul(EDGE_PAIR_BYTES));
        payload_len =
            payload_len.saturating_add(it.path.edges.len().saturating_mul(EDGE_PAIR_BYTES));
    }
    let n = heap.len();
    let item_b = std::mem::size_of::<HeapItem>();
    CopiedFrontierSnap {
        heap_entries: n,
        frontier_bytes: n.saturating_mul(item_b).saturating_add(payload_cap),
        pathstate_bytes: n.saturating_mul(std::mem::size_of::<PathState>()),
        payload_cap_bytes: payload_cap,
        payload_len_bytes: payload_len,
        heap_vec_capacity_bytes: heap.capacity().saturating_mul(item_b),
    }
}

fn extra_path_frontier_bytes(path: &PathState) -> usize {
    std::mem::size_of::<HeapItem>()
        .saturating_add(path.edges.capacity().saturating_mul(EDGE_PAIR_BYTES))
}

/// Frontier resource check. Path-edge / expansion caps are separate Peak-RSS guards.
fn blocks_expand(policy: SeqKbestResourcePolicy, snap: CopiedFrontierSnap) -> bool {
    match policy {
        SeqKbestResourcePolicy::Legacy1024 => snap.heap_entries >= MAX_KBEST_HEAP_PATHS,
        SeqKbestResourcePolicy::UnboundedDiagnostic => false,
        SeqKbestResourcePolicy::ByteBudget { max_frontier_bytes } => {
            snap.frontier_bytes >= max_frontier_bytes
        }
    }
}

fn blocks_push(
    policy: SeqKbestResourcePolicy,
    snap: CopiedFrontierSnap,
    extra: &PathState,
) -> bool {
    match policy {
        SeqKbestResourcePolicy::Legacy1024 => snap.heap_entries >= MAX_KBEST_HEAP_PATHS,
        SeqKbestResourcePolicy::UnboundedDiagnostic => false,
        SeqKbestResourcePolicy::ByteBudget { max_frontier_bytes } => {
            snap.frontier_bytes
                .saturating_add(extra_path_frontier_bytes(extra))
                >= max_frontier_bytes
        }
    }
}

fn sample_rss_peak(peak: &mut Option<f64>) {
    if let Some(rss) = crate::runtime_config::current_rss_mib() {
        *peak = Some(match *peak {
            Some(p) => p.max(rss),
            None => rss,
        });
    }
}

fn finish_policy_report(mut report: SeqKbestPolicyReport) -> SeqKbestPolicyReport {
    report.diagnostics.completed_paths = report.paths.len();
    report
}

/// K-best paths on a cleaned sequence graph (GATK `GraphBasedKBestHaplotypeFinder`).
///
/// Default resource policy is [`SeqKbestResourcePolicy::UnboundedDiagnostic`] (unset env).
/// Explicit `legacy_1024` remains available through `GATK_RS_EXPERIMENTAL_KBEST_POLICY`.
pub fn find_best_haplotypes_seq_graph(
    graph: &SeqGraph,
    max_number_of_haplotypes: usize,
) -> GatkResult<Vec<KBestPath>> {
    let policy = SeqKbestResourcePolicy::from_runtime()?;
    let report =
        find_best_haplotypes_seq_graph_with_policy(graph, max_number_of_haplotypes, policy)?;
    if crate::runtime_config::kbest_diagnostics_enabled() {
        eprintln!("{}", report.diagnostics.to_log_line());
    }
    Ok(report.paths)
}

/// SeqGraph k-best with an explicit resource policy (6R.140). Production callers
/// should use [`find_best_haplotypes_seq_graph`] so the unset default stays unbounded.
pub fn find_best_haplotypes_seq_graph_with_policy(
    graph: &SeqGraph,
    max_number_of_haplotypes: usize,
    policy: SeqKbestResourcePolicy,
) -> GatkResult<SeqKbestPolicyReport> {
    let rss_before = crate::runtime_config::current_rss_mib();
    let mut rss_peak = rss_before;
    if max_number_of_haplotypes == 0 {
        return Ok(finish_policy_report(SeqKbestPolicyReport {
            paths: Vec::new(),
            diagnostics: SeqKbestRunDiagnostics {
                requested_k: 0,
                completed_paths: 0,
                policy: policy.name(),
                resource_limit: policy.resource_limit_display(),
                resource_limit_hit: false,
                peak_logical_frontier: 0,
                peak_heap_entries: 0,
                peak_frontier_bytes: 0,
                peak_pathstate_bytes: 0,
                peak_edge_payload_bytes: 0,
                peak_edge_payload_len_bytes: 0,
                peak_heap_vec_capacity_bytes: 0,
                paths_refused: 0,
                expansions: 0,
                rss_before_mib: rss_before,
                rss_peak_mib: rss_peak,
                rss_after_mib: crate::runtime_config::current_rss_mib(),
                accounting: "copied_pathstate_experimental",
            },
        }));
    }
    let source = graph
        .reference_source_vertex()
        .ok_or_else(|| GatkError::algorithm("seq kbest: no reference source vertex"))?;
    let sink = graph
        .reference_sink_vertex()
        .ok_or_else(|| GatkError::algorithm("seq kbest: no reference sink vertex"))?;
    let sinks: HashSet<usize> = HashSet::from([sink]);
    // GATK `KBestHaplotypeFinder.removeCyclesIfNecessary`: on a graph with a cycle, search a
    // copy without the edges and vertices `removeCyclesAndVerticesThatDontLeadToSinks` drops.
    let cut = gatk_cycle_cut(graph, source, &sinks);
    let allowed = |from: usize, to: usize| -> bool {
        match &cut {
            None => true,
            Some((edges, vertices)) => {
                !edges.contains(&(from, to)) && !vertices.contains(&from) && !vertices.contains(&to)
            }
        }
    };

    let mut result = Vec::new();
    let mut heap: BinaryHeap<HeapItem> = BinaryHeap::new();
    heap.push(HeapItem {
        score: 0.0,
        tie: 0,
        path: PathState::new(source),
    });

    let mut vertex_counts = vec![0usize; graph.node_count()];
    // Same Peak bound as read-threading k-best (50k → 12k for dense GIAB shards).
    // Not part of the 6R.140 frontier resource policy.
    const MAX_KBEST_EXPANSIONS: usize = 12_000;
    let mut expansions = 0usize;
    let mut paths_refused = 0usize;
    let mut resource_limit_hit = false;
    let mut peak_logical = heap.len();
    let mut peak_heap = heap.len();
    let mut peak_frontier_bytes = 0usize;
    let mut peak_pathstate_bytes = 0usize;
    let mut peak_payload_cap = 0usize;
    let mut peak_payload_len = 0usize;
    let mut peak_heap_vec_cap = 0usize;

    let mut record = |heap: &BinaryHeap<HeapItem>| {
        let snap = snap_copied_frontier(heap);
        peak_logical = peak_logical.max(snap.heap_entries);
        peak_heap = peak_heap.max(snap.heap_entries);
        peak_frontier_bytes = peak_frontier_bytes.max(snap.frontier_bytes);
        peak_pathstate_bytes = peak_pathstate_bytes.max(snap.pathstate_bytes);
        peak_payload_cap = peak_payload_cap.max(snap.payload_cap_bytes);
        peak_payload_len = peak_payload_len.max(snap.payload_len_bytes);
        peak_heap_vec_cap = peak_heap_vec_cap.max(snap.heap_vec_capacity_bytes);
        snap
    };
    record(&heap);

    while !heap.is_empty() && result.len() < max_number_of_haplotypes {
        if crate::runtime_config::hc_rss_abort_triggered() {
            crate::runtime_config::rss_trace_checkpoint(
                "seq_kbest_rss_abort",
                &format!("expansions={expansions} results={}", result.len()),
            );
            // Do not return `result`. A partial or empty path list is not a
            // completed K-best search.
            return Err(GatkError::memory(
                crate::runtime_config::hc_rss_limit_exceeded_message(),
            ));
        }
        let item = heap.pop().expect("non-empty");
        let path = item.path;
        if sinks.contains(&path.last) {
            result.push(KBestPath {
                start: path.start,
                edges: path.edges,
                score: path.score,
                is_reference: path.is_reference,
            });
            record(&heap);
            continue;
        }
        let snap = record(&heap);
        if path.edges.len() >= MAX_KBEST_PATH_EDGES || expansions >= MAX_KBEST_EXPANSIONS {
            continue;
        }
        if blocks_expand(policy, snap) {
            resource_limit_hit = true;
            paths_refused += 1;
            continue;
        }
        if vertex_counts[path.last] < max_number_of_haplotypes {
            vertex_counts[path.last] += 1;
            expansions += 1;
            let mut outs = graph.outgoing_nodes(path.last);
            outs.retain(|&t| allowed(path.last, t));
            let total: u32 = outs
                .iter()
                .filter_map(|&t| graph.edge_support(path.last, t))
                .sum();
            for to in outs {
                if let Some(support) = graph.edge_support(path.last, to) {
                    let snap = snap_copied_frontier(&heap);
                    let extended = path.extend(graph, to, support, total);
                    if blocks_push(policy, snap, &extended) {
                        resource_limit_hit = true;
                        paths_refused += 1;
                        break;
                    }
                    heap.push(HeapItem {
                        score: extended.score,
                        tie: extended.edge_count,
                        path: extended,
                    });
                    record(&heap);
                }
            }
            if expansions % 32 == 0 {
                sample_rss_peak(&mut rss_peak);
            }
        }
    }

    sort_seq_kbest_paths(graph, &mut result);
    let rss_after = crate::runtime_config::current_rss_mib();
    sample_rss_peak(&mut rss_peak);
    Ok(finish_policy_report(SeqKbestPolicyReport {
        paths: result,
        diagnostics: SeqKbestRunDiagnostics {
            requested_k: max_number_of_haplotypes,
            completed_paths: 0,
            policy: policy.name(),
            resource_limit: policy.resource_limit_display(),
            resource_limit_hit,
            peak_logical_frontier: peak_logical,
            peak_heap_entries: peak_heap,
            peak_frontier_bytes,
            peak_pathstate_bytes,
            peak_edge_payload_bytes: peak_payload_cap,
            peak_edge_payload_len_bytes: peak_payload_len,
            peak_heap_vec_capacity_bytes: peak_heap_vec_cap,
            paths_refused,
            expansions,
            rss_before_mib: rss_before,
            rss_peak_mib: rss_peak,
            rss_after_mib: rss_after,
            accounting: "copied_pathstate_experimental",
        },
    }))
}

/// True if the graph has a directed cycle (jgrapht `CycleDetector.detectCycles`, whole graph).
fn seq_graph_has_cycle(graph: &SeqGraph) -> bool {
    let n = graph.node_count();
    let mut indeg = vec![0usize; n];
    for v in 0..n {
        for t in graph.outgoing_nodes(v) {
            if t < n {
                indeg[t] += 1;
            }
        }
    }
    let mut stack: Vec<usize> = (0..n).filter(|&v| indeg[v] == 0).collect();
    let mut seen = 0usize;
    while let Some(v) = stack.pop() {
        seen += 1;
        for t in graph.outgoing_nodes(v) {
            if t < n {
                indeg[t] -= 1;
                if indeg[t] == 0 {
                    stack.push(t);
                }
            }
        }
    }
    seen < n
}

/// GATK `removeCyclesAndVerticesThatDontLeadToSinks` for one source: `None` when the graph
/// is acyclic (GATK searches the graph as is), otherwise the edges and vertices GATK removes.
///
/// GATK's `parentVertices` is never popped, so it is a visited set: every edge to an already
/// visited vertex is cut (back edges and cross edges alike), and a vertex whose first visit
/// reaches no sink is removed. Sinks are checked before they are marked visited.
pub(crate) fn gatk_cycle_cut(
    graph: &SeqGraph,
    source: usize,
    sinks: &HashSet<usize>,
) -> Option<(HashSet<(usize, usize)>, HashSet<usize>)> {
    if !seq_graph_has_cycle(graph) {
        return None;
    }
    fn walk(
        graph: &SeqGraph,
        v: usize,
        sinks: &HashSet<usize>,
        edges: &mut HashSet<(usize, usize)>,
        vertices: &mut HashSet<usize>,
        visited: &mut HashSet<usize>,
    ) -> bool {
        if sinks.contains(&v) {
            return true;
        }
        visited.insert(v);
        let mut reaches = false;
        for child in graph.outgoing_nodes(v) {
            if visited.contains(&child) {
                edges.insert((v, child));
            } else {
                let r = walk(graph, child, sinks, edges, vertices, visited);
                reaches = reaches || r;
            }
        }
        if !reaches {
            vertices.insert(v);
        }
        reaches
    }
    let mut edges = HashSet::new();
    let mut vertices = HashSet::new();
    let mut visited = HashSet::new();
    walk(
        graph,
        source,
        sinks,
        &mut edges,
        &mut vertices,
        &mut visited,
    );
    Some((edges, vertices))
}

/// Production Peak-RSS caps on SeqGraph k-best (absent from Java
/// `GraphBasedKBestHaplotypeFinder`). Forensic comparison only — production search
/// is unchanged.
pub const SEQ_KBEST_PRODUCTION_MAX_HEAP: usize = 1_024;
pub const SEQ_KBEST_PRODUCTION_MAX_EXPANSIONS: usize = 12_000;
pub const SEQ_KBEST_PRODUCTION_MAX_PATH_EDGES: usize = 4_096;

/// Layout of production k-best live objects. Forensic accounting only.
#[derive(Debug, Clone, Copy)]
pub struct SeqKbestProductionLayout {
    pub path_state_bytes: usize,
    pub heap_item_bytes: usize,
    pub edge_pair_bytes: usize,
}

/// Optional Peak-RSS bounds. `None` means unbounded (Java `PriorityQueue` has no cap).
#[derive(Debug, Clone, Copy)]
pub struct SeqKbestCapPolicy {
    pub max_heap_paths: Option<usize>,
    pub max_expansions: Option<usize>,
    pub max_path_edges: Option<usize>,
    /// Forensic only. If `Some(n)`, keep at most `n` heap entries ending at the
    /// same vertex (retain higher scores). `None` is production insert semantics.
    pub max_heap_paths_per_dest: Option<usize>,
}

impl SeqKbestCapPolicy {
    pub fn production() -> Self {
        Self {
            max_heap_paths: Some(SEQ_KBEST_PRODUCTION_MAX_HEAP),
            max_expansions: Some(SEQ_KBEST_PRODUCTION_MAX_EXPANSIONS),
            max_path_edges: Some(SEQ_KBEST_PRODUCTION_MAX_PATH_EDGES),
            max_heap_paths_per_dest: None,
        }
    }

    pub fn unbounded() -> Self {
        Self {
            max_heap_paths: None,
            max_expansions: None,
            max_path_edges: None,
            max_heap_paths_per_dest: None,
        }
    }
}

/// One edge's contribution to a k-best path score.
#[derive(Debug, Clone)]
pub struct SeqKbestEdgeTerm {
    pub from: usize,
    pub to: usize,
    pub edge_support: u32,
    pub total_outgoing: u32,
    pub penalty: f64,
    pub is_ref: bool,
}

/// First time a needle sequence was collected as a completed sink path.
#[derive(Debug, Clone)]
pub struct SeqKbestNeedleHit {
    pub sink_ordinal: usize,
    pub score: f64,
    pub n_edges: usize,
    pub rank_after_sort: Option<usize>,
}

/// First successor insertion refused because `max_heap_paths` was already reached.
/// Forensic only — production search is unchanged.
#[derive(Debug, Clone)]
pub struct SeqKbestExpandRefuse {
    pub pop_count: usize,
    pub expansions: usize,
    pub result_len: usize,
    pub heap_len_at_refuse: usize,
    pub parent_score: f64,
    pub parent_n_edges: usize,
    pub parent_last: usize,
    pub parent_start: usize,
    pub parent_edges: Vec<(usize, usize)>,
    pub n_outs: usize,
    pub n_inserted_this_expand: usize,
    pub inserted_tos: Vec<(usize, f64, u32)>,
    pub refused_tos: Vec<(usize, f64, u32)>,
}

/// Compact heap-entry view at the first expand-refuse. Forensic only.
#[derive(Debug, Clone)]
pub struct SeqKbestHeapEntryView {
    pub last: usize,
    pub start: usize,
    pub n_edges: usize,
    pub score: f64,
    pub is_sink: bool,
    pub edges_fnv: u64,
    pub bases_fnv: u64,
    pub prefix8_fnv: u64,
    pub prefix16_fnv: u64,
}

/// Heap + visit counts at the first `max_heap_paths` successor refuse.
#[derive(Debug, Clone)]
pub struct SeqKbestFirstRefuseSnapshot {
    pub vertex_counts: Vec<usize>,
    pub heap: Vec<SeqKbestHeapEntryView>,
    pub inserted_tos: Vec<(usize, f64, u32)>,
}

/// Forensic allocator/RSS accounting for one SeqGraph k-best run.
///
/// Payload bytes use `Vec::capacity` (not `len`) × 16 B per edge pair.
/// Inline bytes use `BinaryHeap` capacity × `size_of::<HeapItem>()` (includes
/// `PathState` / `Vec` headers). Allocator rounding is **not** included.
/// RSS fields are process RSS, not object-precise; treat as deltas.
#[derive(Debug, Clone, Default)]
pub struct SeqKbestFrontierMem {
    pub peak_logical: usize,
    pub peak_heap_len: usize,
    pub peak_heap_capacity: usize,
    pub peak_edge_len: usize,
    pub peak_edge_cap: usize,
    pub peak_sum_edge_len: usize,
    pub peak_sum_edge_cap: usize,
    pub peak_inline_bytes: usize,
    pub peak_payload_len_bytes: usize,
    pub peak_payload_cap_bytes: usize,
    pub peak_frontier_bytes: usize,
    pub peak_result_n: usize,
    pub peak_result_payload_cap_bytes: usize,
    pub peak_frontier_plus_results_bytes: usize,
    pub rss_before_mib: Option<f64>,
    pub rss_peak_mib: Option<f64>,
    pub rss_after_mib: Option<f64>,
    pub rss_samples: u32,
    pub rss_aborted: bool,
}

/// Forensic trace of one SeqGraph k-best run. Does not alter production search.
#[derive(Debug, Clone)]
pub struct SeqKbestForensicReport {
    pub paths: Vec<KBestPath>,
    pub expansions: usize,
    pub max_heap: usize,
    /// Copied-`PathState` frontier accounting. Production search is unchanged.
    pub mem: SeqKbestFrontierMem,
    pub pop_count: usize,
    pub skip_heap_full_at_pop: usize,
    pub skip_heap_full_at_expand: usize,
    pub skip_expansion_cap: usize,
    pub skip_path_edge_cap: usize,
    pub vertex_visit_refused: usize,
    pub heap_remaining: usize,
    pub needles_in_result: Vec<Option<SeqKbestNeedleHit>>,
    pub needles_on_remaining_heap: Vec<bool>,
    pub first_expand_refuse: Option<SeqKbestExpandRefuse>,
    pub heap_first_hit_cap_pop: Option<usize>,
    pub expand_refuses: Vec<SeqKbestExpandRefuse>,
    pub first_refuse_snapshot: Option<SeqKbestFirstRefuseSnapshot>,
}

pub(crate) fn sort_seq_kbest_paths(graph: &SeqGraph, result: &mut [KBestPath]) {
    result.sort_by(|a, b| {
        b.score
            .partial_cmp(&a.score)
            .unwrap_or(Ordering::Equal)
            .then_with(|| {
                let ab = graph.path_bases_bytes(a.start, &a.edges);
                let bb = graph.path_bases_bytes(b.start, &b.edges);
                bb.cmp(&ab)
            })
    });
}

#[cfg(test)]
mod tests {
    #[test]
    fn cyclic_graph_is_searched_without_gatk_cycle_cut_edges() {
        // rust_only_05 after the first simplify: ref 637 -> G75 -> 638, alt 637 -> A75 -> 638
        // with a self-loop A75 -> A75. GATK cuts the self-loop and finds exactly two paths.
        let mut g = crate::seq_graph::SeqGraph::empty_for_test(10);
        let src = g.add_seq_vertex(b"AAAA".to_vec());
        let refm = g.add_seq_vertex(b"GCCC".to_vec());
        let alt = g.add_seq_vertex(b"ACCC".to_vec());
        let snk = g.add_seq_vertex(b"TTTT".to_vec());
        g.add_or_update_edge(src, refm, 1, true);
        g.add_or_update_edge(src, alt, 24, false);
        g.add_or_update_edge(alt, snk, 8, false);
        g.add_or_update_edge(alt, alt, 2, false);
        g.add_or_update_edge(refm, snk, 1, true);
        let sinks = std::collections::HashSet::from([snk]);
        let (edges, vertices) = super::gatk_cycle_cut(&g, src, &sinks).expect("cyclic");
        assert_eq!(edges, std::collections::HashSet::from([(alt, alt)]));
        assert!(vertices.is_empty());
        let paths = super::find_best_haplotypes_seq_graph(&g, 128).unwrap();
        assert_eq!(paths.len(), 2);
    }

    use super::*;
    use crate::assembly::AssemblyGraph;

    /// One bubble: competing branches with supports 40 vs 5. No genomic coordinates.
    fn diamond_40_vs_5() -> crate::seq_graph::SeqGraph {
        let mut g = AssemblyGraph::new(3).unwrap();
        let src = g.ensure_node(b"AAA");
        let ref_mid = g.ensure_node(b"AAC");
        let alt_mid = g.ensure_node(b"AAG");
        let snk = g.ensure_node(b"ACT");
        g.add_edge_support(src, ref_mid, 40);
        g.add_edge_support(src, alt_mid, 5);
        g.add_edge_support(ref_mid, snk, 40);
        g.add_edge_support(alt_mid, snk, 5);
        g.ref_edges.insert((src, ref_mid));
        g.ref_edges.insert((ref_mid, snk));
        g.ref_nodes.insert(src);
        g.ref_nodes.insert(ref_mid);
        g.ref_nodes.insert(snk);
        g.ref_source_kmer = Some(std::sync::Arc::from(b"AAA".as_slice()));
        crate::seq_graph::SeqGraph::from_assembly_graph(&g)
    }

    fn path_has_kmer(seq: &crate::seq_graph::SeqGraph, path: &KBestPath, kmer: &[u8]) -> bool {
        seq.path_bases_bytes(path.start, &path.edges)
            .windows(kmer.len())
            .any(|w| w == kmer)
    }

    /// 6R.52 regression (coordinate-free).
    ///
    /// Java `GraphBasedKBestHaplotypeFinder.findBestHaplotypes` polls **highest**
    /// `KBestHaplotype.score` first (`comparingDouble(score).reversed()`). Scores are
    /// accumulated `log10(edgeMult / outMult)` (≤ 0). k=1 must return the high-support
    /// branch (`AAC`, 40), not `AAG` (5).
    #[test]
    fn seq_kbest_k1_returns_high_multiplicity_branch() {
        let seq = diamond_40_vs_5();
        let paths = find_best_haplotypes_seq_graph(&seq, 1).expect("kbest");
        assert_eq!(paths.len(), 1);
        let bases = seq.path_bases_bytes(paths[0].start, &paths[0].edges);
        assert!(
            path_has_kmer(&seq, &paths[0], b"AAC"),
            "k=1 must return the 40-support branch first; got {:?}",
            String::from_utf8_lossy(&bases)
        );
        assert!(
            !path_has_kmer(&seq, &paths[0], b"AAG"),
            "k=1 must not return the 5-support branch first; got {:?}",
            String::from_utf8_lossy(&bases)
        );
    }

    #[test]
    fn seq_kbest_k2_high_support_path_is_first() {
        let seq = diamond_40_vs_5();
        let paths = find_best_haplotypes_seq_graph(&seq, 2).expect("kbest");
        assert_eq!(paths.len(), 2);
        assert!(path_has_kmer(&seq, &paths[0], b"AAC"));
        assert!(path_has_kmer(&seq, &paths[1], b"AAG"));
        assert!(
            paths[0].score > paths[1].score,
            "high-support path must have the higher (less negative) score"
        );
    }

    /// Equal-support diamond: scores match; Java PQ then uses reversed `getBases`.
    /// When both paths are collected, Rust's post-sort matches that result order.
    fn diamond_equal_support() -> crate::seq_graph::SeqGraph {
        let mut g = AssemblyGraph::new(3).unwrap();
        let src = g.ensure_node(b"AAA");
        let mid_c = g.ensure_node(b"AAC");
        let mid_g = g.ensure_node(b"AAG");
        let snk = g.ensure_node(b"ACT");
        g.add_edge_support(src, mid_c, 10);
        g.add_edge_support(src, mid_g, 10);
        g.add_edge_support(mid_c, snk, 10);
        g.add_edge_support(mid_g, snk, 10);
        g.ref_edges.insert((src, mid_c));
        g.ref_edges.insert((mid_c, snk));
        g.ref_nodes.insert(src);
        g.ref_nodes.insert(mid_c);
        g.ref_nodes.insert(snk);
        g.ref_source_kmer = Some(std::sync::Arc::from(b"AAA".as_slice()));
        crate::seq_graph::SeqGraph::from_assembly_graph(&g)
    }

    #[test]
    fn seq_kbest_equal_score_k2_sorts_by_reverse_bases() {
        let seq = diamond_equal_support();
        let paths = find_best_haplotypes_seq_graph(&seq, 2).expect("kbest");
        assert_eq!(paths.len(), 2);
        assert!((paths[0].score - paths[1].score).abs() < 1e-12);
        let b0 = seq.path_bases_bytes(paths[0].start, &paths[0].edges);
        let b1 = seq.path_bases_bytes(paths[1].start, &paths[1].edges);
        assert!(
            b0 >= b1,
            "Java thenComparing(getBases, reversed) + Rust post-sort: lexicographically larger first; got {:?} then {:?}",
            String::from_utf8_lossy(&b0),
            String::from_utf8_lossy(&b1)
        );
    }

    /// Heap tie during search is still `edge_count`, not Java `getBases`.
    /// Both diamond arms have 2 edges, so k=1 winner is not pinned to Java's bases order.
    /// This test only records that exactly one equal-score arm is returned (K truncation).
    #[test]
    fn seq_kbest_equal_score_k1_returns_exactly_one_arm() {
        let seq = diamond_equal_support();
        let paths = find_best_haplotypes_seq_graph(&seq, 1).expect("kbest");
        assert_eq!(paths.len(), 1);
        let has_c = path_has_kmer(&seq, &paths[0], b"AAC");
        let has_g = path_has_kmer(&seq, &paths[0], b"AAG");
        assert!(has_c ^ has_g, "k=1 must pick exactly one equal-score arm");
    }

    #[test]
    fn seq_kbest_heap_highest_finite_score_is_greater() {
        let high = HeapItem {
            score: -0.1,
            tie: 99,
            path: PathState::new(0),
        };
        let low = HeapItem {
            score: -0.9,
            tie: 1,
            path: PathState::new(0),
        };
        assert!(
            high > low,
            "BinaryHeap must pop the higher numerical score first"
        );
        assert_eq!(cmp_graph_kbest_score(-0.1, -0.9), Ordering::Greater);
        assert_eq!(cmp_graph_kbest_score(0.0, -1.0), Ordering::Greater);
        let nan = HeapItem {
            score: f64::NAN,
            tie: 0,
            path: PathState::new(0),
        };
        let finite = HeapItem {
            score: -100.0,
            tie: 0,
            path: PathState::new(0),
        };
        assert!(finite > nan, "NaN must not occupy the BinaryHeap head");
    }

    #[test]
    fn seq_kbest_heap_equal_score_prefers_fewer_edges() {
        let few = HeapItem {
            score: -0.5,
            tie: 2,
            path: PathState::new(0),
        };
        let many = HeapItem {
            score: -0.5,
            tie: 3,
            path: PathState::new(0),
        };
        assert_eq!(cmp_graph_kbest_score(-0.5, -0.5), Ordering::Equal);
        assert!(
            few > many,
            "existing SeqGraph heap tie: fewer edges is Greater (polled first)"
        );
    }

    #[test]
    fn seq_kbest_score_is_sum_of_log10_multiplicity_ratios() {
        let seq = diamond_40_vs_5();
        let paths = find_best_haplotypes_seq_graph(&seq, 2).expect("kbest");
        for p in &paths {
            let terms = seq_kbest_path_score_terms(&seq, p);
            let sum: f64 = terms.iter().map(|t| t.penalty).sum();
            assert!(
                (sum - p.score).abs() < 1e-12,
                "score must be sum of edge log-penalties"
            );
            assert!(
                terms.iter().all(|t| t.penalty <= 0.0),
                "each log10(mult/out) term is ≤ 0"
            );
            for t in &terms {
                let expect = log_penalty(t.edge_support, t.total_outgoing);
                assert!((t.penalty - expect).abs() < 1e-15);
            }
        }
        let high = &paths[0];
        let terms = seq_kbest_path_score_terms(&seq, high);
        assert_eq!(high.edges.len(), 2);
        let expected = log_penalty(40, 45) + log_penalty(40, 40);
        assert!(
            (high.score - expected).abs() < 1e-12,
            "high-support arm: branch then unique continuation (penalty 0); got {} expected {}",
            high.score,
            expected
        );
        assert_eq!(
            terms
                .iter()
                .filter(|t| t.total_outgoing != t.edge_support)
                .count(),
            1
        );
    }

    #[test]
    fn seq_kbest_forensic_production_caps_match_production_search() {
        let seq = diamond_40_vs_5();
        let prod = find_best_haplotypes_seq_graph(&seq, 2).expect("prod");
        let forensic = find_best_haplotypes_seq_graph_forensic(
            &seq,
            2,
            2,
            SeqKbestCapPolicy::production(),
            &[],
        )
        .expect("forensic");
        assert_eq!(forensic.paths.len(), prod.len());
        for (a, b) in forensic.paths.iter().zip(prod.iter()) {
            assert!((a.score - b.score).abs() < 1e-15);
            assert_eq!(a.edges, b.edges);
        }
        assert_eq!(forensic.skip_heap_full_at_pop, 0);
        assert_eq!(forensic.skip_expansion_cap, 0);
    }

    #[test]
    fn seq_kbest_k1_cutoff_omits_walkable_lower_score_arm() {
        let seq = diamond_40_vs_5();
        let k1 = find_best_haplotypes_seq_graph_forensic(
            &seq,
            1,
            1,
            SeqKbestCapPolicy::production(),
            &[b"AAG"],
        )
        .expect("k1");
        let k2 = find_best_haplotypes_seq_graph_forensic(
            &seq,
            2,
            2,
            SeqKbestCapPolicy::production(),
            &[b"AAG"],
        )
        .expect("k2");
        assert!(k1.needles_in_result[0].is_none());
        assert!(k2.needles_in_result[0].is_some());
        assert_eq!(
            k2.needles_in_result[0].as_ref().unwrap().rank_after_sort,
            Some(1)
        );
    }

    #[test]
    fn resource_policy_default_is_unbounded_on_diamond() {
        let seq = diamond_40_vs_5();
        let policy = SeqKbestResourcePolicy::from_runtime().expect("policy");
        assert_eq!(policy, SeqKbestResourcePolicy::UnboundedDiagnostic);
        let def = find_best_haplotypes_seq_graph(&seq, 2).expect("default");
        let unbounded = find_best_haplotypes_seq_graph_with_policy(
            &seq,
            2,
            SeqKbestResourcePolicy::UnboundedDiagnostic,
        )
        .expect("unbounded");
        assert_eq!(unbounded.diagnostics.policy, "unbounded_diagnostic");
        assert_eq!(unbounded.diagnostics.resource_limit, "none");
        assert!(!unbounded.diagnostics.resource_limit_hit);
        assert_eq!(def.len(), unbounded.paths.len());
        for i in 0..def.len() {
            assert_eq!(def[i].edges, unbounded.paths[i].edges);
            assert_eq!(def[i].score.to_bits(), unbounded.paths[i].score.to_bits());
        }
        // This diamond never reaches 1024, so explicit legacy agrees and does not refuse.
        let legacy =
            find_best_haplotypes_seq_graph_with_policy(&seq, 2, SeqKbestResourcePolicy::Legacy1024)
                .expect("legacy");
        assert_eq!(legacy.diagnostics.policy, "legacy_1024");
        assert!(!legacy.diagnostics.resource_limit_hit);
        assert_eq!(legacy.diagnostics.paths_refused, 0);
        assert_eq!(def.len(), legacy.paths.len());
    }

    #[test]
    fn unbounded_disables_heap_len_refusal_predicate() {
        let snap_full = CopiedFrontierSnap {
            heap_entries: 1024,
            frontier_bytes: 1,
            pathstate_bytes: 1,
            payload_cap_bytes: 1,
            payload_len_bytes: 1,
            heap_vec_capacity_bytes: 1,
        };
        assert!(blocks_expand(SeqKbestResourcePolicy::Legacy1024, snap_full));
        assert!(!blocks_expand(
            SeqKbestResourcePolicy::UnboundedDiagnostic,
            snap_full
        ));
        assert!(blocks_expand(
            SeqKbestResourcePolicy::ByteBudget {
                max_frontier_bytes: 1
            },
            CopiedFrontierSnap {
                heap_entries: 2,
                frontier_bytes: 1,
                pathstate_bytes: 1,
                payload_cap_bytes: 0,
                payload_len_bytes: 0,
                heap_vec_capacity_bytes: 1,
            }
        ));
    }

    #[test]
    fn byte_budget_can_be_selected_and_does_not_equal_logical_count() {
        let seq = diamond_40_vs_5();
        let generous = find_best_haplotypes_seq_graph_with_policy(
            &seq,
            2,
            SeqKbestResourcePolicy::ByteBudget {
                max_frontier_bytes:
                    crate::seq_kbest_resource_policy::DIAGNOSTIC_GENEROUS_BYTE_BUDGET,
            },
        )
        .expect("generous");
        assert_eq!(generous.diagnostics.policy, "byte_budget");
        assert!(!generous.diagnostics.resource_limit_hit);
        assert_eq!(generous.paths.len(), 2);
        assert_ne!(
            generous.diagnostics.peak_frontier_bytes, generous.diagnostics.peak_logical_frontier,
            "byte accounting must not silently equal logical-state count"
        );
        let tiny = find_best_haplotypes_seq_graph_with_policy(
            &seq,
            2,
            SeqKbestResourcePolicy::ByteBudget {
                max_frontier_bytes: 1,
            },
        )
        .expect("tiny");
        assert!(tiny.diagnostics.resource_limit_hit);
        assert!(tiny.diagnostics.paths_refused > 0);
    }

    #[test]
    fn rss_limit_not_triggered_seq_kbest_returns_ok() {
        assert!(
            !crate::runtime_config::hc_rss_abort_triggered(),
            "process RSS already crossed GATK_RS_HC_RSS_ABORT_MIB"
        );
        let seq = diamond_40_vs_5();
        let paths = find_best_haplotypes_seq_graph(&seq, 2).expect("completed search");
        assert_eq!(paths.len(), 2);
        let policy = SeqKbestResourcePolicy::from_runtime().expect("policy");
        assert_eq!(policy, SeqKbestResourcePolicy::UnboundedDiagnostic);
        assert_eq!(SEQ_KBEST_PRODUCTION_MAX_EXPANSIONS, 12_000);
        assert_eq!(SEQ_KBEST_PRODUCTION_MAX_PATH_EDGES, 4_096);
        assert_eq!(LEGACY_MAX_HEAP_PATHS, 1_024);
    }

    /// RSS abort must be `Err`, not `Ok` with a partial path vector.
    ///
    /// `hc_rss_abort_mib` caches the env in a process `OnceLock`, so the assertion
    /// runs in a child of this test binary with `GATK_RS_HC_RSS_ABORT_MIB=1`.
    /// The child is identified by a test-only argument, not another env read.
    #[test]
    fn rss_abort_is_memory_error_not_partial_ok() {
        // Positional so libtest treats it as a filter. `--exact` still selects
        // this test by its full name; the token only marks the respawned child.
        const CHILD: &str = "rss-abort-contract-child";
        if !std::env::args().any(|arg| arg == CHILD) {
            let exe = std::env::current_exe().expect("test exe");
            let output = std::process::Command::new(&exe)
                .args([
                    "seq_kbest_haplotype::tests::rss_abort_is_memory_error_not_partial_ok",
                    "--exact",
                    "--test-threads=1",
                    "--nocapture",
                    CHILD,
                ])
                .env("GATK_RS_HC_RSS_ABORT_MIB", "1")
                .output()
                .expect("spawn abort child");
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(
                output.status.success(),
                "abort child failed: {}\n{stdout}\n{stderr}",
                output.status
            );
            assert!(
                stdout.contains("1 passed"),
                "abort child did not run the assertion:\n{stdout}\n{stderr}"
            );
            return;
        }

        let seq = diamond_40_vs_5();
        let err = find_best_haplotypes_seq_graph(&seq, 2).expect_err("abort must be Err");
        let text = err.to_string();
        assert!(text.starts_with("Memory error:"), "{text}");
        assert!(text.contains("HaplotypeCaller K-best"), "{text}");
        assert!(text.contains("GATK_RS_HC_RSS_ABORT_MIB"), "{text}");
        assert!(text.contains("1 MiB"), "{text}");
        assert_eq!(err.classification(), gatk_common::GatkErrorClass::Internal);
        assert_eq!(gatk_common::gatk_cli_exit_code(&err), 1);
        assert!(
            find_best_haplotypes_seq_graph_with_policy(
                &seq,
                2,
                SeqKbestResourcePolicy::Legacy1024,
            )
            .is_err(),
            "with_policy must not return a partial path vector"
        );
        assert_canonical_graph_kbest_abort();

        // chr1:1-32 warmup has no active assembly, so it never reaches this check.
        // The GIAB window does. Skip only when that local fixture is absent.
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
        let ref_fa = root.join("parity/realworld/assets/hs37d5.simple.fa");
        let bam = root.join("parity/giab/runs/local-pairhmm-diff/HG001.20-29455000-29456500.bam");
        if ref_fa.is_file() && bam.is_file() {
            let out = std::env::temp_dir().join("gatk_rs_7r20_rss_abort.vcf");
            let _ = std::fs::remove_file(&out);
            let mut config = gatk_common::GatkConfig::new("HaplotypeCaller".to_string());
            config.set_reference(ref_fa.to_string_lossy().to_string());
            config.add_input_file(bam.to_string_lossy().to_string());
            config.set_output_vcf(out.to_string_lossy().to_string());
            config.set_parameter("intervals".to_string(), "20:29455000-29456500".to_string());
            config.validate().expect("valid config");
            let err = crate::run_haplotype_caller(&config).expect_err("aborted HC must not be Ok");
            let shown = err.to_string();
            assert!(shown.contains("Memory error"), "{shown}");
            assert_eq!(gatk_common::gatk_cli_exit_code(&err), 1);
            if out.is_file() {
                let body = std::fs::read_to_string(&out).unwrap_or_default();
                let data: Vec<_> = body
                    .lines()
                    .filter(|line| !line.is_empty() && !line.starts_with('#'))
                    .collect();
                assert!(
                    data.is_empty(),
                    "variant records emitted after RSS abort: {data:?}\n{body}"
                );
            }
        }
    }

    /// Production default on the canonical 20:29455745-29455993 graph (end not rewritten).
    /// Explicit `legacy_1024` keeps the historical 1024 refusal on the same graph.
    #[test]
    fn default_policy_canonical_frontier_exceeds_1024_legacy_still_bounds() {
        let Some(seq) = canonical_production_k25_seq() else {
            eprintln!("skip: canonical BAM/reference absent");
            return;
        };
        assert!(
            crate::runtime_config::hc_rss_abort_mib().is_none(),
            "GATK_RS_HC_RSS_ABORT_MIB must be unset for this success-path proof"
        );
        assert_eq!(seq.node_count(), 57);
        assert_eq!(seq.edge_count(), 82);
        let target = -3.0279336364708747_f64;

        let def = find_best_haplotypes_seq_graph(&seq, 128).expect("default k-best");
        let unbounded = find_best_haplotypes_seq_graph_with_policy(
            &seq,
            128,
            SeqKbestResourcePolicy::UnboundedDiagnostic,
        )
        .expect("explicit unbounded");
        assert_eq!(
            SeqKbestResourcePolicy::from_runtime().expect("policy"),
            SeqKbestResourcePolicy::UnboundedDiagnostic
        );
        for report in [&unbounded] {
            let d = &report.diagnostics;
            assert_eq!(d.policy, "unbounded_diagnostic");
            assert_eq!(d.requested_k, 128);
            assert_eq!(d.completed_paths, 128);
            assert_eq!(d.peak_logical_frontier, 1455);
            assert!(d.peak_logical_frontier > 1024);
            assert_eq!(d.paths_refused, 0);
            assert!(!d.resource_limit_hit);
            assert_eq!(d.expansions, 2580);
            assert!(d.expansions < SEQ_KBEST_PRODUCTION_MAX_EXPANSIONS);
            assert!(report
                .paths
                .iter()
                .all(|p| p.edges.len() < SEQ_KBEST_PRODUCTION_MAX_PATH_EDGES));
            assert!(
                report
                    .paths
                    .iter()
                    .any(|p| p.score.to_bits() == target.to_bits()),
                "target score missing under unbounded"
            );
        }
        assert_eq!(def.len(), 128);
        assert!(def.iter().any(|p| p.score.to_bits() == target.to_bits()));
        let d = &unbounded.diagnostics;
        eprintln!(
            "7R22\tkbest\tpolicy={} k={} visit_limit={} peak={} refused={} expansions={} completed={} peak_bytes={} rss_before={} rss_peak={} rss_after={} limit_hit={}",
            d.policy,
            d.requested_k,
            d.requested_k,
            d.peak_logical_frontier,
            d.paths_refused,
            d.expansions,
            d.completed_paths,
            d.peak_frontier_bytes,
            d.rss_before_mib.map(|v| format!("{v:.3}")).unwrap_or_else(|| "NA".into()),
            d.rss_peak_mib.map(|v| format!("{v:.3}")).unwrap_or_else(|| "NA".into()),
            d.rss_after_mib.map(|v| format!("{v:.3}")).unwrap_or_else(|| "NA".into()),
            d.resource_limit_hit
        );

        let legacy = find_best_haplotypes_seq_graph_with_policy(
            &seq,
            128,
            SeqKbestResourcePolicy::Legacy1024,
        )
        .expect("legacy");
        let d = &legacy.diagnostics;
        assert_eq!(d.policy, "legacy_1024");
        assert_eq!(d.requested_k, 128);
        assert_eq!(d.completed_paths, 128);
        assert_eq!(d.peak_logical_frontier, 1024);
        assert_eq!(d.paths_refused, 424);
        assert!(d.resource_limit_hit);
        assert_eq!(d.expansions, 2754);
        assert!(d.expansions < SEQ_KBEST_PRODUCTION_MAX_EXPANSIONS);
        assert!(legacy
            .paths
            .iter()
            .all(|p| p.score.to_bits() != target.to_bits()));
    }

    #[cfg(test)]
    fn canonical_production_k25_seq() -> Option<crate::seq_graph::SeqGraph> {
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
        let ref_fasta = root.join("parity/realworld/assets/hs37d5.simple.fa");
        let bam = root.join("parity/giab/runs/local-pairhmm-diff/HG001.20-29455000-29456500.bam");
        if !ref_fasta.is_file() || !bam.is_file() {
            return None;
        }
        let dict = gatk_core::reference::SequenceDictionary::from_fasta_path(&ref_fasta).unwrap();
        let specs = gatk_core::reference::parse_intervals_cli_string(&dict, "20:29455000-29456500")
            .unwrap();
        let walk = crate::traverse_assembly_region_walker(
            &dict,
            &specs,
            &ref_fasta,
            &bam,
            &crate::ReadFilterParams::gatk_standard_hc(),
            &crate::WalkerTraversalConfig::gatk_haplotype_caller_production(100),
        )
        .unwrap();
        let region = crate::flatten_assembly_regions(&walk)
            .into_iter()
            .find(|r| {
                matches!(
                    crate::call_disposition(r),
                    crate::AssemblyRegionCallDisposition::ActiveFull
                ) && r.start.get() <= 29_455_902
                    && r.end.get() >= 29_455_902
            })
            .unwrap();
        let mut cf = region;
        let args = crate::CallRegionArgs::strict_java();
        let mut cache = gatk_core::reference::ReferenceWindowCache::new(ref_fasta, 4);
        let reference =
            crate::assembly_region_finalize::assembly_reference_read(&dict, &mut cache, &cf)
                .unwrap();
        let arcs = std::mem::take(&mut cf.reads);
        let (_kept, owned) = crate::shared_bam::split_shared_for_finalize(arcs);
        let finalized = crate::assembly_region_finalize::finalize_owned_bam_records(
            owned,
            &cf,
            args.assemble.correct_overlapping_base_qualities,
            crate::assembly_region_finalize::gatk_min_tail_quality_for_assembly(
                args.assemble.assembler.min_base_quality,
            ),
            false,
        );
        let reads = crate::assembly_based_caller::apply_read_error_correction(
            &finalized,
            &args.assemble.read_error_correction,
            reference.bases.as_slice(),
        )
        .unwrap();
        let graph_ref =
            crate::assembly_region_finalize::create_graph_reference_read(&reference, &cf, &dict);
        let mut assembler = args.assemble.assembler.clone();
        assembler.dangling_java_exact = true;
        let allow_lc =
            assembler.dont_increase_kmer_sizes_for_cycles || assembler.allow_low_complexity_graphs;
        let allow_nu = assembler.allow_non_unique_kmers_in_ref;
        let graph = crate::read_threading_assembler::build_threading_graph_for_seq_assembly(
            &graph_ref, &reads, 25, &assembler, allow_lc, allow_nu,
        )
        .unwrap()
        .unwrap();
        let mut seq = crate::seq_graph::SeqGraph::from_assembly_graph(&graph);
        seq.clean_non_ref_paths();
        let _ = seq.cleanup_seq_graph();
        Some(seq)
    }

    #[cfg(test)]
    fn assert_canonical_graph_kbest_abort() {
        let root = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..");
        let ref_fasta = root.join("parity/realworld/assets/hs37d5.simple.fa");
        let bam = root.join("parity/giab/runs/local-pairhmm-diff/HG001.20-29455000-29456500.bam");
        if !ref_fasta.is_file() || !bam.is_file() {
            return;
        }
        let dict = gatk_core::reference::SequenceDictionary::from_fasta_path(&ref_fasta).unwrap();
        let specs = gatk_core::reference::parse_intervals_cli_string(&dict, "20:29455000-29456500")
            .unwrap();
        let walk = crate::traverse_assembly_region_walker(
            &dict,
            &specs,
            &ref_fasta,
            &bam,
            &crate::ReadFilterParams::gatk_standard_hc(),
            &crate::WalkerTraversalConfig::gatk_haplotype_caller_production(100),
        )
        .unwrap();
        let region = crate::flatten_assembly_regions(&walk)
            .into_iter()
            .find(|r| {
                matches!(
                    crate::call_disposition(r),
                    crate::AssemblyRegionCallDisposition::ActiveFull
                ) && r.start.get() <= 29_455_902
                    && r.end.get() >= 29_455_902
            })
            .unwrap();
        let mut cf = region;
        cf.end = crate::GenomePosition::new_1based(29_455_994);
        cf.extended_end = crate::GenomePosition::new_1based(29_456_094);
        let args = crate::CallRegionArgs::strict_java();
        let mut cache = gatk_core::reference::ReferenceWindowCache::new(ref_fasta, 4);
        let reference =
            crate::assembly_region_finalize::assembly_reference_read(&dict, &mut cache, &cf)
                .unwrap();
        let arcs = std::mem::take(&mut cf.reads);
        let (_kept, owned) = crate::shared_bam::split_shared_for_finalize(arcs);
        let finalized = crate::assembly_region_finalize::finalize_owned_bam_records(
            owned,
            &cf,
            args.assemble.correct_overlapping_base_qualities,
            crate::assembly_region_finalize::gatk_min_tail_quality_for_assembly(
                args.assemble.assembler.min_base_quality,
            ),
            false,
        );
        let reads = crate::assembly_based_caller::apply_read_error_correction(
            &finalized,
            &args.assemble.read_error_correction,
            reference.bases.as_slice(),
        )
        .unwrap();
        let graph_ref =
            crate::assembly_region_finalize::create_graph_reference_read(&reference, &cf, &dict);
        let mut assembler = args.assemble.assembler.clone();
        assembler.dangling_java_exact = true;
        let graph = crate::read_threading_assembler::build_threading_graph_for_seq_assembly(
            &graph_ref, &reads, 25, &assembler, false, false,
        )
        .unwrap()
        .unwrap();
        let mut seq = crate::seq_graph::SeqGraph::from_assembly_graph(&graph);
        seq.clean_non_ref_paths();
        let _ = seq.cleanup_seq_graph();
        let err = find_best_haplotypes_seq_graph_with_policy(
            &seq,
            128,
            SeqKbestResourcePolicy::UnboundedDiagnostic,
        )
        .expect_err("canonical k-best rss abort");
        let text = err.to_string();
        assert!(text.starts_with("Memory error:"), "{text}");
        assert!(text.contains("HaplotypeCaller K-best"), "{text}");
        assert!(text.contains("GATK_RS_HC_RSS_ABORT_MIB"), "{text}");
        assert!(find_best_haplotypes_seq_graph(&seq, 128).is_err());
    }
}
