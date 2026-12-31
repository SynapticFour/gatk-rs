//! GATK `GraphBasedKBestHaplotypeFinder` on [`SeqGraph`] (`Path.getBases` stitching).

use crate::kbest_haplotype::{cmp_graph_kbest_score, log_penalty, KBestPath};
use crate::seq_graph::SeqGraph;
use gatk_common::{GatkError, GatkResult};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashSet};

#[derive(Debug, Clone)]
struct PathState {
    start: usize,
    edges: Vec<(usize, usize)>,
    last: usize,
    score: f64,
    is_reference: bool,
    edge_count: usize,
    /// GATK `KBestHaplotype.getBases` (path vertex sequences), the queue tie-break.
    bases: Vec<u8>,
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
            bases: Vec::new(),
        }
    }

    /// Search seed at `start` carrying its vertex sequence (GATK `new KBestHaplotype(source, graph)`).
    fn seeded(graph: &SeqGraph, start: usize) -> Self {
        let mut p = Self::new(start);
        p.bases = graph.path_bases_bytes(start, &[]);
        p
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
            bases: {
                let add = graph.path_bases_bytes(to, &[]);
                let mut b = Vec::with_capacity(self.bases.len() + add.len());
                b.extend_from_slice(&self.bases);
                b.extend_from_slice(&add);
                b
            },
        }
    }
}

struct HeapItem {
    score: f64,
    path: PathState,
}

impl Ord for HeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        // GATK `K_BEST_HAPLOTYPE_COMPARATOR`: score reversed, then `BASES_COMPARATOR.reversed()`;
        // the max-heap pops the highest score, then the greatest bases.
        cmp_graph_kbest_score(self.score, other.score)
            .then_with(|| self.path.bases.cmp(&other.path.bases))
    }
}

impl PartialOrd for HeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for HeapItem {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for HeapItem {}

/// K-best paths on a cleaned sequence graph: GATK `GraphBasedKBestHaplotypeFinder.findBestHaplotypes`.
///
/// No search caps: the queue, path length and expansions are bounded only as in GATK
/// (`result.size() < max` and at most `max` expansions per vertex). The opt-in
/// `GATK_RS_HC_RSS_ABORT_MIB` guard fails the run instead of returning a partial list.
/// Paths are returned in queue-poll order, as GATK returns them.
pub fn find_best_haplotypes_seq_graph(
    graph: &SeqGraph,
    max_number_of_haplotypes: usize,
) -> GatkResult<Vec<KBestPath>> {
    let mut result = Vec::new();
    if max_number_of_haplotypes == 0 {
        return Ok(result);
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

    let mut heap: BinaryHeap<HeapItem> = BinaryHeap::new();
    heap.push(HeapItem {
        score: 0.0,
        path: PathState::seeded(graph, source),
    });
    let mut vertex_counts = vec![0usize; graph.node_count()];
    while !heap.is_empty() && result.len() < max_number_of_haplotypes {
        if crate::runtime_config::hc_rss_abort_triggered() {
            return Err(GatkError::memory(
                crate::runtime_config::hc_rss_limit_exceeded_message(),
            ));
        }
        let path = heap.pop().expect("non-empty").path;
        if sinks.contains(&path.last) {
            result.push(KBestPath {
                start: path.start,
                edges: path.edges,
                score: path.score,
                is_reference: path.is_reference,
            });
            continue;
        }
        if vertex_counts[path.last] < max_number_of_haplotypes {
            vertex_counts[path.last] += 1;
            let mut outs = graph.outgoing_nodes(path.last);
            outs.retain(|&t| allowed(path.last, t));
            let total: u32 = outs
                .iter()
                .filter_map(|&t| graph.edge_support(path.last, t))
                .sum();
            for to in outs {
                if let Some(support) = graph.edge_support(path.last, to) {
                    let extended = path.extend(graph, to, support, total);
                    heap.push(HeapItem {
                        score: extended.score,
                        path: extended,
                    });
                }
            }
        }
    }
    Ok(result)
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

/// Reconstruct GATK `KBestHaplotype.score` as the sum of
/// `log10(edgeMult) - log10(totalOutgoing)` along the path.
pub fn seq_kbest_path_score_terms(graph: &SeqGraph, path: &KBestPath) -> Vec<SeqKbestEdgeTerm> {
    let mut terms = Vec::with_capacity(path.edges.len());
    for &(from, to) in &path.edges {
        let outs = graph.outgoing_nodes(from);
        let total: u32 = outs
            .iter()
            .filter_map(|&t| graph.edge_support(from, t))
            .sum();
        let support = graph.edge_support(from, to).unwrap_or(0);
        terms.push(SeqKbestEdgeTerm {
            from,
            to,
            edge_support: support,
            total_outgoing: total,
            penalty: log_penalty(support, total),
            is_ref: graph.edge_is_ref(from, to),
        });
    }
    terms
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

    /// Java queue tie-break (`getBases` reversed): with k=1 the lexicographically larger arm wins.
    #[test]
    fn seq_kbest_equal_score_k1_returns_exactly_one_arm() {
        let seq = diamond_equal_support();
        let paths = find_best_haplotypes_seq_graph(&seq, 1).expect("kbest");
        assert_eq!(paths.len(), 1);
        let has_c = path_has_kmer(&seq, &paths[0], b"AAC");
        let has_g = path_has_kmer(&seq, &paths[0], b"AAG");
        assert!(has_c ^ has_g, "k=1 must pick exactly one equal-score arm");
        assert!(
            has_g,
            "Java BASES_COMPARATOR.reversed(): the AAG arm sorts first"
        );
    }

    #[test]
    fn seq_kbest_heap_highest_finite_score_is_greater() {
        let high = HeapItem {
            score: -0.1,
            path: PathState::new(0),
        };
        let low = HeapItem {
            score: -0.9,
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
            path: PathState::new(0),
        };
        let finite = HeapItem {
            score: -100.0,
            path: PathState::new(0),
        };
        // `Double.compare` ranks NaN above every number, so Java's queue polls it first.
        assert!(
            nan > finite,
            "NaN is polled first, as in Java's PriorityQueue"
        );
    }

    #[test]
    fn seq_kbest_heap_equal_score_prefers_greater_bases() {
        let mut g = PathState::new(0);
        g.bases = b"AAG".to_vec();
        let mut c = PathState::new(0);
        c.bases = b"AACT".to_vec();
        let hg = HeapItem {
            score: -0.5,
            path: g,
        };
        let hc = HeapItem {
            score: -0.5,
            path: c,
        };
        assert!(
            hg > hc,
            "Java BASES_COMPARATOR.reversed(): greater bases polled first"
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
    fn rss_limit_not_triggered_seq_kbest_returns_ok() {
        assert!(
            !crate::runtime_config::hc_rss_abort_triggered(),
            "process RSS already crossed GATK_RS_HC_RSS_ABORT_MIB"
        );
        let seq = diamond_40_vs_5();
        let paths = find_best_haplotypes_seq_graph(&seq, 2).expect("completed search");
        assert_eq!(paths.len(), 2);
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
        let assembler = args.assemble.assembler.clone();
        let graph = crate::read_threading_assembler::build_threading_graph_for_seq_assembly(
            &graph_ref, &reads, 25, &assembler, false, false,
        )
        .unwrap()
        .unwrap();
        let mut seq = crate::seq_graph::SeqGraph::from_assembly_graph(&graph);
        seq.clean_non_ref_paths();
        let _ = seq.cleanup_seq_graph();
        let err =
            find_best_haplotypes_seq_graph(&seq, 128).expect_err("canonical k-best rss abort");
        let text = err.to_string();
        assert!(text.starts_with("Memory error:"), "{text}");
        assert!(text.contains("HaplotypeCaller K-best"), "{text}");
        assert!(text.contains("GATK_RS_HC_RSS_ABORT_MIB"), "{text}");
    }
}
