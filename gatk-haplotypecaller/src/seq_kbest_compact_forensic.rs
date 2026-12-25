//! Forensic compact / lazy SeqGraph k-best (6R.136).
//!
//! Does not replace [`crate::seq_kbest_haplotype::find_best_haplotypes_seq_graph`].
//! Ancestry is a parent-pointer arena; sequences are reconstructed only for completed
//! paths. Eager mode still puts every generated successor on the `BinaryHeap`.
//! Lazy mode keeps sibling tails off the heap until the previous sibling is popped.

use crate::kbest_haplotype::{cmp_graph_kbest_score, log_penalty, KBestPath};
use crate::seq_graph::SeqGraph;
use crate::seq_kbest_haplotype::{sort_seq_kbest_paths, SeqKbestFrontierMem};
use gatk_common::{GatkError, GatkResult};
use std::cmp::Ordering;
use std::collections::BinaryHeap;

#[derive(Debug, Clone, Copy)]
struct CompactNode {
    parent: Option<u32>,
    start: usize,
    last: usize,
    from: usize,
    to: usize,
    score: f64,
    edge_count: usize,
    is_reference: bool,
    next_sib: Option<u32>,
}

struct CompactHeapItem {
    score: f64,
    tie: usize,
    idx: u32,
}

impl Ord for CompactHeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_graph_kbest_score(self.score, other.score).then_with(|| other.tie.cmp(&self.tie))
    }
}

impl PartialOrd for CompactHeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for CompactHeapItem {
    fn eq(&self, other: &Self) -> bool {
        cmp_graph_kbest_score(self.score, other.score).is_eq() && self.tie == other.tie
    }
}

impl Eq for CompactHeapItem {}

/// Forensic metrics for a compact-ancestry k-best run.
#[derive(Debug, Clone)]
pub struct SeqKbestCompactReport {
    pub paths: Vec<KBestPath>,
    pub mode: &'static str,
    pub peak_heap: usize,
    pub peak_live_unpopped: usize,
    pub peak_deferred_sibs: usize,
    pub arena_nodes: usize,
    pub reconstructions: usize,
    pub pops: usize,
    pub expansions: usize,
    pub skip_heap_full: usize,
    /// `live_unpopped + deferred_sibs` peak (logical generated-not-yet-popped).
    pub peak_logical_unpopped: usize,
    /// Arena + heap-vector accounting. Production search is unchanged.
    pub mem: SeqKbestFrontierMem,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::assembly::AssemblyGraph;
    use crate::seq_kbest_haplotype::find_best_haplotypes_seq_graph;

    fn diamond_40_vs_5() -> SeqGraph {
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
        SeqGraph::from_assembly_graph(&g)
    }

    #[test]
    fn compact_eager_and_lazy_match_production_diamond() {
        let seq = diamond_40_vs_5();
        let prod = find_best_haplotypes_seq_graph(&seq, 2).expect("prod");
        let eager = find_best_haplotypes_seq_graph_compact(&seq, 2, 2, false, None).expect("eager");
        let lazy = find_best_haplotypes_seq_graph_compact(&seq, 2, 2, true, None).expect("lazy");
        assert_eq!(eager.paths.len(), prod.len());
        assert_eq!(lazy.paths.len(), prod.len());
        for i in 0..prod.len() {
            assert!((eager.paths[i].score - prod[i].score).abs() < 1e-15);
            assert_eq!(eager.paths[i].edges, prod[i].edges);
            assert!((lazy.paths[i].score - prod[i].score).abs() < 1e-15);
            assert_eq!(lazy.paths[i].edges, prod[i].edges);
        }
    }

    fn four_way_bubble() -> SeqGraph {
        let mut g = AssemblyGraph::new(3).unwrap();
        let src = g.ensure_node(b"AAA");
        let m0 = g.ensure_node(b"AAC");
        let m1 = g.ensure_node(b"AAG");
        let m2 = g.ensure_node(b"AAT");
        let m3 = g.ensure_node(b"ACA");
        let snk = g.ensure_node(b"ACT");
        for (mid, sup) in [(m0, 40u32), (m1, 30), (m2, 20), (m3, 10)] {
            g.add_edge_support(src, mid, sup);
            g.add_edge_support(mid, snk, sup);
        }
        g.ref_edges.insert((src, m0));
        g.ref_edges.insert((m0, snk));
        g.ref_nodes.insert(src);
        g.ref_nodes.insert(m0);
        g.ref_nodes.insert(snk);
        g.ref_source_kmer = Some(std::sync::Arc::from(b"AAA".as_slice()));
        SeqGraph::from_assembly_graph(&g)
    }

    #[test]
    fn lazy_peak_logical_can_exceed_peak_heap_entries() {
        let seq = four_way_bubble();
        let lazy = find_best_haplotypes_seq_graph_compact(&seq, 4, 4, true, None).expect("lazy");
        let eager = find_best_haplotypes_seq_graph_compact(&seq, 4, 4, false, None).expect("eager");
        assert_eq!(
            eager.peak_logical_unpopped, eager.peak_heap,
            "copied/eager compact: each heap entry is one logical partial"
        );
        assert!(
            lazy.peak_logical_unpopped >= lazy.peak_heap,
            "lazy logical must count deferred siblings"
        );
        assert!(
            lazy.peak_logical_unpopped > lazy.peak_heap,
            "four-way bubble: deferred siblings make logical > heap heads (logical={} heap={})",
            lazy.peak_logical_unpopped,
            lazy.peak_heap
        );
        assert_eq!(
            lazy.peak_logical_unpopped, eager.peak_logical_unpopped,
            "logical occupancy is independent of heap-object representation"
        );
        assert_ne!(
            lazy.mem.peak_frontier_bytes as usize, lazy.peak_logical_unpopped,
            "byte accounting must not silently equal logical-state count"
        );
    }
}
