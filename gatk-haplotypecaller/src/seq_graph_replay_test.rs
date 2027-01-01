//! Offline replay of a Java seq graph (`--debug-graph-transformations` DOT) through the Rust
//! simplification. `GATK_RS_REPLAY_PRUNED` = the Java `*.1.2.pruned.dot` graph,
//! `GATK_RS_REPLAY_MERGED` = Java's `*.1.3.merged.dot` to compare with.
//! `cargo test -p gatk-haplotypecaller --lib replay_java_seq_graph -- --ignored --nocapture`.

use crate::seq_graph::SeqGraph;
use std::collections::HashMap;

type EdgeKey = (String, String, u32, bool);

struct JavaDot {
    vertices: Vec<(String, String)>,
    edges: Vec<(String, String, u32)>,
    refs: std::collections::HashSet<(String, String)>,
}

fn node(tok: &str) -> Option<(String, String)> {
    let rest = tok.trim().strip_prefix("SeqVertex_id_")?;
    let (id, seq) = rest.split_once("_seq_")?;
    Some((id.to_string(), seq.to_string()))
}

fn parse_dot(text: &str) -> JavaDot {
    let mut d = JavaDot {
        vertices: Vec::new(),
        edges: Vec::new(),
        refs: Default::default(),
    };
    for raw in text.replace("];\t", "];\n\t").lines() {
        let line = raw.trim();
        if let Some((lhs, rhs)) = line.split_once(" -> ") {
            let Some((from, _)) = node(lhs) else { continue };
            let (to_tok, attrs) = rhs.split_once(" [").unwrap_or((rhs, ""));
            let Some((to, _)) = node(to_tok.trim()) else { continue };
            if attrs.contains("color=red") && !attrs.contains("label=") {
                d.refs.insert((from, to));
            } else if let Some(l) = attrs.split("label=\"").nth(1) {
                let num: String = l.chars().take_while(|c| c.is_ascii_digit()).collect();
                d.edges.push((from, to, num.parse().unwrap_or(0)));
            }
        } else if line.contains("shape=box") {
            let tok = line.split(" [").next().unwrap_or("");
            if let Some(v) = node(tok) {
                d.vertices.push(v);
            }
        }
    }
    d
}

fn java_graph(d: &JavaDot, kmer: usize) -> SeqGraph {
    let mut g = SeqGraph::empty_for_test(kmer);
    let mut idx: HashMap<String, usize> = HashMap::new();
    for (id, seq) in &d.vertices {
        idx.insert(id.clone(), g.add_seq_vertex(seq.as_bytes().to_vec()));
    }
    for (f, t, m) in &d.edges {
        let r = d.refs.contains(&(f.clone(), t.clone()));
        g.add_or_update_edge(idx[f], idx[t], *m, r);
    }
    g
}

fn java_keys(d: &JavaDot) -> Vec<EdgeKey> {
    let seq: HashMap<&String, &String> = d.vertices.iter().map(|(i, s)| (i, s)).collect();
    let mut v: Vec<EdgeKey> = d
        .edges
        .iter()
        .map(|(f, t, m)| {
            let r = d.refs.contains(&(f.clone(), t.clone()));
            (seq[f].clone(), seq[t].clone(), *m, r)
        })
        .collect();
    v.sort();
    v
}

fn rust_keys(g: &SeqGraph) -> Vec<EdgeKey> {
    let mut v: Vec<EdgeKey> = g
        .edges()
        .iter()
        .map(|e| {
            (
                String::from_utf8_lossy(g.vertex_sequence(e.from)).into_owned(),
                String::from_utf8_lossy(g.vertex_sequence(e.to)).into_owned(),
                e.support,
                e.is_ref,
            )
        })
        .collect();
    v.sort();
    v
}

fn print_diff(label: &str, want: &[EdgeKey], got: &[EdgeKey]) -> usize {
    let mut n = 0;
    for k in want {
        if !got.contains(k) {
            println!("{label} java-only {k:?}");
            n += 1;
        }
    }
    for k in got {
        if !want.contains(k) {
            println!("{label} rust-only {k:?}");
            n += 1;
        }
    }
    n
}

#[test]
#[ignore]
fn replay_java_seq_graph() {
    let pruned = std::env::var("GATK_RS_REPLAY_PRUNED").expect("pruned dot");
    let merged = std::env::var("GATK_RS_REPLAY_MERGED").expect("merged dot");
    let kmer: usize = std::env::var("GATK_RS_REPLAY_KMER")
        .ok()
        .and_then(|k| k.parse().ok())
        .unwrap_or(25);
    let p = parse_dot(&std::fs::read_to_string(pruned).unwrap());
    let m = parse_dot(&std::fs::read_to_string(merged).unwrap());
    let mut g = java_graph(&p, kmer);
    println!(
        "input: {} vertices {} edges; java merged {} edges",
        p.vertices.len(),
        p.edges.len(),
        m.edges.len()
    );
    let want = java_keys(&m);
    crate::seq_graph_simplify::traced_simplify_graph_full(&mut g, |stage, gg| {
        println!("stage {stage}: {} vertices {} edges", gg.node_count(), gg.edge_count());
    });
    let n = print_diff("merged", &want, &rust_keys(&g));
    println!("differences after the first simplifyGraph: {n}");
}
