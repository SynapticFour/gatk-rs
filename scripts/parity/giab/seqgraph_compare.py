#!/usr/bin/env python3
"""Compare the seq graphs k-best ran on: Java (GATK --graph-output DOT) and gatk-rs.

Java DOT: every graph prints its edges, then its vertices; vertex names are
`SeqVertex_id_<hash>_seq_<SEQUENCE>`. Rust: `graph kmer=K` then `e FROM TO MULT IS_REF`.
Edges are keyed by (from sequence, to sequence). Each Rust graph is matched to the Java graph
with the most shared edge keys; edges whose multiplicity or ref flag differ, and edges that
only one side has, are printed with the branch totals at their source.
"""
import collections
import re
import sys

EDGE = re.compile(r'^\s*SeqVertex_id_(-?\d+)_seq_(\S*) -> SeqVertex_id_(-?\d+)_seq_(\S*) \[(?:style=dotted,color=grey,)?label="(\d+)(?:/\d+)?"\];')
REF = re.compile(r'^\s*SeqVertex_id_(-?\d+)_seq_(\S*) -> SeqVertex_id_(-?\d+)_seq_(\S*)\s+\[color=red\];')


def java_graphs(path):
    graphs, cur, in_vertices = [], None, False
    for line in open(path):
        if "-> " in line:
            if cur is None or in_vertices:
                cur = {"edges": {}, "ref": set()}
                graphs.append(cur)
                in_vertices = False
            # An edge line may carry the ref marker on the same physical line.
            for part in line.replace("];\t", "];\n\t").split("\n"):
                m = EDGE.match(part)
                if m:
                    cur["edges"][(m.group(2), m.group(4), m.group(1), m.group(3))] = int(m.group(5))
                m = REF.match(part)
                if m:
                    cur["ref"].add((m.group(2), m.group(4), m.group(1), m.group(3)))
        elif "[label=" in line and "shape=box" in line:
            in_vertices = True
    out = []
    for g in graphs:
        e = collections.Counter()
        d = {}
        for (f, t, fi, ti), m in g["edges"].items():
            d.setdefault((f, t), []).append((m, (f, t, fi, ti) in g["ref"]))
        out.append(d)
    return out


def rust_graphs(path):
    graphs = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "graph":
            graphs.append((f[1], {}))
        elif f[0] == "e" and graphs:
            graphs[-1][1].setdefault((f[1], f[2]), []).append((int(f[3]), f[4] == "true"))
    return graphs


def short(s):
    return s if len(s) <= 24 else f"{s[:10]}..{s[-10:]}({len(s)})"


def out_totals(g, src):
    return sum(m for (f, _), v in g.items() if f == src for m, _ in v)


try:
    jg = java_graphs(sys.argv[1])
    rg = rust_graphs(sys.argv[2])
except OSError as e:
    print(f"G cannot read: {e}")
    sys.exit(0)
print(f"G graphs: java {len(jg)} rust {len(rg)}")
for kmer, r in rg:
    if not jg:
        break
    best = max(range(len(jg)), key=lambda i: len(set(jg[i]) & set(r)))
    j = jg[best]
    keys = set(j) | set(r)
    diff = [k for k in keys if sorted(j.get(k, [])) != sorted(r.get(k, []))]
    print(f"G rust {kmer} ~ java graph {best}: edges java {sum(map(len, j.values()))} rust {sum(map(len, r.values()))} differing keys {len(diff)}")
    for k in sorted(diff)[:40]:
        print(f"G  {short(k[0])} -> {short(k[1])}: java {j.get(k)} (out {out_totals(j, k[0])}) rust {r.get(k)} (out {out_totals(r, k[0])})")

# Both graphs in full (small after simplification), for reading the structure.
if jg and rg:
    for side, g in (("J", jg[best]), ("R", rg[-1][1])):
        for (f, t), v in sorted(g.items()):
            for m, ref in v:
                print(f"GE {side} {f} -> {t} {m} {'ref' if ref else ''}")
