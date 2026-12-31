#!/usr/bin/env python3
"""Compare production k-best haplotypes (sequence, path score bits) of Java and gatk-rs.

Java: `6R133 assemble idx=.. hash=.. isRef=.. len=.. score=.. bits=.. seq=..` lines of
`seqgraph-kbest-at-loc`. Rust: `kbest kmer=.. idx=.. isRef=.. score=.. bits=.. seq=..` lines
of GATK_RS_KBEST_DUMP. Prints per side the haplotypes in offer order with score and id, and
for each shared sequence whether the score bits agree.
"""
import hashlib
import struct
import sys


def fields(line):
    out = {}
    for tok in line.rstrip("\n").split("\t"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


def score(bits):
    return struct.unpack(">d", bytes.fromhex(bits))[0]


def load(path, tag):
    rows = []
    try:
        lines = open(path).read().splitlines()
    except OSError as e:
        print(f"K cannot read {path}: {e}")
        return rows
    for line in lines:
        if tag not in line.split("\t")[:2]:
            continue
        f = fields(line)
        if "seq" in f and "bits" in f:
            rows.append((f.get("kmer", "?"), f["isRef"], f["bits"], f["seq"]))
    return rows


j = load(sys.argv[1], "assemble")
r = load(sys.argv[2], "kbest")
print(f"K haplotypes: java {len(j)} rust {len(r)}")
js = {s: b for _, _, b, s in j}
rs = {s: b for _, _, b, s in r}
shared = set(js) & set(rs)
same = sum(1 for s in shared if js[s] == rs[s])
print(f"K shared {len(shared)} same_score_bits {same}")
for s in sorted(shared, key=lambda s: -score(js[s])):
    if js[s] != rs[s]:
        print(f"K score differs id {hashlib.md5(s.encode()).hexdigest()[:8]} java {score(js[s])!r} rust {score(rs[s])!r}")
for side, rows, other in (("J", j, rs), ("R", r, js)):
    for i, (k, ref, b, s) in enumerate(rows):
        mark = "shared" if s in other else "ONLY"
        print(f"K {side} {i} k={k} ref={ref} score={score(b)!r} id={hashlib.md5(s.encode()).hexdigest()[:8]} {mark}")
