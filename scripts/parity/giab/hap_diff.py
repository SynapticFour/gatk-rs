#!/usr/bin/env python3
"""Compact view of a haplotypes-stage diff: for each haplotype only one side has, its
length and where it departs from the closest haplotype of the other side (with context).

usage: hap_diff.py JAVA.tsv RUST.tsv [--max 12]
Lines are tab-separated; the longest A/C/G/T field is taken as the haplotype sequence.
"""
import re
import sys


def seqs(path):
    out = []
    for line in open(path):
        fields = line.rstrip("\n").split("\t")
        cands = [f for f in fields if re.fullmatch(r"[ACGTN]{20,}", f)]
        if cands:
            out.append((fields[0], max(cands, key=len)))
    return out


def first_mismatch(a, b):
    n = min(len(a), len(b))
    for i in range(n):
        if a[i] != b[i]:
            return i
    return n


def suffix_mismatch(a, b):
    n = min(len(a), len(b))
    for i in range(1, n + 1):
        if a[-i] != b[-i]:
            return i - 1
    return n


def main():
    java, rust = seqs(sys.argv[1]), seqs(sys.argv[2])
    limit = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 12
    js, rs = {s for _, s in java}, {s for _, s in rust}
    print(f"haplotypes: java {len(java)} rust {len(rust)} shared {len(js & rs)}")
    for side, mine, other in (("java-only", java, rs), ("rust-only", rust, js)):
        shown = 0
        for idx, s in mine:
            if s in other or shown >= limit:
                continue
            shown += 1
            if not other:
                print(f"{side} #{idx} len {len(s)}")
                continue
            # Closest by shared prefix + suffix.
            best = max(other, key=lambda o: first_mismatch(s, o) + suffix_mismatch(s, o))
            p, q = first_mismatch(s, best), suffix_mismatch(s, best)
            a, b = s[p:len(s) - q], best[p:len(best) - q]
            print(f"{side} #{idx} len {len(s)} vs other len {len(best)}: differs at {p}, "
                  f"common suffix {q}; this {a[:60] or '-'} | other {b[:60] or '-'} "
                  f"| context {s[max(0, p - 15):p]}")


if __name__ == "__main__":
    main()
