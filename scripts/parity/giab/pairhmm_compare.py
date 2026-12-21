#!/usr/bin/env python3
"""Compares two assembly-region-pairhmm-likelihoods dumps by read and haplotype sequence, not by
index: Java and gatk-rs may list the same haplotypes (or reads) in another order.

Prints the number of differing likelihoods first (ladder_diff.py's format), then a summary:
haplotypes only one side assembled, whether the order differs, and up to --head differing
likelihoods. Numbers equal to a relative 1e-9 count as equal.

  pairhmm_compare.py java.tsv rust.tsv [--head 12]
"""
import argparse
import math


def parse(path):
    haps, reads, ll = {}, {}, {}
    for line in open(path, errors="replace"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "haplotype" and len(f) >= 4:
            haps[int(f[1])] = f[3]
        elif f[0] == "read" and len(f) >= 5:
            reads[int(f[1])] = (f[2], f[3], f[4])
        elif len(f) == 3 and f[0].isdigit() and f[1].isdigit():
            ll[(int(f[0]), int(f[1]))] = f[2]
    keyed = {}
    for (ri, hi), v in ll.items():
        keyed[(reads.get(ri, (str(ri),)), haps.get(hi, str(hi)))] = v
    return haps, reads, keyed


def close(a, b):
    try:
        x, y = float(a), float(b)
    except ValueError:
        return a == b
    return math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-12)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("java")
    ap.add_argument("rust")
    ap.add_argument("--head", type=int, default=12)
    a = ap.parse_args()
    jh, jr, jk = parse(a.java)
    rh, rr, rk = parse(a.rust)
    if not jh or not rh:
        print(-1)
        print("no haplotype identity lines in one of the dumps")
        return
    jseqs, rseqs = list(jh.values()), list(rh.values())
    only_j = [s for s in jseqs if s not in set(rseqs)]
    only_r = [s for s in rseqs if s not in set(jseqs)]
    common = set(jk) & set(rk)
    diffs = [k for k in sorted(common, key=str) if not close(jk[k], rk[k])]
    n = len(diffs) + len(set(jk) - set(rk)) + len(set(rk) - set(jk))
    print(n)
    print(f"haplotypes: java {len(jseqs)}, rust {len(rseqs)}, only java {len(only_j)}, only rust {len(only_r)}; "
          f"same order: {jseqs == rseqs}")
    if jseqs != rseqs and not only_j and not only_r:
        order = [rseqs.index(s) for s in jseqs]
        print(f"java haplotype i is rust haplotype {order[:20]}")
        lens_j = [len(s) for s in jseqs]
        print(f"java order by length: {lens_j[:20]}; rust: {[len(s) for s in rseqs][:20]}")
    print(f"reads: java {len(jr)}, rust {len(rr)}; likelihoods differing (same read, same haplotype): {len(diffs)}")
    jset, rset = set(jr.values()), set(rr.values())
    for side, names in (("java", sorted(jset - rset, key=lambda x: int(x[1]))),
                        ("rust", sorted(rset - jset, key=lambda x: int(x[1])))):
        for q, st, fl in names[:8]:
            print(f"  read only {side}: {q} start {st} flags {fl}")
    for k in diffs[: a.head]:
        print(f"  {k[0][0]} start {k[0][1]} hap len {len(k[1])}: java {jk[k]} rust {rk[k]}")
    for s in only_j[:3]:
        print(f"  haplotype only java (len {len(s)}): {s[:80]}...")
    for s in only_r[:3]:
        print(f"  haplotype only rust (len {len(s)}): {s[:80]}...")


if __name__ == "__main__":
    main()
