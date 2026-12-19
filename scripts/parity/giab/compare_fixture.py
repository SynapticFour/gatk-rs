#!/usr/bin/env python3
"""Does a small fixture reproduce the divergence seen in the big run?

Compares Java and Rust VCFs of one fixture inside its core region with the classes the
census found there, using the census's own comparison (formatting-only differences ignored).

  python3 scripts/parity/giab/compare_fixture.py --java java.vcf --rust rust.vcf \\
      --core 20:29547942-29547942 --expected ad

Prints one tab-separated line: verdict, classes in the fixture, expected classes.
  reproduced   the fixture shows every expected class
  partial      some expected classes, or extra ones
  gone         Java and Rust agree inside the core: the divergence needs more context
               (other reads, region boundaries, downsampling state) than the fixture has
"""
from __future__ import annotations

import argparse
import collections
import importlib.util
import sys
from pathlib import Path

spec = importlib.util.spec_from_file_location("census", Path(__file__).with_name("divergence_census.py"))
census = importlib.util.module_from_spec(spec)
spec.loader.exec_module(census)


def classes_in(java_vcf, rust_vcf, chrom, lo, hi, shift_bp=20):
    def load(path):
        return {k: v for k, v in census.load([path]).items() if k[0] == chrom and lo <= k[1] <= hi}
    java, rust = load(java_vcf), load(rust_vcf)
    found = []
    fmt_only = collections.defaultdict(collections.Counter)
    only = []
    for key in set(java) | set(rust):
        if key in java and key in rust:
            d = census.first_field_diff(java[key], rust[key], fmt_only)
            if d:
                found.append(d[0])
        else:
            only.append((key[1], "java_only" if key in java else "rust_only", census.kind(key[2], key[3])))
    only.sort()
    cls = [c for _, c, _ in only]
    for i in range(len(only) - 1):
        (pa, ca, ta), (pb, cb, tb) = only[i], only[i + 1]
        if ca != cb and ta == tb and pb - pa <= shift_bp:
            cls[i] = cls[i + 1] = "shifted"
    found += cls
    return set(found)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--java", required=True)
    ap.add_argument("--rust", required=True)
    ap.add_argument("--core", required=True, help="chrom:start-end of the divergent alleles")
    ap.add_argument("--expected", required=True, help="classes from the census, joined by +")
    args = ap.parse_args()
    chrom, _, span = args.core.partition(":")
    lo, hi = (int(x) for x in span.split("-"))
    expected = set(args.expected.split("+"))
    for p in (args.java, args.rust):
        if not Path(p).exists():
            print(f"error\t-\t{args.expected}\t{p} missing")
            return 0
    found = classes_in(args.java, args.rust, chrom, lo - 5, hi + 5)
    if not found:
        verdict = "gone"
    elif expected <= found and found <= expected:
        verdict = "reproduced"
    else:
        verdict = "partial"
    print(f"{verdict}\t{'+'.join(sorted(found)) or '-'}\t{args.expected}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
