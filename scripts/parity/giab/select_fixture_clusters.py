#!/usr/bin/env python3
"""Picks divergence clusters from census.json for small repro fixtures.

One region per cluster, padded so HaplotypeCaller sees the same reads and the same active
region as in the big run. The picks are deterministic (largest effect first), so the same
census always gives the same fixtures.

  python3 scripts/parity/giab/select_fixture_clusters.py --census census/census.json \\
      --per-group 10 --pad-bp 2000 > regions.tsv

regions.tsv columns: fixture, chrom, start, end (1-based, padded), core (chrom:start-end of
the divergent alleles), group, signature, note.
"""
from __future__ import annotations

import argparse
import collections
import json
import sys

# (group name, predicate over the cluster's set of classes, short description)
GROUPS = (
    ("ad_only", lambda c: c == {"ad"}, "same calls, different allele depths"),
    ("ad_and_missing", lambda c: c == {"ad", "java_only"}, "lower depth and a call Java makes"),
    ("java_only", lambda c: c == {"java_only"}, "call only Java makes"),
    ("rust_only", lambda c: c == {"rust_only"}, "call only Rust makes"),
    ("gt", lambda c: "gt" in c and c <= {"gt", "ad"}, "same allele, different genotype"),
    ("shifted", lambda c: c == {"shifted"}, "same event, other position or representation"),
    ("pl_only", lambda c: c == {"pl"}, "same call, different PL"),
    ("rprs_only", lambda c: c == {"info_ReadPosRankSum"}, "same call, different ReadPosRankSum"),
    ("bqrs_only", lambda c: c == {"info_BaseQRankSum"}, "same call, different BaseQRankSum"),
    # Clusters that mix a missing/extra call with other classes fall through the exact groups.
    ("mixed_calls", lambda c: bool(c & {"java_only", "rust_only"}) and len(c) > 1
     and c != {"ad", "java_only"}, "missing or extra calls together with other differences"),
)


def ad_gap(d):
    try:
        j = sum(int(x) for x in str(d.get("java")).split(","))
        r = sum(int(x) for x in str(d.get("rust")).split(","))
        return abs(j - r)
    except ValueError:
        return 0


def weight(d):
    if d["class"] == "ad":
        return ad_gap(d)
    try:
        return float(d.get("qual") or 0)
    except ValueError:
        return 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--census", required=True)
    ap.add_argument("--per-group", type=int, default=10)
    ap.add_argument("--pad-bp", type=int, default=2000)
    args = ap.parse_args()
    data = json.load(open(args.census))
    clusters = collections.defaultdict(list)
    for d in data["divergent"]:
        clusters[d["cluster"]].append(d)

    out = ["fixture\tchrom\tstart\tend\tcore\tgroup\tsignature\tnote"]
    # Every cluster no exact group takes goes to "other", so no signature is left unpicked.
    groups = GROUPS + (("other", None, "any other combination of differences"),)
    taken = set()
    for group, pred, note in groups:
        picks = []
        for cid, ds in clusters.items():
            classes = {d["class"] for d in ds}
            if (pred(classes) if pred is not None else cid not in taken):
                picks.append((max(weight(d) for d in ds), cid, ds))
        taken.update(cid for _w, cid, _ds in picks)
        picks.sort(key=lambda p: (-p[0], p[1]))
        for n, (_w, cid, ds) in enumerate(picks[: args.per_group], 1):
            chrom = ds[0]["chrom"]
            lo = min(d["pos"] for d in ds)
            hi = max(d["pos"] + len(d["ref"]) - 1 for d in ds)
            sig = "+".join(sorted({d["class"] for d in ds}))
            out.append(f"{group}_{n:02d}_c{cid}\t{chrom}\t{max(1, lo - args.pad_bp)}\t{hi + args.pad_bp}\t"
                       f"{chrom}:{lo}-{hi}\t{group}\t{sig}\t{note}")
        print(f"{group}: {len(picks)} clusters, picked {min(len(picks), args.per_group)}", file=sys.stderr)
    print("\n".join(out))


if __name__ == "__main__":
    main()
