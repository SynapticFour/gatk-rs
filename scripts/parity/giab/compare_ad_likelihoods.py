#!/usr/bin/env python3
"""Per-read allele likelihoods at the same sites: Java `ad-annotation-call` vs GATK_RS_AD_READ_DUMP.

Both dumps hold the annotation likelihood matrix of every DepthPerAlleleBySample computation
(Java: `evidence_*` lines with `ll=` in full double precision; gatk-rs: the lls column in
shortest round-trip form). For every site both report, reads are matched by name and start
and the per-allele log10 likelihoods compared. Prints per site the largest |difference|, how
many reads differ by more than 1e-12, and the reads with the largest differences, so residual
numeric differences (PairHMM precision, sums) can be told apart from different evidence.

Usage: compare_ad_likelihoods.py --java java_ad.txt --rust rust_ad.tsv [--fixture NAME] [--sites 20:1,21:2]
"""
import argparse
import collections


def parse_java(path):
    blocks = collections.defaultdict(dict)
    try:
        fh = open(path, errors="replace")
    except FileNotFoundError:
        return {}
    with fh:
        for line in fh:
            p = line.rstrip("\n").split("\t", 3)
            if len(p) < 4 or p[0] != "6R91":
                continue
            seq, key, value = p[1], p[2], p[3]
            b = blocks[seq]
            if key in ("call_contig", "call_start"):
                b[key] = value
            elif key.startswith("evidence_"):
                f = dict(kv.split("=", 1) for kv in value.split("\t") if "=" in kv)
                try:
                    lls = [float(x) for x in f.get("ll", "").split(",") if x]
                except ValueError:
                    continue
                b.setdefault("reads", {})[(f.get("qname", "?"), f.get("start", "?"))] = lls
    sites = {}
    for b in blocks.values():
        if "call_contig" in b and "call_start" in b and b.get("reads"):
            sites[f"{b['call_contig']}:{b['call_start']}"] = b["reads"]
    return sites


def parse_rust(path):
    sites = {}
    current_key, current = None, None
    try:
        fh = open(path, errors="replace")
    except FileNotFoundError:
        return {}
    with fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            site, source, qname, _best, _conf, _inf, lls, start = p[:8]
            contig, pos, ref, _alts = site.split(":", 3)
            if ref == "REGION":
                current_key = None
                continue
            key = (f"{contig}:{pos}", source)
            if key != current_key:
                current_key, current = key, {}
                sites[key[0]] = current  # the last computation for a site wins
            try:
                current[(qname, start)] = [float(x) for x in lls.split(",") if x]
            except ValueError:
                pass
    return sites


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--java", required=True)
    ap.add_argument("--rust", required=True)
    ap.add_argument("--fixture", default="")
    ap.add_argument("--sites", default="")
    ap.add_argument("--top", type=int, default=4)
    a = ap.parse_args()
    tag = f"{a.fixture}: " if a.fixture else ""
    java, rust = parse_java(a.java), parse_rust(a.rust)
    want = {s for s in a.sites.split(",") if s}
    for site in sorted(set(java) & set(rust), key=lambda s: (s.split(":")[0], int(s.split(":")[1]))):
        if want and site not in want:
            continue
        j, r = java[site], rust[site]
        shared = set(j) & set(r)
        deltas = []
        for k in shared:
            if len(j[k]) != len(r[k]):
                deltas.append((float("inf"), k, j[k], r[k]))
                continue
            d = max((abs(x - y) for x, y in zip(j[k], r[k])), default=0.0)
            deltas.append((d, k, j[k], r[k]))
        deltas.sort(key=lambda t: -t[0])
        n_diff = sum(1 for d, *_ in deltas if d > 1e-12)
        mx = deltas[0][0] if deltas else 0.0
        print(f"{tag}{site}: reads java {len(j)} rust {len(r)} shared {len(shared)}; "
              f"max |dLL| {mx:.3e}; {n_diff} read(s) differ > 1e-12")
        for d, k, jl, rl in deltas[: a.top]:
            if d <= 1e-12:
                break
            print(f"    {k[0]}@{k[1]} d={d:.3e} java={','.join(repr(x) for x in jl)} rust={','.join(repr(x) for x in rl)}")


if __name__ == "__main__":
    main()
