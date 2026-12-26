#!/usr/bin/env python3
"""Shared-RNG desync finder: the QualByDepth jitter draws of each shard, Java vs gatk-rs.

GATK draws one `nextGaussian` from the shared `Utils.getRandomGenerator()` for every emitted
call whose raw QD exceeds 35 (`QualByDepth.fixTooHighQD`); the same generator serves the
reservoir downsampler. The first call that draws in one engine but not the other shifts every
later downsampling choice of the shard. This script recomputes raw QD for both shard VCFs
(QUAL / depth of het and hom-var samples, `QualByDepth.getDepth`) and reports, per shard, the
first position where the two draw sequences differ.

Usage: qd_draw_trace.py --shards DIR [--top N]
"""
import argparse
import pathlib
import sys

MAX_QD_BEFORE_FIXING = 35.0


def draws(path):
    out = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 10 or f[5] == ".":
                continue
            qual = float(f[5])
            keys = f[8].split(":")
            vals = f[9].split(":")
            s = dict(zip(keys, vals))
            gt = s.get("GT", ".").replace("|", "/").split("/")
            if "." in gt or all(a == "0" for a in gt):
                continue  # not het / hom-var
            ad = s.get("AD", ".")
            if ad == "." or not ad:
                continue
            ad = [int(x) for x in ad.split(",") if x != "."]
            total = sum(ad)
            depth = total  # ADrestrictedDepth when total - AD[0] > 1 (single sample: same value)
            if depth <= 0:
                continue
            if qual / depth > MAX_QD_BEFORE_FIXING:
                out.append((f[0], int(f[1]), f[3], f[4]))
    return out


def record_at(path, chrom, pos):
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 10)
            if f[0] == chrom and int(f[1]) == pos:
                info = dict(kv.split("=", 1) for kv in f[7].split(";") if "=" in kv)
                return f"{f[3]}>{f[4]} QUAL={f[5]} QD={info.get('QD', '.')} {f[8]}={f[9].strip()}"
    return "absent"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shards", required=True)
    ap.add_argument("--top", type=int, default=20)
    a = ap.parse_args()
    d = pathlib.Path(a.shards)
    shards = sorted({p.name.split(".", 1)[1].rsplit(".vcf", 1)[0]
                     for p in d.glob("*.vcf") if p.name.startswith(("java.", "rust."))})
    rows = []
    for s in shards:
        jp, rp = d / f"java.{s}.vcf", d / f"rust.{s}.vcf"
        if not (jp.is_file() and rp.is_file()):
            continue
        j, r = draws(jp), draws(rp)
        first = None
        for i in range(max(len(j), len(r))):
            jj = j[i] if i < len(j) else None
            rr = r[i] if i < len(r) else None
            if jj != rr:
                first = (i, jj, rr)
                break
        rows.append((s, len(j), len(r), first))
    desynced = [x for x in rows if x[3] is not None]
    print(f"# QD jitter draws (raw QD > {MAX_QD_BEFORE_FIXING:g})\n")
    print(f"shards: {len(rows)}, in sync: {len(rows) - len(desynced)}, desynced: {len(desynced)}\n")
    print("| Shard | Java draws | Rust draws | First differing draw | Java | Rust |")
    print("|---|---|---|---|---|---|")
    for s, nj, nr, (i, jj, rr) in desynced[: a.top]:
        fmt = lambda x: "-" if x is None else f"{x[0]}:{x[1]} {x[2]}>{x[3]}"
        print(f"| {s} | {nj} | {nr} | #{i} | {fmt(jj)} | {fmt(rr)} |")
    print("\n## Records at the first differing draw\n")
    for s, nj, nr, (i, jj, rr) in desynced[: a.top]:
        jp, rp = d / f"java.{s}.vcf", d / f"rust.{s}.vcf"
        for x in (jj, rr):
            if x is None:
                continue
            print(f"- {s} {x[0]}:{x[1]}")
            print(f"  - java: {record_at(jp, x[0], x[1])}")
            print(f"  - rust: {record_at(rp, x[0], x[1])}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
