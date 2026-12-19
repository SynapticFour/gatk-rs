#!/usr/bin/env python3
"""Divergence census: where and how gatk-rs differs from Java GATK in a GIAB run.

Reads the per-shard VCFs of one run (java.<shard>.vcf and rust.<shard>.vcf, as the
giab-genomewide workflow writes them), compares them allele by allele, and writes:

  census.md      summary: shard health, classes, clusters, densest windows, examples
  census.json    every divergent allele with its class and cluster id
  clusters.bed   one padded line per cluster, for slicing small repro fixtures

Classes (allele level, key = CHROM, POS, REF, one ALT):
  java_only / rust_only         called by one engine only
  shifted                       java_only and rust_only allele of the same type within
                                --shift-bp of each other (likely the same event, other position
                                or representation)
  gt / gq / pl / ad / dp / qual / filter / info_<key>
                                called by both, first differing field (in this order)

A cluster groups divergent alleles closer than --cluster-bp, roughly one assembly region, so
one cluster is usually one root cause and one fixture. The census compares Java with Rust
only; it does not need the truth set.

  python3 scripts/parity/giab/divergence_census.py --shards parity/giab/runs/ci/HG001/hc/shards \\
      --out parity/giab/runs/ci/HG001/census [--strat-bed tandem=path.bed ...]
"""
from __future__ import annotations

import argparse
import bisect
import collections
import json
import re
from pathlib import Path

# Read evidence first (AD, DP), then what is derived from it (PL, GQ), so the class names
# the earliest stage that differs.
FIELD_ORDER = ("GT", "AD", "DP", "PL", "GQ")


def same_number_list(a, b):
    """True if two VCF values are the same numbers written differently (0.500 vs 0.5,
    -3.776 vs -3.775873115669258)."""
    if a is None or b is None:
        return False
    x, y = a.split(","), b.split(",")
    if len(x) != len(y):
        return False
    try:
        for u, v in zip(x, y):
            # Java prints a fixed number of decimals (0.500, -3.776); Rust may print full
            # precision (-3.775873...). Equal when Rust's value rounds to Java's text.
            d = len(u.split(".", 1)[1]) if "." in u else 0
            if abs(float(v) - float(u)) > 0.5 * 10 ** -d + 1e-9:
                return False
        return True
    except ValueError:
        return False


def parse_vcf(path):
    """Yields (chrom, pos, ref, alt, alt_index, record) for every ALT allele of every record."""
    sample_fields = None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            chrom, pos, _id, ref, alts, qual, filt, info = p[:8]
            fmt = p[8].split(":") if len(p) > 9 else []
            sample_fields = dict(zip(fmt, p[9].split(":"))) if len(p) > 9 else {}
            infod = {}
            for kv in info.split(";"):
                if kv and kv != ".":
                    k, _, v = kv.partition("=")
                    infod[k] = v
            rec = {"qual": qual, "filter": filt, "info": infod, "sample": sample_fields,
                   "alts": alts}
            for i, alt in enumerate(alts.split(",")):
                if alt in ("<NON_REF>", "*", "."):
                    continue
                yield chrom, int(pos), ref, alt, i, rec


def kind(ref, alt):
    return "SNP" if len(ref) == 1 and len(alt) == 1 else "INDEL"


def load(paths):
    calls = {}
    for path in paths:
        for chrom, pos, ref, alt, i, rec in parse_vcf(path):
            calls[(chrom, pos, ref, alt)] = (i, rec)
    return calls


def first_field_diff(j, r, fmt_only):
    """First differing field; differences only in number formatting go to fmt_only, not here."""
    (ji, jrec), (ri, rrec) = j, r
    js, rs = jrec["sample"], rrec["sample"]
    for key in FIELD_ORDER:
        if js.get(key) != rs.get(key):
            # Allele order may differ in multi-allelic records; compare GT as a set.
            if key == "GT" and sorted(re.split("[/|]", js.get("GT", ""))) == sorted(
                    re.split("[/|]", rs.get("GT", ""))) and jrec["alts"] == rrec["alts"]:
                continue
            return key.lower(), js.get(key), rs.get(key)
    try:
        if abs(float(jrec["qual"]) - float(rrec["qual"])) > 0.01:
            return "qual", jrec["qual"], rrec["qual"]
    except ValueError:
        if jrec["qual"] != rrec["qual"]:
            return "qual", jrec["qual"], rrec["qual"]
    if jrec["filter"] != rrec["filter"]:
        return "filter", jrec["filter"], rrec["filter"]
    for k in sorted(set(jrec["info"]) | set(rrec["info"])):
        a, b = jrec["info"].get(k), rrec["info"].get(k)
        if a != b:
            if same_number_list(a, b):
                fmt_only[f"INFO/{k}"][(a, b)] += 1
                continue
            return f"info_{k}", a, b
    return None


def load_bed(path):
    iv = collections.defaultdict(list)
    with open(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            c, s, e = line.split("\t")[:3]
            iv[c.removeprefix("chr")].append((int(s), int(e)))
    out = {}
    for c, v in iv.items():
        v.sort()
        merged = []
        for s, e in v:
            if merged and s <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], e))
            else:
                merged.append((s, e))
        out[c] = ([s for s, _ in merged], [e for _, e in merged])
    return out


def in_bed(bed, chrom, pos):
    starts, ends = bed.get(chrom.removeprefix("chr"), ([], []))
    i = bisect.bisect_right(starts, pos - 1) - 1
    return i >= 0 and pos - 1 < ends[i]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--shards", required=True, help="directory with java.<shard>.vcf and rust.<shard>.vcf")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cluster-bp", type=int, default=300)
    ap.add_argument("--shift-bp", type=int, default=20)
    ap.add_argument("--pad-bp", type=int, default=500, help="padding of clusters.bed lines")
    ap.add_argument("--window-bp", type=int, default=1_000_000, help="window for the density table")
    ap.add_argument("--examples", type=int, default=8)
    ap.add_argument("--strat-bed", action="append", default=[], metavar="NAME=PATH")
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    shard_dir = Path(args.shards)
    shards = sorted({p.name.split(".", 1)[1].rsplit(".vcf", 1)[0]
                     for p in shard_dir.glob("*.vcf") if p.name.startswith(("java.", "rust."))})
    health = []
    for s in shards:
        row = {"shard": s}
        for eng in ("java", "rust"):
            p = shard_dir / f"{eng}.{s}.vcf"
            row[eng] = sum(1 for line in open(p, errors="replace") if line and not line.startswith("#")) \
                if p.exists() else None
        health.append(row)

    java = load(sorted(shard_dir.glob("java.*.vcf")))
    rust = load(sorted(shard_dir.glob("rust.*.vcf")))
    keys = set(java) | set(rust)
    diverged = []
    common = 0
    fmt_only = collections.defaultdict(collections.Counter)
    dp_pairs = []
    for key in keys:
        chrom, pos, ref, alt = key
        if key in java and key in rust:
            common += 1
            d = first_field_diff(java[key], rust[key], fmt_only)
            try:
                dp_pairs.append((int(java[key][1]["sample"].get("DP")), int(rust[key][1]["sample"].get("DP"))))
            except (TypeError, ValueError):
                pass
            if d:
                diverged.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "type": kind(ref, alt),
                                 "class": d[0], "java": d[1], "rust": d[2]})
        else:
            side = "java_only" if key in java else "rust_only"
            rec = (java if key in java else rust)[key][1]
            diverged.append({"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "type": kind(ref, alt),
                             "class": side, "gt": rec["sample"].get("GT"), "qual": rec["qual"]})

    # java_only next to rust_only of the same type: likely the same event, shifted.
    by_chrom = collections.defaultdict(list)
    for d in diverged:
        by_chrom[d["chrom"]].append(d)
    for chrom, v in by_chrom.items():
        v.sort(key=lambda d: d["pos"])
        only = [d for d in v if d["class"] in ("java_only", "rust_only")]
        for a, b in zip(only, only[1:]):
            if a["class"] != b["class"] and a["type"] == b["type"] and b["pos"] - a["pos"] <= args.shift_bp:
                a["class"] = b["class"] = "shifted"

    # Clusters, about one assembly region each.
    cluster_id = 0
    clusters = []
    for chrom in sorted(by_chrom, key=lambda c: (len(c), c)):
        v = by_chrom[chrom]
        cur = None
        for d in v:
            if cur is None or d["pos"] - cur["end"] > args.cluster_bp:
                cluster_id += 1
                cur = {"id": cluster_id, "chrom": chrom, "start": d["pos"], "end": d["pos"] + len(d["ref"]),
                       "classes": collections.Counter()}
                clusters.append(cur)
            cur["end"] = max(cur["end"], d["pos"] + len(d["ref"]))
            cur["classes"][d["class"]] += 1
            d["cluster"] = cur["id"]
    for c in clusters:
        c["signature"] = "+".join(sorted(c["classes"]))

    strat = {}
    for spec in args.strat_bed:
        name, _, path = spec.partition("=")
        strat[name] = load_bed(path)
    for d in diverged:
        d["strata"] = [n for n, bed in strat.items() if in_bed(bed, d["chrom"], d["pos"])]

    # ---- report
    cls = collections.Counter((d["class"], d["type"]) for d in diverged)
    lines = ["# Divergence census: Java GATK vs gatk-rs", "",
             f"Shards: {len(shards)}. Alleles called by both: {common}. "
             f"Java alleles: {len(java)}, Rust alleles: {len(rust)}. "
             f"Divergent alleles: {len(diverged)} in {len(clusters)} clusters "
             f"(cluster gap {args.cluster_bp} bp).", ""]
    bad = [h for h in health if h["java"] is None or h["rust"] is None
           or (h["java"] and h["rust"] is not None and abs(h["java"] - h["rust"]) > max(20, 0.2 * h["java"]))]
    lines += ["## Shard health", ""]
    if bad:
        lines += ["Shards where one engine is missing or the record counts differ by more than 20 %:", "",
                  "| Shard | Java records | Rust records |", "|---|---|---|"]
        lines += [f"| {h['shard']} | {h['java']} | {h['rust']} |" for h in bad]
    else:
        lines.append("Every shard has output from both engines with record counts within 20 %.")
    if fmt_only:
        lines += ["", "## Same numbers, different formatting", "",
                  "Not counted as divergent: the values are equal, only the text differs "
                  "(byte-identical VCF output still needs them fixed).", "",
                  "| Field | Alleles | Most common (Java vs Rust) |", "|---|---|---|"]
        for k, c in sorted(fmt_only.items(), key=lambda kv: -sum(kv[1].values())):
            (a, b), _n = c.most_common(1)[0]
            lines.append(f"| {k} | {sum(c.values())} | `{a}` vs `{b}` |")
    if dp_pairs:
        eq = sum(1 for a, b in dp_pairs if a == b)
        hi = sum(1 for a, b in dp_pairs if b > a)
        lo = sum(1 for a, b in dp_pairs if b < a)
        ratios = sorted(b / a for a, b in dp_pairs if a > 0)
        med = ratios[len(ratios) // 2] if ratios else float("nan")
        lines += ["", "## Read evidence at alleles both engines call (FORMAT/DP)", "",
                  f"Equal: {eq} ({100 * eq / len(dp_pairs):.1f} %). Rust higher: {hi} "
                  f"({100 * hi / len(dp_pairs):.1f} %). Rust lower: {lo} ({100 * lo / len(dp_pairs):.1f} %). "
                  f"Median Rust/Java DP: {med:.3f}."]
    flagged = {h["shard"] for h in bad}
    if flagged:
        # Which shard an allele came from is not kept, so use the shard's own VCF positions.
        spans = {}
        for h in bad:
            for eng in ("java", "rust"):
                p = shard_dir / f"{eng}.{h['shard']}.vcf"
                if p.exists():
                    for chrom, pos, *_ in parse_vcf(p):
                        lo_, hi_ = spans.get((h["shard"], chrom), (pos, pos))
                        spans[(h["shard"], chrom)] = (min(lo_, pos), max(hi_, pos))
        def in_flagged(d):
            return any(c == d["chrom"] and lo_ <= d["pos"] <= hi_ for (sh, c), (lo_, hi_) in spans.items())
        jo = [d for d in diverged if d["class"] == "java_only"]
        n = sum(1 for d in jo if in_flagged(d))
        lines += ["", f"java_only alleles inside the {len(flagged)} flagged shards: {n} of {len(jo)} "
                  f"({100 * n / max(1, len(jo)):.1f} %)."]
    lines += ["", "## Classes", "", "| Class | SNP | INDEL | Total |", "|---|---|---|---|"]
    for c in sorted({c for c, _ in cls}, key=lambda c: -sum(n for (k, _), n in cls.items() if k == c)):
        s, i = cls.get((c, "SNP"), 0), cls.get((c, "INDEL"), 0)
        lines.append(f"| {c} | {s} | {i} | {s + i} |")
    sig = collections.Counter(c["signature"] for c in clusters)
    lines += ["", "## Cluster signatures", "", "Which classes occur together in one cluster.", "",
              "| Signature | Clusters |", "|---|---|"]
    lines += [f"| {k} | {n} |" for k, n in sig.most_common(15)]
    if strat:
        lines += ["", "## Strata", "", "| Stratum | Divergent alleles | Share |", "|---|---|---|"]
        for name in strat:
            n = sum(1 for d in diverged if name in d["strata"])
            lines.append(f"| {name} | {n} | {100 * n / max(1, len(diverged)):.1f} % |")
        n = sum(1 for d in diverged if not d["strata"])
        lines.append(f"| none of these | {n} | {100 * n / max(1, len(diverged)):.1f} % |")
    win = collections.Counter((d["chrom"], d["pos"] // args.window_bp) for d in diverged)
    lines += ["", f"## Densest {args.window_bp // 1000} kb windows", "", "| Window | Divergent alleles |", "|---|---|"]
    lines += [f"| {c}:{w * args.window_bp + 1}-{(w + 1) * args.window_bp} | {n} |" for (c, w), n in win.most_common(10)]
    lines += ["", "## Examples", ""]
    for c in sorted({d["class"] for d in diverged}):
        ex = [d for d in diverged if d["class"] == c][: args.examples]
        lines.append(f"**{c}**")
        lines.append("")
        for d in ex:
            detail = f"java={d.get('java')} rust={d.get('rust')}" if "java" in d else f"GT={d.get('gt')} QUAL={d.get('qual')}"
            lines.append(f"- {d['chrom']}:{d['pos']} {d['ref']}>{d['alt']} ({d['type']}) {detail} cluster {d['cluster']}")
        lines.append("")
    (out / "census.md").write_text("\n".join(lines) + "\n")
    (out / "census.json").write_text(json.dumps({"shard_health": health, "common_alleles": common,
                                                 "divergent": diverged}, indent=1))
    with open(out / "clusters.bed", "w") as f:
        for c in clusters:
            f.write(f"{c['chrom']}\t{max(0, c['start'] - 1 - args.pad_bp)}\t{c['end'] + args.pad_bp}\t"
                    f"c{c['id']}:{c['signature']}\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
