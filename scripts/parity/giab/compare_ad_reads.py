#!/usr/bin/env python3
"""Read-by-read comparison of FORMAT AD between Java GATK and gatk-rs at the same sites.

Inputs:
  --java   stdout of `run_hc_full_parity_java_dump.sh ad-annotation-call ref bam interval`
           (lines `6R91 <seq> <key> <value>`, one block per DepthPerAlleleBySample call)
  --rust   file written by gatk-rs with GATK_RS_AD_READ_DUMP=<file>
  --rust-vcf  the Rust VCF of the same run (picks, per site, the Rust AD computation whose
           counts match the emitted AD; Rust may compute AD more than once per site)

For every site both engines report, each read Java considered is put in one class:
  same                 same informative allele (or uninformative) in both
  missing_in_rust      Java has the read, Rust's matrix for the site does not
  uninformative_rust   informative in Java, not in Rust
  uninformative_java   informative in Rust, not in Java
  other_allele         informative in both, different allele
  extra_in_rust        Rust has the read, Java does not

  python3 scripts/parity/giab/compare_ad_reads.py --java java_ad.txt --rust rust_ad.tsv \\
      --rust-vcf rust.vcf --fixture ad_only_01 [--header]
Prints one TSV row per site: fixture, site, java AD, rust AD, then one count per class.
"""
from __future__ import annotations

import argparse
import collections
import re

CLASSES = ("same", "missing_in_rust", "uninformative_rust", "uninformative_java", "other_allele",
           "extra_in_rust")


def parse_java(path):
    """{(contig, start): {"ref": str, "alts": [...], "ad": str, "reads": [(qname, allele|None)]}}"""
    blocks = collections.defaultdict(dict)
    for line in open(path, errors="replace"):
        p = line.rstrip("\n").split("\t", 3)
        if len(p) < 4 or p[0] != "6R91":
            continue
        seq, key, value = p[1], p[2], p[3]
        b = blocks[seq]
        if key in ("call_contig", "call_start", "ad_after"):
            b[key] = value
        elif key.startswith("best_"):
            f = dict(kv.split("=", 1) for kv in value.split("\t") if "=" in kv)
            allele = None
            if f.get("informative") == "true" and f.get("best", "null") != "null":
                allele = f["best"].split("/isRef=")[0]
                if "/isRef=true" in f["best"]:
                    allele = "REF"
            b.setdefault("reads", []).append((f.get("qname", "?"), allele))
    sites = {}
    for b in blocks.values():
        if "call_contig" in b and "call_start" in b:
            # The last block for a site is the one written to the VCF.
            sites[(b["call_contig"], int(b["call_start"]))] = b
    return sites


def parse_rust(path):
    """{(contig, pos): [(source, ref, alts, [(qname, allele|None)])]} in file order."""
    groups = collections.defaultdict(list)
    seen = set()  # every read name gatk-rs evaluated anywhere in this run, REGION rows included
    coords = {}  # (contig, pos, qname) -> [(start, end)] as the AD computation saw them
    current = None
    for line in open(path, errors="replace"):
        p = line.rstrip("\n").split("\t")
        if len(p) < 7:
            continue
        site, source, qname, best, _conf, informative, _lls = p[:7]
        if len(p) >= 9 and p[7].isdigit() and p[8].isdigit():
            # Both mates can share a name: keep every alignment seen for it at this site.
            coords.setdefault((contig, int(pos), qname), []).append((int(p[7]), int(p[8])))
        contig, pos, ref, alts = site.split(":", 3)
        seen.add(qname)
        if ref == "REGION":
            current = None
            continue
        key = (contig, int(pos), source)
        if current is None or current[0] != key:
            current = (key, [])
            groups[(contig, int(pos))].append((source, ref, alts.split(",") if alts else [], current[1]))
        b = int(best)
        allele = None
        if informative == "true":
            allele = "REF" if b == 0 else (alts.split(",")[b - 1] if b - 1 < len(alts.split(",")) else f"alt{b}")
        current[1].append((qname, allele))
    return groups, seen, coords


def rust_vcf_ad(path):
    out = {}
    for line in open(path, errors="replace"):
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 10:
            continue
        fmt = dict(zip(p[8].split(":"), p[9].split(":")))
        out[(p[0], int(p[1]))] = fmt.get("AD", "")
    return out


def counts(reads):
    c = collections.Counter(a for _, a in reads if a is not None)
    return c


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--java", required=True)
    ap.add_argument("--rust", required=True)
    ap.add_argument("--rust-vcf", required=True)
    ap.add_argument("--fixture", default="-")
    ap.add_argument("--header", action="store_true")
    ap.add_argument("--reads-out", help="append one line per read (same, missing_in_rust, extra_in_rust): fixture, site, qname, class")
    args = ap.parse_args()
    if args.header:
        print("\t".join(("fixture", "site", "java_ad", "rust_ad") + CLASSES))
    java, vcf = parse_java(args.java), rust_vcf_ad(args.rust_vcf)
    rust, rust_seen, rust_coords = parse_rust(args.rust)
    for site in sorted(set(java) & set(rust)):
        jb = java[site]
        emitted = vcf.get(site, "")
        want = [int(x) for x in emitted.split(",")] if re.fullmatch(r"[0-9,]+", emitted or "") else None
        cands = rust[site]
        pick = cands[-1]
        for cand in reversed(cands):
            c = counts(cand[3])
            order = ["REF"] + cand[2]
            if want and [c.get(a, 0) for a in order] == want[: len(order)]:
                pick = cand
                break
        _source, _ref, _alts, rreads = pick
        jr = collections.defaultdict(list)
        for q, a in jb.get("reads", []):
            jr[q].append(a)
        rr = collections.defaultdict(list)
        for q, a in rreads:
            rr[q].append(a)
        cls = collections.Counter()
        diff_reads = []
        for q in set(jr) | set(rr):
            ja, ra = sorted(jr.get(q, []), key=str), sorted(rr.get(q, []), key=str)
            for i in range(max(len(ja), len(ra))):
                a = ja[i] if i < len(ja) else "absent"
                b = ra[i] if i < len(ra) else "absent"
                if b == "absent":
                    cls["missing_in_rust"] += 1
                    # Where did the read go? Its mate's record is here (one of two overlapping
                    # mates dropped), gatk-rs used it at another site or region, or never saw it.
                    if ra:
                        sub = "missing_mate_present"
                    elif q in rust_seen:
                        sub = "missing_used_elsewhere"
                    else:
                        sub = "missing_never_in_rust"
                    diff_reads.append((q, sub))
                elif a == "absent":
                    cls["extra_in_rust"] += 1
                    # Java keeps reads whose (realigned) alignment overlaps the variant
                    # +-ALLELE_EXTENSION (2). Does gatk-rs's read pass that test?
                    sub = "extra_in_rust"
                    spans = rust_coords.get((site[0], site[1], q))
                    if spans:
                        lo = site[1] - 2
                        hi = site[1] + max(1, len(pick[1])) - 1 + 2
                        ok = any(s0 <= hi and e0 >= lo for s0, e0 in spans)
                        sub = "extra_overlaps_site" if ok else "extra_outside_site"
                    diff_reads.append((q, sub))
                elif a == b:
                    cls["same"] += 1
                    diff_reads.append((q, "same"))  # baseline for read_set_profile.py
                elif b is None:
                    cls["uninformative_rust"] += 1
                elif a is None:
                    cls["uninformative_java"] += 1
                else:
                    cls["other_allele"] += 1
        if args.reads_out and diff_reads:
            with open(args.reads_out, "a") as f:
                for q, c in diff_reads:
                    f.write(f"{args.fixture}\t{site[0]}:{site[1]}\t{q}\t{c}\n")
        print("\t".join([args.fixture, f"{site[0]}:{site[1]}", jb.get("ad_after", "?"), emitted or "?"]
                        + [str(cls[c]) for c in CLASSES]))


if __name__ == "__main__":
    main()
