#!/usr/bin/env python3
"""Read balance of a repro fixture: which reads could explain an allele-depth gap.

For every allele in the core where Java and Rust report different AD, counts the reads in the
slice that cover the position, split by the properties GATK's read filters and HaplotypeCaller
look at, and (with --bamout) how many reads Java actually kept. A category whose count equals
the Java-minus-Rust depth gap at many sites is the likely cause.

  python3 scripts/parity/giab/read_balance.py --bam reads.bam --java java.vcf --rust rust.vcf \\
      --core 21:10415085-10415501 [--bamout java.bamout.bam] --fixture ad_only_01

Prints TSV rows (header with --header): fixture, pos, ref, alt, java_ad, rust_ad, gap, then
one count per category. Needs samtools on PATH.
"""
from __future__ import annotations

import argparse
import importlib.util
import re
import subprocess
from pathlib import Path

spec = importlib.util.spec_from_file_location("census", Path(__file__).with_name("divergence_census.py"))
census = importlib.util.module_from_spec(spec)
spec.loader.exec_module(census)

CATEGORIES = (
    "reads",            # all records covering the position (after nothing)
    "duplicate",        # flag 0x400
    "secondary",        # flag 0x100
    "supplementary",    # flag 0x800
    "qc_fail",          # flag 0x200
    "mapq0",
    "mapq_lt20",        # GATK HC MappingQualityReadFilter default minimum is 20
    "mate_unmapped",    # flag 0x8 on a paired read
    "mate_other_contig",
    "pair_overlap",     # both mates of a fragment cover the position
    "softclip_ge20",    # at least 20 soft-clipped bases
    "indel_in_read",    # CIGAR has I or D
    "not_proper_pair",  # paired, flag 0x2 unset
    "kept_by_java",     # reads at the position in Java's --bamout (artificial haplotypes excluded)
)
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def ref_span(pos, cigar):
    return pos + sum(int(n) for n, op in CIGAR.findall(cigar) if op in "MDN=X") - 1


def reads_at(bam, chrom, pos):
    out = subprocess.run(["samtools", "view", bam, f"{chrom}:{pos}-{pos}"], capture_output=True,
                         text=True, check=True).stdout
    for line in out.splitlines():
        f = line.split("\t")
        start, cigar = int(f[3]), f[5]
        if cigar == "*" or not start <= pos <= ref_span(start, cigar):
            continue
        yield f


def balance(bam, bamout, chrom, pos):
    c = dict.fromkeys(CATEGORIES, 0)
    names = {}
    for f in reads_at(bam, chrom, pos):
        flag, mapq, cigar, rnext = int(f[1]), int(f[4]), f[5], f[6]
        c["reads"] += 1
        c["duplicate"] += bool(flag & 0x400)
        c["secondary"] += bool(flag & 0x100)
        c["supplementary"] += bool(flag & 0x800)
        c["qc_fail"] += bool(flag & 0x200)
        c["mapq0"] += mapq == 0
        c["mapq_lt20"] += mapq < 20
        paired = bool(flag & 0x1)
        c["mate_unmapped"] += paired and bool(flag & 0x8)
        c["mate_other_contig"] += paired and rnext not in ("=", "*", f[2])
        c["not_proper_pair"] += paired and not flag & 0x2
        c["softclip_ge20"] += sum(int(n) for n, op in CIGAR.findall(cigar) if op == "S") >= 20
        c["indel_in_read"] += bool(re.search(r"\d+[ID]", cigar))
        if not flag & 0x900:
            names[f[0]] = names.get(f[0], 0) + 1
    c["pair_overlap"] = sum(1 for n in names.values() if n > 1)
    if bamout:
        c["kept_by_java"] = sum(1 for f in reads_at(bamout, chrom, pos)
                                if not any(t.startswith("RG:Z:ArtificialHaplotype") for t in f[11:]))
    else:
        c["kept_by_java"] = ""
    return c


def ad_sum(rec):
    try:
        return sum(int(x) for x in rec[1]["sample"].get("AD", "").split(","))
    except ValueError:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bam", required=True)
    ap.add_argument("--bamout")
    ap.add_argument("--java", required=True)
    ap.add_argument("--rust", required=True)
    ap.add_argument("--core", required=True)
    ap.add_argument("--fixture", default="-")
    ap.add_argument("--header", action="store_true")
    args = ap.parse_args()
    chrom, _, span = args.core.partition(":")
    lo, hi = (int(x) for x in span.split("-"))
    if args.header:
        print("\t".join(("fixture", "pos", "ref", "alt", "java_ad", "rust_ad", "gap") + CATEGORIES))
    java, rust = census.load([args.java]), census.load([args.rust])
    for key in sorted(set(java) & set(rust), key=lambda k: k[1]):
        c_, pos, ref, alt = key
        if c_ != chrom or not lo - 5 <= pos <= hi + 5:
            continue
        ja, ra = ad_sum(java[key]), ad_sum(rust[key])
        if ja is None or ra is None or ja == ra:
            continue
        c = balance(args.bam, args.bamout, chrom, pos)
        print("\t".join(str(x) for x in (args.fixture, pos, ref, alt, ja, ra, ja - ra, *c.values())))


if __name__ == "__main__":
    main()
