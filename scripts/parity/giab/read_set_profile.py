#!/usr/bin/env python3
"""Profiles reads that one engine uses for a site's AD and the other does not.

Input: lines `fixture  site  qname  class` (compare_ad_reads.py --reads-out) and the fixtures
directory with each fixture's reads.bam. For every such read it looks at how the read sits
relative to the site and reports, per class, how often each property holds. A property that
holds for nearly all missing_in_rust reads and rarely for reads both engines use points at the
rule that drops them.

  python3 scripts/parity/giab/read_set_profile.py --reads diff_reads.tsv --fixtures fixtures

Needs samtools on PATH.
"""
from __future__ import annotations

import argparse
import collections
import re
import subprocess

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def spans(pos, cigar):
    """(aligned_start, aligned_end, unclipped_start, unclipped_end, deletion_at) 1-based."""
    ops = CIGAR.findall(cigar)
    ref_len = sum(int(n) for n, op in ops if op in "MDN=X")
    lead = int(ops[0][0]) if ops and ops[0][1] == "S" else 0
    tail = int(ops[-1][0]) if ops and ops[-1][1] == "S" else 0
    dels, p = [], pos
    for n, op in ops:
        n = int(n)
        if op in "DN":
            dels.append((p, p + n - 1))
        if op in "MDN=X":
            p += n
    return pos, pos + ref_len - 1, pos - lead, pos + ref_len - 1 + tail, dels


def props(rec, site):
    flag, pos, mapq, cigar = int(rec[1]), int(rec[3]), int(rec[4]), rec[5]
    a0, a1, u0, u1, dels = spans(pos, cigar)
    out = {
        "aligned_covers_site": a0 <= site <= a1,
        "only_softclip_covers_site": not (a0 <= site <= a1) and u0 <= site <= u1,
        "site_in_deletion": any(d0 <= site <= d1 for d0, d1 in dels),
        "ends_within_3bp_of_site": a0 <= site <= a1 and (site - a0 < 3 or a1 - site < 3),
        "ends_within_10bp_of_site": a0 <= site <= a1 and (site - a0 < 10 or a1 - site < 10),
        "starts_after_site": a0 > site,
        "ends_before_site": a1 < site,
        "softclipped": "S" in cigar,
        "has_indel": bool(re.search(r"\d+[ID]", cigar)),
        "mapq_lt20": mapq < 20,
        "mapq_60": mapq == 60,
        "duplicate": bool(flag & 0x400),
        "supplementary": bool(flag & 0x800),
        "reverse_strand": bool(flag & 0x10),
        "first_of_pair": bool(flag & 0x40),
    }
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", required=True)
    ap.add_argument("--fixtures", required=True)
    args = ap.parse_args()
    by_fx = collections.defaultdict(list)
    for line in open(args.reads):
        p = line.rstrip("\n").split("\t")
        if len(p) == 4:
            by_fx[p[0]].append(p)
    tally = collections.defaultdict(collections.Counter)
    n = collections.Counter()
    for fx, rows in by_fx.items():
        sam = subprocess.run(["samtools", "view", f"{args.fixtures}/{fx}/reads.bam"], capture_output=True,
                             text=True).stdout
        recs = collections.defaultdict(list)
        for line in sam.splitlines():
            f = line.split("\t")
            recs[f[0]].append(f)
        for _fx, site, qname, cls in rows:
            pos = int(site.rsplit(":", 1)[1])
            cands = recs.get(qname, [])
            if not cands:
                tally[cls]["not_in_slice"] += 1
                n[cls] += 1
                continue
            # A read name can be two mates; take the mate nearest the site.
            rec = min(cands, key=lambda f: abs(int(f[3]) - pos))
            n[cls] += 1
            for k, v in props(rec, pos).items():
                tally[cls][k] += v
    # GATK HaplotypeCaller downsamples to 50 reads per alignment start. If no start in a
    # slice reaches that, downsampling cannot explain differing read sets there.
    max_start = {}
    for fx in by_fx:
        sam = subprocess.run(["samtools", "view", "-F", "0xF04", f"{args.fixtures}/{fx}/reads.bam"],
                             capture_output=True, text=True).stdout
        starts = collections.Counter(tuple(l.split("\t", 4)[2:4]) for l in sam.splitlines())
        max_start[fx] = max(starts.values()) if starts else 0
    keys = sorted({k for c in tally.values() for k in c})
    classes = sorted(n)
    print("| Property | " + " | ".join(f"{c} (n={n[c]})" for c in classes) + " |")
    print("|---|" + "---|" * len(classes))
    for k in keys:
        print(f"| {k} | " + " | ".join(f"{100 * tally[c][k] / max(1, n[c]):.1f} %" for c in classes) + " |")
    over = sorted(fx for fx, v in max_start.items() if v > 50)
    print(f"\nMost reads sharing one alignment start in any fixture: {max(max_start.values(), default=0)} "
          f"(GATK downsamples above 50; fixtures above that: {', '.join(over) or 'none'}).")


if __name__ == "__main__":
    main()
