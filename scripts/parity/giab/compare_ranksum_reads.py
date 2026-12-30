#!/usr/bin/env python3
"""Compare per-read rank-sum inputs: Java `ranksum-annotation-call` vs gatk-rs GATK_RS_RANKSUM_DUMP.

Both sides write `ranksum contig:pos vc_end qname flags class informative readpos baseq mq start cigar`.
For every call site present on either side the script lists the reads whose rank-sum
contribution differs: present on one side only, another best-allele class or informative
flag, another vc end, or another ReadPosRankSum / BaseQRankSum / MQRankSum element. A read
counts for a rank sum only when it is informative and its class is ref or alt, so the report
marks whether a difference reaches a rank-sum list.

Usage: compare_ranksum_reads.py --java java.txt --rust rust.tsv [--fixture NAME] [--sites 20:123,21:456]
"""
import argparse
from collections import defaultdict

FIELDS = ("vc_end", "class", "informative", "readpos", "baseq", "mq", "start", "cigar")


def num(v):
    if v == "NA":
        return None
    try:
        return float(v)
    except ValueError:
        return v


def load(path):
    sites = defaultdict(dict)
    try:
        fh = open(path)
    except FileNotFoundError:
        return sites
    with fh:
        for line in fh:
            if not line.startswith("ranksum\t"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue
            _, site, vc_end, qname, flags, cls, inf, rp, bq, mq, start, cigar = p[:12]
            sites[site][(qname, flags)] = {
                "vc_end": vc_end,
                "class": cls,
                "informative": inf.lower(),
                "readpos": num(rp),
                "baseq": num(bq),
                "mq": num(mq),
                "start": start,
                "cigar": cigar,
            }
    return sites


def counts(rec):
    return rec is not None and rec["informative"] == "true" and rec["class"] in ("ref", "alt")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--java", required=True)
    ap.add_argument("--rust", required=True)
    ap.add_argument("--fixture", default="")
    ap.add_argument("--sites", default="", help="only these contig:pos sites")
    ap.add_argument("--max-reads", type=int, default=12)
    ap.add_argument("--max-sites", type=int, default=10, help="sites printed per fixture")
    ap.add_argument("--rust-gtdebug", help="rust.gtdebug.txt: print the realignment steps of reads whose cigar differs")
    ap.add_argument("--all", action="store_true",
                    help="also list sites whose differences never reach a rank-sum list")
    a = ap.parse_args()
    java, rust = load(a.java), load(a.rust)
    realign_steps = defaultdict(list)
    if a.rust_gtdebug:
        try:
            for line in open(a.rust_gtdebug):
                if line.startswith("rust-realign-cigar "):
                    _, key, rest = line.rstrip("\n").split(" ", 2)
                    realign_steps[key].append(rest)
        except FileNotFoundError:
            pass
    recigar = set()
    want = {s for s in a.sites.split(",") if s}
    all_sites = sorted(set(java) | set(rust), key=lambda s: (s.split(":")[0], int(s.split(":")[1])))
    tag = f"{a.fixture}: " if a.fixture else ""
    n_diff_sites = 0
    for site in all_sites:
        if want and site not in want:
            continue
        j, r = java.get(site, {}), rust.get(site, {})
        lines = []
        for key in sorted(set(j) | set(r)):
            jr, rr = j.get(key), r.get(key)
            if jr == rr:
                continue
            reaches = counts(jr) or counts(rr)
            if jr is None:
                what = f"rust-only {rr['class']} inf={rr['informative']} rp={rr['readpos']} bq={rr['baseq']}"
            elif rr is None:
                what = f"java-only {jr['class']} inf={jr['informative']} rp={jr['readpos']} bq={jr['baseq']}"
            else:
                diffs = [f"{f} java={jr[f]} rust={rr[f]}" for f in FIELDS if jr[f] != rr[f]]
                if jr["cigar"] != rr["cigar"]:
                    recigar.add((f"{key[0]}/{key[1]}", jr["cigar"], rr["cigar"]))
                what = "; ".join(diffs)
            lines.append((not reaches, f"    {'*' if reaches else ' '} {key[0]}/{key[1]}: {what}"))
        if not java.get(site) or not rust.get(site):
            side = "java" if site in java else "rust"
            n_diff_sites += 1
            if n_diff_sites <= a.max_sites:
                print(f"{tag}{site}: only in {side} dump ({len(j) or len(r)} reads)")
            continue
        reach = sum(1 for nr, _ in lines if not nr)
        if lines and (reach or a.all):
            n_diff_sites += 1
            if n_diff_sites > a.max_sites:
                continue
            print(f"{tag}{site}: {len(lines)} read(s) differ, {reach} reach a rank-sum list "
                  f"(java {len(j)} reads, rust {len(r)} reads)")
            for _, l in sorted(lines)[: a.max_reads]:
                print(l)
    for read, jc, rc in sorted(recigar)[:10]:
        print(f"{tag}realigned cigar java {jc} rust {rc} for {read}")
        for st in list(dict.fromkeys(realign_steps.get(read, [])))[:4]:
            print(f"    rust steps: {st}")
    print(f"{tag}rank-sum read compare: {len(all_sites)} sites, {n_diff_sites} with differences"
          f"{'' if a.all else ' that reach a rank-sum list'}")


if __name__ == "__main__":
    main()
