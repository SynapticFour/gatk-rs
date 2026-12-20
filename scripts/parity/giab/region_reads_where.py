#!/usr/bin/env python3
"""For the first assembly regions whose read sets differ, says where each read that only one
side has went on the other side: into which of that side's regions, if any.

Input: the `assembly-region-reads` dumps of both engines (a region line
`contig start end is_active read_count`, then `read qname start end` lines for its reads).

  region_reads_where.py java.tsv rust.tsv [--regions 2] [--reads 6]
"""
import argparse


def parse(path):
    regions, where = [], {}
    cur = None
    for line in open(path, errors="replace"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "read" and cur is not None and len(f) >= 4:
            cur["reads"][f[1]] = (int(f[2]), int(f[3]))
            where.setdefault(f[1], []).append(cur["key"])
        elif len(f) >= 5 and f[1].isdigit():
            cur = {"key": f"{f[0]}:{f[1]}-{f[2]}", "end": int(f[2]), "reads": {}}
            regions.append(cur)
    return regions, where


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("java")
    ap.add_argument("rust")
    ap.add_argument("--regions", type=int, default=2)
    ap.add_argument("--reads", type=int, default=6)
    a = ap.parse_args()
    jr, jw = parse(a.java)
    rr, rw = parse(a.rust)
    rmap = {r["key"]: r for r in rr}
    shown = 0
    for j in jr:
        r = rmap.get(j["key"])
        if r is None or set(j["reads"]) == set(r["reads"]):
            continue
        only_j = sorted(set(j["reads"]) - set(r["reads"]), key=lambda q: j["reads"][q])
        only_r = sorted(set(r["reads"]) - set(j["reads"]), key=lambda q: r["reads"][q])
        ext_end = j["end"] + 100
        print(f"region {j['key']} (padded end ~{ext_end}): java {len(j['reads'])} reads, rust {len(r['reads'])}; "
              f"only java {len(only_j)}, only rust {len(only_r)}")
        for side, names, reads, other_where in (("java", only_j, j["reads"], rw), ("rust", only_r, r["reads"], jw)):
            for q in names[: a.reads]:
                s, e = reads[q]
                print(f"  only {side}: {q} {s}-{e}; on the other side in regions: "
                      f"{', '.join(other_where.get(q, [])) or 'none'}")
        shown += 1
        if shown >= a.regions:
            break


if __name__ == "__main__":
    main()
