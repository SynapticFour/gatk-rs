#!/usr/bin/env python3
"""Print, for chosen sites, what each engine's AD computation saw: the allele lists of the Java
`ad-annotation-call` dump (everything but per-read evidence) and the distinct gatk-rs AD keys
(GATK_RS_AD_READ_DUMP) with their read counts, plus genotyper-debug lines at the position."""
import argparse
import collections
import pathlib


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sites", required=True, help="contig:pos[,contig:pos...]")
    ap.add_argument("--fixtures", required=True)
    a = ap.parse_args()
    sites = [s.strip() for s in a.sites.split(",") if s.strip()]
    for fx in sorted(pathlib.Path(a.fixtures).iterdir()):
        if not fx.is_dir():
            continue
        java = fx / "java_ad_reads.txt"
        rust = fx / "rust_ad_reads.tsv"
        seqs = collections.defaultdict(dict)
        if java.is_file():
            for line in java.open():
                p = line.rstrip("\n").split("\t", 3)
                if len(p) == 4 and p[0] == "6R91" and not p[2].startswith("evidence_"):
                    seqs[p[1]][p[2]] = p[3]
        rust_keys = collections.Counter()
        rust_inf = collections.Counter()
        if rust.is_file():
            for line in rust.open():
                p = line.rstrip("\n").split("\t")
                if len(p) >= 6:
                    rust_keys[(p[0], p[1])] += 1
                    rust_inf[(p[0], p[1])] += p[5] == "true"
        for site in sites:
            contig, pos = site.split(":")
            hits = [kv for kv in seqs.values() if kv.get("call_contig") == contig and kv.get("call_start") == pos]
            rk = [(k, n) for k, n in rust_keys.items() if k[0].startswith(f"{contig}:{pos}:")]
            if not hits and not rk:
                continue
            print(f"=== {fx.name} {site}")
            for kv in hits:
                for k, v in kv.items():
                    print(f"  java {k} = {v}")
            for (k, src), n in sorted(rk):
                print(f"  rust {k} source={src} reads={n} informative={rust_inf[(k, src)]}")
            for eng in ("java", "rust"):
                dbg = fx / f"{eng}.gtdebug.txt"
                if dbg.is_file():
                    shown = 0
                    for line in dbg.open():
                        if pos in line and shown < 25:
                            print(f"  {eng}.gtdebug: {line.rstrip()[:400]}")
                            shown += 1


if __name__ == "__main__":
    main()
