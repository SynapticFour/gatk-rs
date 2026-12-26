#!/usr/bin/env python3
"""Compare Java `--debug-genotyper-output` with gatk-rs `GATK_RS_GENOTYPER_DEBUG`.

Reports, per fixture, where the genotyping input differs:
  - regions that reach genotyping on one side only;
  - likelihood evidence after realignment: reads on one side only, and reads whose realigned
    position or CIGAR differ;
  - per event (genotyped start position): reads `retainEvidence` kept on one side only.

Usage: genotyper_debug_compare.py --java J --rust R [--fixture NAME] [--max N]
"""
import argparse
import re
import sys

# Java prints "read N:" twice per region: once in PairHMM (quality-modified copies, no
# "length:") and once for the realigned likelihood evidence (with "length:"). Only the
# latter is the genotyping input.
READ_RE = re.compile(
    r"^read \d+: (\S+) cigar: (\S+) mapQ: (\d+) loc: \[(-?\d+)-(-?\d+)\] unclippedloc: \[[^\]]*\] length:\d+"
)
EVENT_RE = re.compile(r"^Event at: .*?@ (\S+?):(\d+)(?:-\d+)? .*?alleles=\[([^\]]*)\].*with (\d+) reads and (\d+) disqualified")
DISQ_RE = re.compile(r"^disqualified read: \d+ (\S+) with max likelihood (\S+) and threshold (\S+)")
LL_RE = re.compile(r"^read-ll: (\S+) (\S+) (\S+)$")
ROW_RE = re.compile(r"^(\S+)((?: (?:-?[0-9.]+(?:E-?\d+)?|NaN|-Infinity|-inf|inf))+)$")


def parse(path):
    regions = {}  # span -> {"reads": {name: (cigar, start, end)}, "events": {pos: {name: [vals]}}}
    raw_reads = {}  # span -> raw "read" lines (first 400)
    order = []
    cur = None
    ev = None
    in_matrix = False
    skip_alleles_line = False
    with open(path, errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("assemblyRegion: "):
                span = line.split(": ", 1)[1].strip()
                if span in regions:
                    print(f"note: region {span} appears more than once in {path}")
                cur = regions.setdefault(span, {"reads": {}, "events": {}, "disq": {}, "ll": {}})
                order.append(span)
                ev = None
                in_matrix = False
                continue
            if cur is None:
                continue
            m = DISQ_RE.match(line)
            if m:
                cur["disq"][m.group(1)] = (float(m.group(2)), float(m.group(3)))
                continue
            m = LL_RE.match(line)
            if m:
                cur["ll"][m.group(1)] = (float(m.group(2)), float(m.group(3)))
                continue
            m = READ_RE.match(line)
            if m:
                name, cigar, _mq, s, e = m.groups()
                # Paired reads share a name; keep both by suffixing a counter.
                key = name
                k = 1
                while key in cur["reads"]:
                    k += 1
                    key = f"{name}#{k}"
                cur["reads"][key] = (cigar, int(s), int(e))
                in_matrix = False
                continue
            m = EVENT_RE.match(line)
            if m:
                # Several events can share a start (e.g. a SNP and a deletion): key by alleles.
                alleles = m.group(3).replace("*", "")
                key = f"{m.group(2)} [{alleles}]"
                k = 1
                while key in cur["events"]:
                    k += 1
                    key = f"{m.group(2)} [{alleles}]#{k}"
                ev = cur["events"].setdefault(key, {})
                in_matrix = False
                continue
            if line.startswith("Read-allele matrix:"):
                in_matrix = True
                skip_alleles_line = path_is_java
                continue
            if in_matrix and ev is not None:
                if skip_alleles_line:
                    skip_alleles_line = False
                    continue
                m = ROW_RE.match(line)
                if m:
                    vals = [float(x) if x not in ("-inf", "inf") else float(x) for x in m.group(2).split()]
                    key = m.group(1)
                    k = 1
                    while key in ev:
                        k += 1
                        key = f"{m.group(1)}#{k}"
                    ev[key] = vals
                else:
                    in_matrix = False
    return regions, order


path_is_java = False


def main():
    global path_is_java
    ap = argparse.ArgumentParser()
    ap.add_argument("--java", required=True)
    ap.add_argument("--rust", required=True)
    ap.add_argument("--fixture", default="")
    ap.add_argument("--max", type=int, default=6)
    a = ap.parse_args()
    path_is_java = True
    j, jo = parse(a.java)
    path_is_java = False
    r, ro = parse(a.rust)
    fx = a.fixture
    print(f"--- {fx}: genotyper input (java regions {len(j)}, rust regions {len(r)}) ---")
    only_j = [s for s in jo if s not in r]
    only_r = [s for s in ro if s not in j]
    if only_j:
        print(f"regions only java: {', '.join(only_j[:a.max])}")
    if only_r:
        print(f"regions only rust: {', '.join(only_r[:a.max])}")
    for span in [s for s in jo if s in r]:
        jr, rr = j[span], r[span]
        jn, rn = set(jr["reads"]), set(rr["reads"])
        moved = [n for n in jn & rn if jr["reads"][n][1:] != rr["reads"][n][1:]]
        recig = [n for n in jn & rn if jr["reads"][n][0] != rr["reads"][n][0] and n not in moved]
        evd = []
        for pos in sorted(set(jr["events"]) | set(rr["events"])):
            je, re_ = jr["events"].get(pos), rr["events"].get(pos)
            if je is None or re_ is None:
                evd.append(f"{pos}: only {'java' if re_ is None else 'rust'}")
                continue
            a_only, b_only = set(je) - set(re_), set(re_) - set(je)
            if a_only or b_only:
                evd.append(f"{pos}: reads java {len(je)} rust {len(re_)} (only java {len(a_only)}, only rust {len(b_only)})"
                           + (f" e.g. java-only {sorted(a_only)[:2]}" if a_only else "")
                           + (f" rust-only {sorted(b_only)[:2]}" if b_only else ""))
        if not (jn ^ rn or moved or recig or evd):
            print(f"{span}: same ({len(jn)} reads, {len(jr['events'])} events)")
            continue
        print(f"{span}: reads java {len(jn)} rust {len(rn)}; only java {len(jn - rn)}, only rust {len(rn - jn)}, "
              f"realigned position differs {len(moved)}, cigar differs {len(recig)}")
        for n in sorted(jn - rn)[:a.max]:
            print(f"  java-only read {n} {jr['reads'][n]}")
        for n in sorted(rn - jn)[:a.max]:
            base = n.split("#")[0]
            print(f"  rust-only read {n} {rr['reads'][n]} java-disq(max,thr)={jr['disq'].get(base)} "
                  f"rust(best,thr)={rr['ll'].get(base)}")
        for n in sorted(jn - rn)[:a.max]:
            base = n.split("#")[0]
            if base in rr["disq"]:
                print(f"  java-kept read {n} rust-disq(best,thr)={rr['disq'][base]}")
        for n in sorted(moved)[:a.max]:
            print(f"  moved {n}: java {jr['reads'][n]} rust {rr['reads'][n]}")
        for n in sorted(recig)[:a.max]:
            print(f"  cigar {n}: java {jr['reads'][n][0]} rust {rr['reads'][n][0]}")
        for e in evd[: a.max * 2]:
            print(f"  event {e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
