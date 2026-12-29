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
RPK_RE = re.compile(r"^rust-pk: k=(\d+)\t(.*)$")
RKMER_RE = re.compile(r"^rust-kmer: (.*)$")
REXT_RE = re.compile(r"^rust-extract: (.*)$")
RPAD_RE = re.compile(r"^rust-trimpad: start=(\d+) end=(\d+) ref=(\S+) alts=(\S+) isIndel=(\S+) padding=(\d+)")
RHAP_RE = re.compile(r"^rust-hap \d+: ref=(\S+) cigar=(\S+) seq=(\S+)")
TRIM_RE = re.compile(r"^Padded and trimmed the region to this span: (\S+)")
PAIRHMM_RE = re.compile(
    r"^read \d+: (\S+) cigar: (\S+) mapQ: (\d+) loc: \[(-?\d+)-(-?\d+)\] unclippedloc: \[[^\]]*\]$"
)
DISQ_RE = re.compile(r"^disqualified read: \d+ (\S+) with max likelihood (\S+) and threshold (\S+)")
AMAP_RE = re.compile(r"^Allele: (\S+) Haps: (.*)$")
LL_RE = re.compile(r"^read-ll: (\S+) (\S+) (\S+)$")
ROW_RE = re.compile(r"^(\S+)((?: (?:-?[0-9.]+(?:E-?\d+)?|NaN|-Infinity|-inf|inf))+)$")


def parse(path):
    regions = {}  # span -> {"reads": {name: (cigar, start, end)}, "events": {pos: {name: [vals]}}}
    raw_reads = {}  # span -> raw "read" lines (first 400)
    order = []
    cur = None
    last_trim = None
    pending_q = None
    pending_s = None
    ev = None
    amap = {}
    evraw = []
    in_matrix = False
    skip_alleles_line = False
    with open(path, errors="replace") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("assemblyRegion: "):
                span = line.split(": ", 1)[1].strip()
                if span in regions:
                    print(f"note: region {span} appears more than once in {path}")
                cur = regions.setdefault(
                    span, {"reads": {}, "events": {}, "disq": {}, "ll": {}, "pq": {}, "scores": {}}
                )
                pending_q = None
                pending_s = None
                # Java prints the trim line before the region header; gatk-rs inside it.
                if path_is_java and last_trim:
                    cur["trim"] = last_trim
                last_trim = None
                order.append(span)
                ev = None
                in_matrix = False
                continue
            m = RPK_RE.match(line)
            if m and cur is not None:
                cur.setdefault("pk", {})[int(m.group(1))] = m.group(2).strip()
                continue
            m = RKMER_RE.match(line)
            if m and cur is not None:
                cur.setdefault("kmers", []).append(m.group(1))
                continue
            m = REXT_RE.match(line)
            if m and cur is not None:
                cur.setdefault("extract", []).append(dict(x.split("=") for x in m.group(1).split()))
                continue
            m = RPAD_RE.match(line)
            if m and cur is not None:
                cur.setdefault("pads", set()).add(m.groups()[:4] + (m.group(6),))
                continue
            m = RHAP_RE.match(line)
            if m and cur is not None:
                cur.setdefault("haps", []).append((m.group(3), m.group(2), m.group(1) == "true"))
                continue
            m = TRIM_RE.match(line)
            if m:
                if path_is_java:
                    last_trim = m.group(1)
                elif cur is not None:
                    cur["trim"] = m.group(1)
                continue
            if cur is None:
                continue
            if pending_q is not None and line.startswith("["):
                cur["pq"][pending_q] = [int(x) for x in line.strip("[]\n ").split(", ") if x]
                pending_q = None
                continue
            if pending_s is not None and line.startswith(","):
                cur["scores"][pending_s] = [float(x) for x in line.strip().split(",")[1:]]
                pending_s = None
                continue
            m = PAIRHMM_RE.match(line)
            if m:
                name = m.group(1)
                key = name
                k = 1
                while key in cur["pq"]:
                    k += 1
                    key = f"{name}#{k}"
                cur["pq"][key] = []
                pending_q = key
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
                pending_s = key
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
                amap = cur.setdefault("amap", {}).setdefault(m.group(2), {})
                evraw = cur.setdefault("evraw", {}).setdefault(m.group(2), [])
                evraw.append(line.rstrip()[:400])
                in_matrix = False
                continue
            m = AMAP_RE.match(line)
            if m and cur is not None and not in_matrix:
                # `haplotype alleles key`: merged allele -> likelihood columns of its haplotypes.
                haps = frozenset(int(x) for x in m.group(2).replace(" ", "").split(",") if x)
                amap[m.group(1).replace("*", "")] = haps
                evraw.append(line.rstrip()[:400])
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
    ap.add_argument("--diff-regions-out", help="append region spans whose per-haplotype scores differ")
    ap.add_argument("--java-pk", help="Java harness production-kmer-graphs output")
    ap.add_argument("--java-haps", help="Java harness hap-trim-at-loc output (trimmed sets)")
    a = ap.parse_args()
    path_is_java = True
    j, jo = parse(a.java)
    path_is_java = False
    r, ro = parse(a.rust)
    fx = a.fixture
    jh = None
    jpads = {}
    jpk = {}
    if a.java_pk:
        try:
            with open(a.java_pk) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 3 and f[0] == "pk":
                        k = int(f[2].split("=")[1])
                        jpk.setdefault(f[1], {})[k] = "\t".join(f[3:])
        except OSError:
            pass
    if a.java_haps:
        jh = {}
        cur_span = None
        try:
            with open(a.java_haps) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) >= 3 and f[0] == "6R131" and f[1] == "region_active":
                        cur_span = f[2]
                        jh[cur_span] = []
                    elif len(f) >= 3 and f[0] == "6R253" and f[1] == "pad" and cur_span:
                        kv = dict(x.split("=", 1) for x in f[2:] if "=" in x)
                        jpads.setdefault(cur_span, set()).add(
                            (kv["start"], kv["end"], kv["ref"], kv["alts"], kv["padding"]))
                    elif len(f) >= 3 and f[0] == "6R131" and f[1] == "hap" and f[2] == "stage=trimmed" and cur_span:
                        kv = dict(x.split("=", 1) for x in f[2:] if "=" in x)
                        jh[cur_span].append((kv.get("seq", ""), kv.get("cigar", ""), kv.get("isRef") == "true"))
        except OSError:
            jh = None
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
        # Raw `Event at` + `haplotype alleles key` lines where the merged allele order differs.
        shown = 0
        for pos in sorted(set(jr.get("evraw", {})) & set(rr.get("evraw", {})), key=int):
            jl, rl = jr["evraw"][pos], rr["evraw"][pos]
            al = lambda ls: [EVENT_RE.match(x).group(3).replace("*", "") for x in ls if EVENT_RE.match(x)]
            if al(jl) != al(rl) and shown < 3:
                shown += 1
                ja, ra = jr.get("amap", {}).get(pos, {}), rr.get("amap", {}).get(pos, {})
                fj = {k: (min(v) if v else None, len(v)) for k, v in ja.items()}
                fr = {k: (min(v) if v else None, len(v)) for k, v in ra.items()}
                evd.append(f"{pos} header java: {jl[0][:160]}")
                evd.append(f"{pos} (first hap, n haps) java {fj} | rust {fr} | maps equal {ja == ra}")
        for pos in sorted(set(jr.get("amap", {})) & set(rr.get("amap", {})), key=int):
            ja, ra = jr["amap"][pos], rr["amap"][pos]
            if ja and ra and ja != ra:
                for al in sorted(set(ja) | set(ra)):
                    if ja.get(al) != ra.get(al):
                        evd.append(f"{pos} allele {al[:40]}: haps java {sorted(ja.get(al, []))[:12]} "
                                   f"rust {sorted(ra.get(al, []))[:12]}")
        def qual_note(n):
            jq, rq = jr["pq"].get(n), rr["pq"].get(n)
            if jq is None or rq is None:
                return f"quals java {'-' if jq is None else len(jq)} rust {'-' if rq is None else len(rq)}"
            if jq == rq:
                return f"quals equal ({len(jq)})"
            if len(jq) != len(rq):
                return f"quals length java {len(jq)} rust {len(rq)}"
            i = next(i for i in range(len(jq)) if jq[i] != rq[i])
            return f"quals differ at {i}: java {jq[i]} rust {rq[i]}"

        scd = []
        for n in sorted(jn & rn):
            js, rs = jr["scores"].get(n), rr["scores"].get(n)
            if js and rs and abs(max(js) - max(rs)) > 1e-2:
                scd.append((abs(max(js) - max(rs)), n, max(js), max(rs)))
        scd.sort(reverse=True)
        nh_j = max((len(v) for v in jr["scores"].values()), default=0)
        nh_r = max((len(v) for v in rr["scores"].values()), default=0)
        anycol = any(
            jr["scores"].get(n) and rr["scores"].get(n) and len(jr["scores"][n]) == len(rr["scores"][n])
            and any(abs(x - y) > 1e-3 for x, y in zip(jr["scores"][n], rr["scores"][n]))
            for n in jn & rn
        )
        if rr.get("kmers"):
            print(f"  rust assembly k-mers: " + " | ".join(rr["kmers"]))
        if span in jpk and rr.get("pk"):
            for k in sorted(set(jpk[span]) & set(rr["pk"])):
                jv, rv = jpk[span][k], rr["pk"][k]
                # Java prints every step; gatk-rs stops at the same steps only in debug order.
                if jv.replace("\treads=", "\t#") .split("\t#")[0] != rv.split("\treads=")[0]:
                    print(f"  createGraph k={k}: java {jv} | rust {rv}")
        if jr.get("trim") != rr.get("trim"):
            print(f"{span}: trimmed padded span java {jr.get('trim')} rust {rr.get('trim')}")
            if a.diff_regions_out:
                with open(a.diff_regions_out, "a") as fh:
                    fh.write(span + "\n")
            if span in jpads:
                rp = rr.get("pads", set())
                for t in sorted(jpads[span] - rp, key=lambda x: int(x[0])):
                    print(f"  trim variant java-only start={t[0]} end={t[1]} ref={t[2]} alt={t[3]} pad={t[4]}")
                for t in sorted(rp - jpads[span], key=lambda x: int(x[0])):
                    print(f"  trim variant rust-only start={t[0]} end={t[1]} ref={t[2]} alt={t[3]} pad={t[4]}")
        if not (jn ^ rn or moved or recig or evd or scd or nh_j != nh_r or anycol):
            print(f"{span}: same ({len(jn)} reads, {len(jr['events'])} events)")
            continue
        print(f"{span}: reads java {len(jn)} rust {len(rn)}; only java {len(jn - rn)}, only rust {len(rn - jn)}, "
              f"realigned position differs {len(moved)}, cigar differs {len(recig)}; "
              f"haplotypes java {nh_j} rust {nh_r}; best-score differs {len(scd)}")
        def vec_note(n):
            js, rs = jr["scores"].get(n), rr["scores"].get(n)
            if not js or not rs or len(js) != len(rs):
                return ""
            idx = [i for i in range(len(js)) if abs(js[i] - rs[i]) > 1e-3]
            ex = ", ".join(f"h{i}: {js[i]:.3f}/{rs[i]:.3f}" for i in idx[:4])
            return f"; per-haplotype differs at {len(idx)}/{len(js)} ({ex})"

        # Haplotype columns whose score differs for any shared read (both sides use
        # SIZE_AND_BASE_ORDER, so column i is the same haplotype when the sets agree).
        cols = {}
        for n in jn & rn:
            js, rs = jr["scores"].get(n), rr["scores"].get(n)
            if js and rs and len(js) == len(rs):
                for i in range(len(js)):
                    if abs(js[i] - rs[i]) > 1e-3:
                        cols[i] = cols.get(i, 0) + 1
        # A realigned cigar that differs while scores agree points at the hap->ref cigar of the
        # best haplotype, so those regions get the trimmed-haplotype comparison too.
        if (cols or scd or recig) and a.diff_regions_out:
            with open(a.diff_regions_out, "a") as fh:
                fh.write(span + "\n")
        if jh is not None and span in jh:
            js_set = jh[span]
            rs_set = rr.get("haps", [])
            jseqs = [x[0] for x in js_set]
            rseqs = [x[0] for x in rs_set]
            print(f"  trimmed haplotypes java {len(jseqs)} rust {len(rseqs)}; "
                  f"same order {jseqs == rseqs}; same set {set(jseqs) == set(rseqs)}")
            for tag, mine, other, src in (("java-only", js_set, set(rseqs), "java"),
                                           ("rust-only", rs_set, set(jseqs), "rust")):
                for seq, cig, isref in mine:
                    if seq not in other:
                        print(f"    {tag} hap len {len(seq)} ref={isref} cigar={cig} seq={seq}")
            rcig = {x[0]: x[1] for x in rs_set}
            ncig = 0
            for seq, cig, isref in js_set:
                if seq in rcig and rcig[seq] != cig:
                    ncig += 1
                    if ncig <= a.max:
                        print(f"    hap cigar differs (len {len(seq)} ref={isref}): java {cig} rust {rcig[seq]}")
            if ncig:
                print(f"    hap cigars differ for {ncig} shared haplotypes")
            if set(jseqs) == set(rseqs) and jseqs != rseqs:
                for i, (x, y) in enumerate(zip(jseqs, rseqs)):
                    if x != y:
                        print(f"    first order difference at {i}: java len {len(x)} rust len {len(y)}")
                        break
        if cols:
            print(f"  haplotype columns with differing scores (col:reads): "
                  + ", ".join(f"{i}:{c}" for i, c in sorted(cols.items())[:12]))
        for d, n, jm, rm in scd[: a.max]:
            print(f"  best score {n}: java {jm:.4f} rust {rm:.4f}; {qual_note(n)}{vec_note(n)}")
        for n in sorted(jn - rn)[:a.max]:
            print(f"  java-only read {n} {jr['reads'][n]}")
        for n in sorted(rn - jn)[:a.max]:
            base = n.split("#")[0]
            print(f"  rust-only read {n} {rr['reads'][n]} java-disq(max,thr)={jr['disq'].get(base)} "
                  f"rust(best,thr)={rr['ll'].get(base)}; {qual_note(n)}")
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
    # gatk-rs findBestPaths drops (Java drops nothing in a graph where the harness probe
    # reports extracted == kbest paths): non-dup drops point at the SW cigar step.
    for span, reg in r.items():
        for e in reg.get("extract", []):
            if any(int(e.get(k, 0)) for k in ("sw_none", "short", "reflen_mismatch")):
                print(f"{span}: rust findBestPaths drops " + " ".join(f"{k}={v}" for k, v in e.items()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
