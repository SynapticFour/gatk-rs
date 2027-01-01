#!/usr/bin/env python3
"""Record-level equivalence of two single-sample VCFs (Java GATK vs gatk-rs).

A record is *identical* when CHROM, POS, REF, ALT (in order), QUAL, FILTER, every INFO key/value
and every FORMAT key/value of the sample are equal. Values are compared as written, except that
numbers are compared after parsing (so "1.00" == "1.0"); no tolerance is applied.

A record is *byte-identical* when, in addition, QUAL through the sample column are the same text:
INFO and FORMAT key order, the GT separator and number formatting included. Byte identity is
reported (text:* rows) and gated where the ratchet sets min_byte_identical_records.

usage: vcf_record_diff.py JAVA.vcf RUST.vcf [--json OUT.json] [--examples N]
           [--ratchet RATCHET.json [--update-ratchet]]

Exit code 0, or 3 when --ratchet is given and the identity fell below the recorded floor.
"""
import argparse
import gzip
import json
import re
import sys
from collections import Counter, defaultdict

OUT_OF_ORDER = {}
NUM = re.compile(r"^[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d+)?$")


def norm(v):
    """Canonical form of one VCF value (comma lists element-wise)."""
    if v is None:
        return None
    parts = v.split(",")
    out = []
    for p in parts:
        if NUM.match(p):
            f = float(p)
            out.append(repr(int(f)) if f == int(f) and abs(f) < 1e15 else repr(f))
        else:
            out.append(p)
    return ",".join(out)


def _contig_order(path):
    """Contig rank by first appearance in the file (shard-concatenated VCFs are sorted per
    contig, but contigs follow shard order, not the dictionary)."""
    op = gzip.open if path.endswith(".gz") else open
    order = {}
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom = line.split("\t", 1)[0]
            if chrom not in order:
                order[chrom] = len(order)
    return order


def iter_sites(path, order):
    """Records grouped by site, in file order: yields ((contig rank, pos), {key: record}).

    Streams the file (gVCFs hold millions of block records). Sites must be ascending.
    """
    op = gzip.open if path.endswith(".gz") else open
    cur, group, last = None, {}, None
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos, _id, ref, alt, qual, flt, info = f[:8]
            if chrom not in order:
                order[chrom] = len(order)
            site = (order[chrom], int(pos))
            info_d = {}
            if info not in (".", ""):
                for kv in info.split(";"):
                    k, _, v = kv.partition("=")
                    info_d[k] = v if _ else "<flag>"
            fmt_d = {}
            if len(f) >= 10:
                keys = f[8].split(":")
                samples = f[9:]
                for si, col in enumerate(samples):
                    vals = col.split(":")
                    # Multi-sample VCFs (CombineGVCFs / GenotypeGVCFs): keys per sample column.
                    prefix = f"{si}:" if len(samples) > 1 else ""
                    for i, k in enumerate(keys):
                        fmt_d[prefix + k] = vals[i] if i < len(vals) else "."
            rec = {"QUAL": qual, "FILTER": flt, "INFO": info_d, "FORMAT": fmt_d,
                   "LINE": "\t".join(f[5:10])[:600], "RAW": "\t".join(f[5:])}
            key = (chrom, int(pos), ref, alt)
            if site != cur:
                if cur is not None:
                    yield cur, group
                if last is not None and site < last:
                    # Out-of-order output is itself a divergence; the merge-join then pairs
                    # those records as one-sided. Counted and reported, not fatal.
                    OUT_OF_ORDER[path] = OUT_OF_ORDER.get(path, 0) + 1
                    if OUT_OF_ORDER[path] <= 5:
                        print(f"[record-diff] {path}: record out of order at {chrom}:{pos}", file=sys.stderr)
                cur, group = site, {}
                last = max(last, site) if last is not None else site
            group[key] = rec
    if cur is not None:
        yield cur, group


def site_key(k):
    return (k[0], k[1])


def _record_diffs(j, r):
    diffs = []
    if norm(j["QUAL"]) != norm(r["QUAL"]):
        diffs.append(("QUAL", j["QUAL"], r["QUAL"]))
    if j["FILTER"] != r["FILTER"]:
        diffs.append(("FILTER", j["FILTER"], r["FILTER"]))
    for kk in sorted(set(j["INFO"]) | set(r["INFO"])):
        a, b = j["INFO"].get(kk), r["INFO"].get(kk)
        if norm(a) != norm(b):
            diffs.append(("INFO/" + kk, a, b))
    for kk in sorted(set(j["FORMAT"]) | set(r["FORMAT"])):
        a, b = j["FORMAT"].get(kk), r["FORMAT"].get(kk)
        if kk.rsplit(":", 1)[-1] == "GT" and a and b:
            a, b = a.replace("|", "/"), b.replace("|", "/")
        if norm(a) != norm(b):
            diffs.append(("FORMAT/" + kk, a, b))
    return diffs


def _text_diffs(j, r):
    """Why two value-identical records still differ as text."""
    jf, rf = j["RAW"].split("\t"), r["RAW"].split("\t")
    out = []
    if len(jf) > 2 and len(rf) > 2:
        jk = [kv.partition("=")[0] for kv in jf[2].split(";")]
        rk = [kv.partition("=")[0] for kv in rf[2].split(";")]
        if jk != rk:
            out.append("INFO_order")
        jv = dict(kv.partition("=")[::2] for kv in jf[2].split(";"))
        rv = dict(kv.partition("=")[::2] for kv in rf[2].split(";"))
        for k in sorted(set(jv) & set(rv)):
            if jv[k] != rv[k]:
                out.append("INFO_text/" + k)
    if len(jf) > 3 and len(rf) > 3 and jf[3] != rf[3]:
        out.append("FORMAT_order")
    if len(jf) > 4 and len(rf) > 4:
        jd = dict(zip(jf[3].split(":"), jf[4].split(":")))
        rd = dict(zip(rf[3].split(":"), rf[4].split(":")))
        for k in sorted(set(jd) & set(rd)):
            if jd[k] != rd[k]:
                out.append("FORMAT_text/" + k)
    if jf[0] != rf[0]:
        out.append("QUAL_text")
    return out or ["other"]


def compare(java_path, rust_path, n_examples):
    order = _contig_order(java_path)
    field_mismatch = Counter()
    examples = defaultdict(list)
    c = Counter()
    java_only_ex, rust_only_ex = [], []
    ji, ri = iter_sites(java_path, order), iter_sites(rust_path, order)
    jn, rn = next(ji, None), next(ri, None)
    while jn is not None or rn is not None:
        if rn is None or (jn is not None and jn[0] < rn[0]):
            jg, rg = jn[1], {}
            jn = next(ji, None)
        elif jn is None or rn[0] < jn[0]:
            jg, rg = {}, rn[1]
            rn = next(ri, None)
        else:
            jg, rg = jn[1], rn[1]
            jn, rn = next(ji, None), next(ri, None)
        c["java_records"] += len(jg)
        c["rust_records"] += len(rg)
        for k in sorted(set(jg) | set(rg)):
            c["union_records"] += 1
            if k in jg and k in rg:
                c["same_key_records"] += 1
                diffs = _record_diffs(jg[k], rg[k])
                if not diffs:
                    c["identical_records"] += 1
                    # Byte identity of QUAL..SAMPLE as written: catches what the value comparison
                    # forgives (FORMAT/INFO key order, GT phasing separator, number formatting).
                    if jg[k]["RAW"] == rg[k]["RAW"]:
                        c["byte_identical_records"] += 1
                    else:
                        for name in _text_diffs(jg[k], rg[k]):
                            field_mismatch["text:" + name] += 1
                            if len(examples["text:" + name]) < n_examples:
                                examples["text:" + name].append(
                                    {"site": f"{k[0]}:{k[1]} {k[2]}>{k[3]}", "java": "", "rust": "",
                                     "java_line": jg[k]["LINE"], "rust_line": rg[k]["LINE"]})
                for name, a, b in diffs:
                    field_mismatch[name] += 1
                    if len(examples[name]) < n_examples:
                        examples[name].append(
                            {"site": f"{k[0]}:{k[1]} {k[2]}>{k[3]}", "java": a, "rust": b,
                             "java_line": jg[k]["LINE"], "rust_line": rg[k]["LINE"]}
                        )
            elif k in jg:
                c["java_only"] += 1
                c["java_only_same_site_other_alleles"] += bool(rg)
                if len(java_only_ex) < n_examples:
                    java_only_ex.append(f"{k[0]}:{k[1]} {k[2]}>{k[3]}")
            else:
                c["rust_only"] += 1
                c["rust_only_same_site_other_alleles"] += bool(jg)
                if len(rust_only_ex) < n_examples:
                    rust_only_ex.append(f"{k[0]}:{k[1]} {k[2]}>{k[3]}")
    union = c["union_records"]
    return {
        "java_records": c["java_records"],
        "rust_records": c["rust_records"],
        "union_records": union,
        "same_key_records": c["same_key_records"],
        "identical_records": c["identical_records"],
        "byte_identical_records": c["byte_identical_records"],
        "identity": c["identical_records"] / union if union else 1.0,
        "java_only": c["java_only"],
        "rust_only": c["rust_only"],
        "java_only_same_site_other_alleles": c["java_only_same_site_other_alleles"],
        "rust_only_same_site_other_alleles": c["rust_only_same_site_other_alleles"],
        "field_mismatch": dict(field_mismatch.most_common()),
        "examples": dict(examples),
        "java_only_examples": java_only_ex,
        "rust_only_examples": rust_only_ex,
        "out_of_order_records": dict(OUT_OF_ORDER),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("java")
    ap.add_argument("rust")
    ap.add_argument("--json")
    ap.add_argument("--examples", type=int, default=8)
    ap.add_argument("--ratchet")
    ap.add_argument("--ratchet-key", default="default")
    ap.add_argument("--update-ratchet", action="store_true")
    ap.add_argument(
        "--require-identical",
        action="store_true",
        help="fail unless every record is present on both sides and byte-identical",
    )
    a = ap.parse_args()
    res = compare(a.java, a.rust, a.examples)
    print(
        f"[record-diff] identical {res['identical_records']}/{res['union_records']} "
        f"({100 * res['identity']:.4f}%); java-only {res['java_only']}, rust-only {res['rust_only']}, "
        f"same key but different fields {res['same_key_records'] - res['identical_records']}"
    )
    print(
        f"[record-diff] byte-identical {res['byte_identical_records']}/{res['union_records']} "
        "(QUAL..SAMPLE as written; gated where the ratchet sets min_byte_identical_records)"
    )
    if res["out_of_order_records"]:
        print(f"[record-diff] out-of-order records: {res['out_of_order_records']}")
    for name, n in list(res["field_mismatch"].items())[:20]:
        print(f"[record-diff]   {name:<22} {n:>7}")
        for ex in res["examples"][name]:
            print(f"[record-diff]       {ex['site']}: java={ex['java']} rust={ex['rust']}")
        # The first example's full records (QUAL FILTER INFO FORMAT SAMPLE).
        ex0 = res["examples"][name][0] if res["examples"][name] else None
        if ex0 is not None:
            print(f"[record-diff]         java: {ex0['java_line']}")
            print(f"[record-diff]         rust: {ex0['rust_line']}")
    for label in ("java_only_examples", "rust_only_examples"):
        if res[label]:
            print(f"[record-diff]   {label}: " + ", ".join(res[label]))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)
    rc = 0
    if a.require_identical and (
        res["identical_records"] != res["union_records"]
        or res["byte_identical_records"] != res["union_records"]
    ):
        print("[record-diff] NOT IDENTICAL (--require-identical)", file=sys.stderr)
        rc = 4
    if a.ratchet:
        try:
            ratchet = json.load(open(a.ratchet))
        except FileNotFoundError:
            ratchet = {}
        floor = ratchet.get(a.ratchet_key, {}).get("min_identical_records")
        if floor is not None and res["identical_records"] < floor:
            print(
                f"[record-diff] RATCHET FAILED ({a.ratchet_key}): {res['identical_records']} identical "
                f"< floor {floor}",
                file=sys.stderr,
            )
            rc = 3
        byte_floor = ratchet.get(a.ratchet_key, {}).get("min_byte_identical_records")
        if byte_floor is not None and res["byte_identical_records"] < byte_floor:
            print(
                f"[record-diff] RATCHET FAILED ({a.ratchet_key}): {res['byte_identical_records']} "
                f"byte-identical < floor {byte_floor}",
                file=sys.stderr,
            )
            rc = 3
        if rc == 3:
            pass
        elif a.update_ratchet and (floor is None or res["identical_records"] > floor):
            ratchet[a.ratchet_key] = {
                "min_identical_records": res["identical_records"],
                "union_records": res["union_records"],
            }
            with open(a.ratchet, "w") as fh:
                json.dump(ratchet, fh, indent=1, sort_keys=True)
                fh.write("\n")
            print(f"[record-diff] ratchet {a.ratchet_key} raised to {res['identical_records']}")
    sys.exit(rc)


if __name__ == "__main__":
    main()
