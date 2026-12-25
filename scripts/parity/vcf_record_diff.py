#!/usr/bin/env python3
"""Record-level equivalence of two single-sample VCFs (Java GATK vs gatk-rs).

A record is *identical* when CHROM, POS, REF, ALT (in order), QUAL, FILTER, every INFO key/value
and every FORMAT key/value of the sample are equal. Values are compared as written, except that
numbers are compared after parsing (so "1.00" == "1.0"); no tolerance is applied.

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


def read_vcf(path):
    op = gzip.open if path.endswith(".gz") else open
    recs = {}
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos, _id, ref, alt, qual, flt, info = f[:8]
            info_d = {}
            if info not in (".", ""):
                for kv in info.split(";"):
                    k, _, v = kv.partition("=")
                    info_d[k] = v if _ else "<flag>"
            fmt_d = {}
            if len(f) >= 10:
                keys = f[8].split(":")
                vals = f[9].split(":")
                for i, k in enumerate(keys):
                    fmt_d[k] = vals[i] if i < len(vals) else "."
            key = (chrom, int(pos), ref, alt)
            recs[key] = {"QUAL": qual, "FILTER": flt, "INFO": info_d, "FORMAT": fmt_d}
    return recs


def site_key(k):
    return (k[0], k[1])


def compare(java, rust, n_examples):
    field_mismatch = Counter()
    examples = defaultdict(list)
    identical = 0
    both = 0
    for k in sorted(set(java) & set(rust), key=lambda x: (x[0], x[1])):
        both += 1
        j, r = java[k], rust[k]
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
            if kk == "GT" and a and b:
                a, b = a.replace("|", "/"), b.replace("|", "/")
            if norm(a) != norm(b):
                diffs.append(("FORMAT/" + kk, a, b))
        if not diffs:
            identical += 1
        for name, a, b in diffs:
            field_mismatch[name] += 1
            if len(examples[name]) < n_examples:
                examples[name].append({"site": f"{k[0]}:{k[1]} {k[2]}>{k[3]}", "java": a, "rust": b})
    java_only = sorted(set(java) - set(rust), key=lambda x: (x[0], x[1]))
    rust_only = sorted(set(rust) - set(java), key=lambda x: (x[0], x[1]))
    # Missing/extra records that share a site with a record on the other side differ in alleles.
    rust_sites = {site_key(k) for k in rust}
    java_sites = {site_key(k) for k in java}
    allele_diff = sum(1 for k in java_only if site_key(k) in rust_sites)
    union = len(set(java) | set(rust))
    return {
        "java_records": len(java),
        "rust_records": len(rust),
        "union_records": union,
        "same_key_records": both,
        "identical_records": identical,
        "identity": identical / union if union else 1.0,
        "java_only": len(java_only),
        "rust_only": len(rust_only),
        "java_only_same_site_other_alleles": allele_diff,
        "rust_only_same_site_other_alleles": sum(1 for k in rust_only if site_key(k) in java_sites),
        "field_mismatch": dict(field_mismatch.most_common()),
        "examples": dict(examples),
        "java_only_examples": [f"{k[0]}:{k[1]} {k[2]}>{k[3]}" for k in java_only[:n_examples]],
        "rust_only_examples": [f"{k[0]}:{k[1]} {k[2]}>{k[3]}" for k in rust_only[:n_examples]],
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
    a = ap.parse_args()
    res = compare(read_vcf(a.java), read_vcf(a.rust), a.examples)
    print(
        f"[record-diff] identical {res['identical_records']}/{res['union_records']} "
        f"({100 * res['identity']:.4f}%); java-only {res['java_only']}, rust-only {res['rust_only']}, "
        f"same key but different fields {res['same_key_records'] - res['identical_records']}"
    )
    for name, n in list(res["field_mismatch"].items())[:20]:
        print(f"[record-diff]   {name:<22} {n:>7}")
        for ex in res["examples"][name]:
            print(f"[record-diff]       {ex['site']}: java={ex['java']} rust={ex['rust']}")
    for label in ("java_only_examples", "rust_only_examples"):
        if res[label]:
            print(f"[record-diff]   {label}: " + ", ".join(res[label]))
    if a.json:
        with open(a.json, "w") as fh:
            json.dump(res, fh, indent=1)
    rc = 0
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
