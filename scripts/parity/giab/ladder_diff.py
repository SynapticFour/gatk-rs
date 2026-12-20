#!/usr/bin/env python3
"""Compares two stage dumps line by line, treating numbers that agree to a relative 1e-9 as
equal (Java and Rust print floats differently). Prints the number of differing lines, then
up to --head differing pairs as `< java` / `> rust` lines.

  ladder_diff.py java.tsv rust.tsv [--head 16]
"""
import argparse
import difflib
import math


def same_field(a, b):
    if a == b:
        return True
    try:
        x, y = float(a), float(b)
    except ValueError:
        return False
    if math.isnan(x) and math.isnan(y):
        return True
    return math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-12)


def same_line(a, b):
    fa, fb = a.rstrip("\n").split("\t"), b.rstrip("\n").split("\t")
    return len(fa) == len(fb) and all(same_field(x, y) for x, y in zip(fa, fb))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("java")
    ap.add_argument("rust")
    ap.add_argument("--head", type=int, default=16)
    a = ap.parse_args()
    j = open(a.java, errors="replace").readlines()
    r = open(a.rust, errors="replace").readlines()
    if sorted(j) == sorted(r):
        # Same lines, other order (e.g. reads with the same start): not a difference in content.
        print(0)
        print("(same lines, different order)")
        return
    out, n = [], 0
    for tag, i1, i2, k1, k2 in difflib.SequenceMatcher(None, j, r, autojunk=False).get_opcodes():
        if tag == "equal":
            continue
        js, rs = j[i1:i2], r[k1:k2]
        # Pairwise lines that only differ in float formatting count as equal.
        paired = min(len(js), len(rs))
        for x, y in zip(js[:paired], rs[:paired]):
            if not same_line(x, y):
                n += 2
                out += ["< " + x.rstrip("\n"), "> " + y.rstrip("\n")]
        for x in js[paired:]:
            n += 1
            out.append("< " + x.rstrip("\n"))
        for y in rs[paired:]:
            n += 1
            out.append("> " + y.rstrip("\n"))
    print(n)
    for line in out[: a.head]:
        print(line[:240])


if __name__ == "__main__":
    main()
