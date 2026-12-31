#!/usr/bin/env python3
"""Compare the base qualities of two BAMs written by ApplyBQSR (Java GATK vs gatk-rs), record by
record. Input: `samtools view` text of both (same order). Prints counts and the first
differences; exit 1 when any record differs."""
import sys


def main() -> int:
    java, rust = sys.argv[1], sys.argv[2]
    n = same = 0
    shown = 0
    bases_diff = 0
    with open(java) as fj, open(rust) as fr:
        for lj, lr in zip(fj, fr):
            n += 1
            j, r = lj.rstrip("\n").split("\t"), lr.rstrip("\n").split("\t")
            if j[:11] == r[:11] and sorted(j[11:]) == sorted(r[11:]):
                same += 1
                continue
            if j[10] != r[10]:
                bases_diff += sum(a != b for a, b in zip(j[10], r[10]))
            if shown < 10:
                shown += 1
                print(f"[bqsr-bam] {j[0]} {j[2]}:{j[3]} flag={j[1]}")
                for i, (a, b) in enumerate(zip(j[:11], r[:11])):
                    if a != b:
                        print(f"  col{i + 1}: java={a[:160]}\n          rust={b[:160]}")
                if sorted(j[11:]) != sorted(r[11:]):
                    print(f"  tags: java={sorted(j[11:])} rust={sorted(r[11:])}")
        extra_j = sum(1 for _ in fj)
        extra_r = sum(1 for _ in fr)
    print(f"[bqsr-bam] identical records {same}/{n}; differing quality characters {bases_diff}; "
          f"extra java {extra_j}, extra rust {extra_r}")
    return 0 if same == n and extra_j == 0 and extra_r == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
