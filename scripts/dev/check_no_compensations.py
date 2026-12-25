#!/usr/bin/env python3
"""CI rule "no compensations": the algorithm must do what GATK does, without Rust-only extra code.

Two ratchets, both may only go down (towards zero):

1. Inventory: rows still listed as active/off-by-default in docs/parity/compensations.md.
2. Markers: occurrences of patterns that identify compensation code in production sources
   (P12 cluster hacks, supplement haplotypes, Java-output shaping, forensic 6R tags, rescues,
   reconcilers). New code must not add any.

usage: check_no_compensations.py [check|update]
  check   fail (exit 1) if any count rose above docs/parity/no_compensations_ratchet.json
  update  lower the recorded counts to the current ones (never raises them)
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
RATCHET = ROOT / "docs/parity/no_compensations_ratchet.json"
INVENTORY = ROOT / "docs/parity/compensations.md"
SOURCES = [ROOT / "gatk-haplotypecaller/src"]

MARKERS = {
    "p12_cluster_hacks": r"\bP12\b|\bp12_|_p12\b",
    "supplement_haplotypes": r"(?i)supplement(?!ary)",  # not the BAM flag
    "java_output_shaping": r"java_vcf|java_format_fixup|JAVA_OUTPUT|java_shape",
    "forensic_tags": r"\b6R\.\d+",
    "rescue_paths": r"(?i)_rescue\b|\brescue_",
    "reconcilers": r"\breconcile_",
}


def inventory_rows():
    text = INVENTORY.read_text()
    count = 0
    section = None
    for line in text.splitlines():
        if line.startswith("## "):
            section = line[3:].strip().lower()
        elif line.startswith("| C") and section and ("active" in section or "off by default" in section):
            count += 1
    return count


def marker_counts():
    pats = {k: re.compile(v) for k, v in MARKERS.items()}
    counts = {k: 0 for k in MARKERS}
    for base in SOURCES:
        for path in base.rglob("*.rs"):
            text = path.read_text(errors="replace")
            for k, p in pats.items():
                counts[k] += len(p.findall(text))
    return counts


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    current = {"inventory_rows": inventory_rows(), "markers": marker_counts()}
    recorded = json.loads(RATCHET.read_text()) if RATCHET.exists() else None
    if recorded is None or mode == "update":
        if recorded is not None:
            current["inventory_rows"] = min(current["inventory_rows"], recorded["inventory_rows"])
            for k, v in current["markers"].items():
                current["markers"][k] = min(v, recorded["markers"].get(k, v))
        RATCHET.write_text(json.dumps(current, indent=1, sort_keys=True) + "\n")
        print(f"[no-compensations] ratchet written: {current}")
        return 0
    failed = []
    if current["inventory_rows"] > recorded["inventory_rows"]:
        failed.append(f"inventory rows {current['inventory_rows']} > {recorded['inventory_rows']}")
    for k, v in current["markers"].items():
        if v > recorded["markers"].get(k, 0):
            failed.append(f"{k}: {v} > {recorded['markers'].get(k, 0)}")
    lowered = [
        f"{k}: {v} < {recorded['markers'][k]}" for k, v in current["markers"].items() if v < recorded["markers"].get(k, 0)
    ]
    print(f"[no-compensations] inventory rows {current['inventory_rows']} (floor {recorded['inventory_rows']})")
    for k, v in current["markers"].items():
        print(f"[no-compensations]   {k:<22} {v:>5} (max {recorded['markers'].get(k, 0)})")
    if lowered or current["inventory_rows"] < recorded["inventory_rows"]:
        print("[no-compensations] counts went down; run `scripts/dev/check_no_compensations.py update` to lock it in")
    if failed:
        print(
            "[no-compensations] FAILED: compensation code grew. Fix divergences at their earliest point "
            "in the algorithm instead of adding Rust-only code:\n  " + "\n  ".join(failed),
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
