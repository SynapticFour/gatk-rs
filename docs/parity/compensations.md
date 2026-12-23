# Rust-only compensations: inventory and removal plan

Goal: gatk-rs does exactly what GATK 4.4 HaplotypeCaller does. Implemented in Rust, but without
components GATK does not have. The components below were added to make observed outputs match
while the real cause sat earlier in the algorithm. They stay in `main` until the main path covers
what each one compensates for, then they are deleted. Every one of them must go.

Method: run with `GATK_RS_PARITY_CLEAN=1` (workflow input `parity_clean` in `giab-genomewide`
and `divergence-census`). It switches off C1–C7 together (C8 stays, see below). Then trace each Java/Rust divergence to
its earliest point in the stage ladder and fix it there. A compensation is deleted when the
clean line is at least as close to Java as the default line on the ladder and on GIAB F1.

## Active in the default (strict Java) path

| # | Component | Where | What it does | GATK equivalent |
|---|---|---|---|---|
| C1 | `supplement_p12_cluster_coupled_haplotypes` (+ `filter_phantom_cluster_indel_haplotypes`, early stop) | `read_threading_assembler.rs` | Merges read-threading-graph k-best haplotypes (taken *before* `removePathsNotConnectedToRef`) into every region's result | none |
| C2 | `merge_rt_kbest_pre_remove_paths` | `read_threading_assembler.rs` | Same merge inside the SeqGraph path for variation k-mers | none |
| C3 | RT fallbacks: `rt_assembly_best_variation`, RT graph when SeqGraph has no alt bases, P12 score comparison | `read_threading_assembler.rs` (`assemble_from_ref_and_reads_inner`, failure path) | Replaces the SeqGraph result with an RT-graph assembly | none (`generateSeqGraph=true` uses only the SeqGraph) |
| C4 | `preserve_untrimmed_indel_haplotypes` (ASM-8) | `engine.rs` | Re-attaches alt haplotypes that trimming clipped, re-aligns indel CIGARs | none |
| C5 | `supplemental_indel_variation_events` | `event_map.rs` | Adds indel events from an extra Smith-Waterman pass to CIGAR events | none (`EventMap` uses the haplotype CIGAR only) |
| C7 | k-mer loop shortcuts: early stop after the first configured k-mer with alts (`seq_ingest_early_stop`), expansion skipped on production k-mer sets (`seq_skip_expanded_no_variation`, "parent supplement supplies alts"), expansion stopping only at alts, JUST_ASSEMBLED_REFERENCE treated as null | `assemble_from_ref_and_reads_seq_graph` | Changes which k-mer graphs contribute haplotypes | `assemble`: all configured k-mers; expand only if all were null; stop at the first non-null result |
| C8 | Graph size caps (`assembly_graph_too_bushy`, Peak-RSS guards) | `read_threading_assembler.rs` | Skips large graphs (resource guard for CI memory) | none; stays active on the clean line until memory allows, counted as a non-null result |
| C6 | P12 position/contig gates: `overlaps_p12_cluster` (position 92,307,324 on **any** contig), `overlaps_p12_l_gate_interval`, `region_overlaps_p12_cluster`, `is_p12_contig` (all of chr2), `p12_cluster_rcm_band_fragmented`, `remove_cluster_core_excluded_hom_ref` (hard-coded positions) | `read_threading_assembler.rs`, `multiallelic_emit.rs`, `reference_vcf_emit.rs`, `rt_first_configured.rs` | Behaviour tied to one fixture's coordinates | none |

## Off by default, still to delete

| Component | Where | Gate |
|---|---|---|
| Read/pileup event supplements (`supplement_assembly_events_from_reads`, `supplement_assembly_snps_from_reads`, `supplement_pileup_events_into_assembly`), `read_event_discovery/*` | `engine.rs`, `read_event_discovery/`, `pileup_detection.rs` | `enable_read_event_supplement` (legacy mode / harness env) |
| `repair_alt_haplotype_alignment_for_event_map` and other `!is_strict_java()` branches | `engine.rs` | non-strict modes |
| `p12_java_format_fixup` (pins Java FORMAT values from a fixture) | `p12_java_format_fixup.rs` | `parity_harness` feature + `P12_L4_JAVA_FORMAT=1` |

## Not yet classified

The remaining P12 references (`read_event_discovery/mod.rs`, `ref_confidence.rs`,
`hc_genotyping_engine/*`, `event_map.rs`) need to be read one by one: comment, test, or behaviour.
Each one found to change behaviour gets a row above and a `parity_clean()` gate.

## Log

| Date | Change | Clean line | Default line |
|---|---|---|---|
| 2026-12-22 | Baseline experiment (C1–C3 off only) | SNP 0.9763 / INDEL 0.8940 | SNP 0.9815 / INDEL 0.9260 |
| 2026-12-23 | Clean line C1–C6 off (GIAB 51253517864, ladder 51253520811) | SNP 0.9763 / INDEL 0.8940; ladder: none 15, haplotypes 10 | unchanged |
| 2026-12-23 | + GATK-exact k-mer loop, C7 off (ladder 51253992124) | ladder: none 21, haplotypes 4 (default line: none 20, haplotypes 5); GIAB 51253995043: SNP 0.9792 / INDEL 0.9247 (Java 0.9801 / 0.9803), Rust HC CPU 444 min vs 617 | SNP 0.9815 / INDEL 0.9260 |
