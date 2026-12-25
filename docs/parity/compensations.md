# Rust-only compensations: inventory and removal plan

Goal: gatk-rs does exactly what GATK 4.4 HaplotypeCaller does. Implemented in Rust, but without
components GATK does not have. The components below were added to make observed outputs match
while the real cause sat earlier in the algorithm. They stay in `main` until the main path covers
what each one compensates for, then they are deleted. Every one of them must go.

Method: trace each Java/Rust divergence to its earliest point in the stage ladder
(`divergence-census`, `stage_ladder=true`) and fix it there. While a replacement is being
measured, the compensation is switched off behind a temporary env switch; it is deleted once the
clean line is at least as close to Java on the ladder and on GIAB F1. (The `GATK_RS_PARITY_CLEAN`
switch used for C13–C17 was removed together with them.)


**CI rule "no compensations"** (`scripts/dev/check_no_compensations.py`, PR check): the number of
rows still listed below and the number of compensation markers in `gatk-haplotypecaller/src`
(P12 hacks, supplement haplotypes, Java-output shaping, forensic 6R tags, rescues, reconcilers)
may only go down; `docs/parity/no_compensations_ratchet.json` holds the current maxima. Run
`scripts/dev/check_no_compensations.py update` after a removal to lock the lower counts in.

**Record-level equivalence** (`scripts/parity/vcf_record_diff.py`, GIAB finalize): every field of
every record is compared; the number of identical records per mode/sample may not drop
(`docs/parity/record_identity_ratchet.json`).

## Removed (2026-12-23)

C1–C7 are deleted (#192); C9 and C11 follow (2026-12-23). The main path now matches the clean-line measurement: GATK-exact k-mer loop
(all configured k-mers, expansion only when all returned null, stop at the first result), SeqGraph
`findBestPaths` result returned as is.

| # | Component | GATK equivalent |
|---|---|---|
| C1 | `supplement_p12_cluster_coupled_haplotypes` (+ phantom-indel filter, coupled-event helpers) | none |
| C2 | `merge_rt_kbest_pre_remove_paths` (+ `supplement_haplotypes_from_rt_kbest` alias) | none |
| C3 | RT fallbacks on the SeqGraph path (`rt_assembly_best_variation`, RT graph when SeqGraph has no alt bases) | none |
| C4 | `preserve_untrimmed_indel_haplotypes` (ASM-8) | none |
| C5 | `supplemental_indel_variation_events` | none |
| C6 | P12 position/contig gates and the P12 gVCF band reconcile / hard-coded hom-ref removals | none |
| C7 | k-mer loop shortcuts (early stop, skipped expansion) | `assemble` |
| C9 | `active_region_has_read_variation` kept regions the trimmer found no variation in (strict path; still used by the off-by-default read supplement) | `callRegion`: no variation -> reference model |
| C11 | `prefer_indel_over_colocated_snps` (+ P12 exceptions) dropped SNPs colocated with an indel | `EventMap.addVC(merge)` / `makeBlock` |

Tests that pinned these components (P12 forensic/source-pin tests) were removed with them.

## Removed (2026-12-24)

Replaced by a faithful port of GATK genotyping (`hc_genotyping_engine/gatk_genotyping.rs`, #198),
which is now the only genotyping path. The strict emit filter, the haplotype-diff emit fallback
("p11") and everything that became dead with them were deleted as well.

| # | Component | GATK equivalent |
|---|---|---|
| C13 | Emit-time multi-allelic coalesce with synthetic GLs (`multiallelic_emit`) | `HaplotypeCallerGenotypingEngine` genotypes all alleles at a start position together |
| C14 | Genotyping reshape layers (`SiteReshape`, `sparse_pl_shape` PL templates from Java VCFs, `SitePileupRescue`, L9/L11 finalize policies) and the old biallelic genotyping path | `assignGenotypeLikelihoods` → `calculateGenotypes` |
| C15 | PairHMM skipped haplotypes longer than REF+8 bp | GATK scores every haplotype |
| C17 | Dropped haplotypes longer than REF+40 bp before PairHMM (`prune_spillover_supplement_haplotypes`) | GATK keeps every assembled haplotype |

## Active in the default path, still to replace

| # | Component | Where | What it does | GATK equivalent | Switch |
|---|---|---|---|---|---|
| C8 | Graph size caps (`assembly_graph_too_bushy`, Peak-RSS guards) | `read_threading_assembler.rs` | Skips large graphs (CI memory guard) | none | no (resource guard; counted as a non-null result) |
| C10 | `reconcile_fragmented_dense_cluster_bands` | `run.rs`, `reference_vcf_emit.rs` | Post-walk gVCF reference-block reconcile | none | no (gVCF only; next) |
| C12 | RT-graph assembly path with Rust scoring/early exits (`assemble_from_ref_and_reads_rt_graph`) | `read_threading_assembler.rs` | Only when `use_seq_graph=false` (not the default) | junction-tree mode, different algorithm | no |
| C16 | Supplement haplotypes built from read evidence / P12 cluster pushes (score `SUPPLEMENT_HAPLOTYPE_SCORE`=1000), partly appended after PairHMM | `read_event_discovery/`, `engine.rs` | Adds haplotypes the assembler did not produce | GATK genotypes only assembled haplotypes | genotyping ignores unscored ones; generation still to delete (next) |



## Off by default, still to delete

| Component | Where | Gate |
|---|---|---|
| Read/pileup event supplements (`supplement_assembly_events_from_reads`, `supplement_assembly_snps_from_reads`, `supplement_pileup_events_into_assembly`), `read_event_discovery/*` | `engine.rs`, `read_event_discovery/`, `pileup_detection.rs` | `enable_read_event_supplement` (legacy mode / harness env) |
| `repair_alt_haplotype_alignment_for_event_map` and other `!is_strict_java()` branches | `engine.rs` | non-strict modes |
| `p12_java_format_fixup` (pins Java FORMAT values from a fixture) | `p12_java_format_fixup.rs` | `parity_harness` feature + `P12_L4_JAVA_FORMAT=1` |

## Not yet classified

The remaining P12 references (`read_event_discovery/mod.rs`, `ref_confidence.rs`,
`hc_genotyping_engine/*`, `event_map.rs`) need to be read one by one: comment, test, or behaviour.
Each one found to change behaviour gets a row above.

## Log

| Date | Change | Clean line | Default line |
|---|---|---|---|
| 2026-12-22 | Baseline experiment (C1–C3 off only) | SNP 0.9763 / INDEL 0.8940 | SNP 0.9815 / INDEL 0.9260 |
| 2026-12-23 | Clean line C1–C6 off (GIAB 51253517864, ladder 51253520811) | SNP 0.9763 / INDEL 0.8940; ladder: none 15, haplotypes 10 | unchanged |
| 2026-12-23 | + GATK-exact k-mer loop, C7 off (ladder 51253992124) | ladder: none 21, haplotypes 4 (default line: none 20, haplotypes 5); GIAB 51253995043: SNP 0.9792 / INDEL 0.9247 (Java 0.9801 / 0.9803), Rust HC CPU 444 min vs 617 | SNP 0.9815 / INDEL 0.9260 |
| 2026-12-23 | C1–C7 deleted; clean line becomes the default (GIAB 51294432851, ladder 51294436950) | – | SNP 0.9792 / INDEL 0.9247, ladder none 21 / haplotypes 4 (identical to the clean line) |
| 2026-12-23 | C9 off (ladder 51303287400); C9 + C11 off (ladder 51303423175) | ladders identical to default; GIAB pending | – |
| 2026-12-23 | C9 + C11 off (GIAB 51317181263) | SNP 0.979206 / INDEL 0.924719 | SNP 0.979194 / INDEL 0.924672 → deleted |
| 2026-12-24 | GATK genotyping port + C15/C16/C17 on the clean line (GIAB 51617162729, ladder 51617158615) | SNP 0.980043 / INDEL 0.980308 (INDEL TP/FN/FP identical to Java); ladder: region-calls 2 | SNP 0.979194 / INDEL 0.924672 |
| 2026-12-24 | Clean line becomes the default; C13, C14, C15, C17 and the dead code behind them deleted | – | see PR |
