# C19: faithful gVCF port (ReferenceConfidenceModel + GVCF genotyping + block combiner)

Goal: replace `ref_confidence.rs` / `reference_vcf_emit.rs` P12 shaping and the `compatibility/`
quarantine with a line-by-line port of GATK 4.4. Measured with `giab-genomewide.yml emit=gvcf`
(record-level diff, ratchet key `ci-subset-HG001-gvcf`).

Java sources (GATK 4.4.0.0, `tools/walkers/haplotypecaller/` unless noted):

| Piece | Java | Notes |
|---|---|---|
| Per-region driver | `ReferenceConfidenceModel.calculateRefConfidence` | one record per position of `activeRegion.getSpan()`; variant call if a call starts there, else a ref-model site |
| Pileups | `AssemblyBasedCallerUtils.getPileupsOverReference` | from `readLikelihoods` evidence (realigned reads) over the span |
| Ref-model site | `makeReferenceConfidenceVariantContext` | alleles `[ref, <NON_REF>]`, GT hom-ref, AD, DP, PL, GQ |
| Ref vs any | `calcGenotypeLikelihoodsOfRefVsAny` + `applyPileupElementRefVsNonRefLikelihoodAndCount` | skip `qual <= 6` (non-deletion); deletion qual `REF_MODEL_DELETION_QUAL = 30`; without `useSoftClippedBases` skip reads whose *original* soft span misses the locus (`ORIGINAL_SOFTCLIP_START/END` tags set at finalize); `isAltAfterAssembly` (realigned) / `isAltBeforeAssembly` (no-variation); GL[i] -= readCount*log10(ploidy) |
| Capping | `RefVsAnyResult.getGenotypeLikelihoodsCappedByHomRefLikelihood` | |
| Indel informativeness | `doIndelRefConfCalc`, `calcNReadsWithNoPlausibleIndelsReads`, `readHasNoPlausibleIdealsOfSize` (+ `calculateBaselineMMQualities`, `traverseEndOfReadForIndelMismatches`), `getCigarModifiedOffset` | max indel size `indelInformativeDepthIndelSize` (10), cap `MAX_N_INDEL_INFORMATIVE_READS = 40`, per-read BitSet cache |
| Indel PLs | `getIndelPLs` / `initializeIndelPLCache` | |
| Final PLs | `getGLwithWorstGQ(indelGLs, snpGLs)` (returns gl1 if GQ(gl1) > GQ(gl2), else gl2 — port literally) |
| GQ | `GATKVariantContextUtils.calculateGQFromPLs` | |
| Inactive regions | `HaplotypeCallerEngine.referenceModelForNoVariation` | finalize (if needed), `filterNonPassingReads`, ref haplotype over padded span, `createDummyStratifiedReadMap`, `calculateRefConfidence(..., readsWereRealigned=false)` |
| GVCF genotyping | `HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods` with `emitReferenceConfidence` | `addNonRefSymbolicAllele`; `AlleleLikelihoods.addNonReferenceAllele` → `updateNonRefAlleleLikelihoods` (median of non-best concrete allele likelihoods; NaN when none, unless >1 concrete allele → best) ; `standardConfidenceForCalling = -0.0` |
| Annotations in GVCF | `prepareReadAlleleLikelihoodsForAnnotation(..., emitReferenceConfidence)` adds NON_REF too | |
| Blocks | `utils/variant/writers/GVCFWriter`, `GVCFBlockCombiner`, `HomRefBlock` | GQ bands (`--gvcf-gq-bands` default), MIN_DP, MIN PL per band, END |
| Shared RNG | VCF path done (`rng_interleave`); gVCF path still eager downsampling | move gVCF onto `for_each_assembly_region_interleaved` |

Order of work:
1. Ref-vs-any + capping + indel informativeness + final PLs (pure functions, unit tests from Java semantics).
2. Pileups over reference from realigned evidence; per-position records for active regions.
3. No-variation model for inactive regions.
4. GVCF genotyping with `<NON_REF>`.
5. Block combiner; writer.
6. Delete `compatibility/`, the P12 shaping in `ref_confidence.rs` / `reference_vcf_emit.rs`; C19 row → removed.
7. gVCF on the shared-RNG traversal.

## Status (2026-12-26)

All seven steps are done on `parity/c19-rcm`:

- `reference_confidence_model.rs`: ref-vs-any, capping, indel informativeness, final PLs, GQ,
  pileups over reference (Java `ReadCoordinateComparator` order), `calculateRefConfidence`,
  `GVCFBlockCombiner` / `HomRefBlock`.
- `gatk_genotyping.rs` (`emit_reference_confidence`): `<NON_REF>` column by the median rule,
  `forceKeepAllele`, threshold `-0.0`, `calledHaplotypes` from the untrimmed call, physical
  phasing (`phaseCalls`: PGT/PID/PS, GT reversed per `phaseVC`).
- `region_vcf_emit.rs`: GVCF annotation set (`filterReferenceConfidenceAnnotations`, raw
  `RAW_MQandDP`, SB), no-call genotypes `./.` without GQ.
- `gvcf_pipeline.rs`: the `callRegion` branches (`referenceModelForNoVariation` with and without
  finalize; flanks + core + flanks when calls exist), streamed through the combiner (GVCF) or
  written per site (BP_RESOLUTION), on the shared-RNG interleaved traversal (no QD draws in
  GVCF mode).
- The writer caps GQ at 99 like htsjdk's `GQAccessor`.
- Old path deleted (C19 removed; compensation inventory 0 rows).

Measurements (`giab-genomewide.yml emit=gvcf`, HG001 ci-subset):

| Run | State | Identical records |
|---|---|---|
| 51922818980 | old P12 path | 0 / 23,071,413 |
| 51931287480 | RCM port, before phasing and the GQ write cap | 15,823,107 / 16,493,760 (95.93 %); 621,771 GQ (cap), 44,600 PGT/PID/PS (phasing) |
| 51943505788 | + GQ write cap, phasing | 16,487,647 / 16,493,760 (**99.963 %**); java-only 1,200, rust-only 1,711, field diffs 3,202 |
| 51986253088 | + Java multi-interval BAM query (no dedupe) | 16,488,397 / 16,493,595 (**99.968 %**); java-only 1,087, rust-only 1,546, field diffs 2,565 |
| 52117829909 | + SeqGraph k-best tie-break by path bases (GATK comparator) | 16,488,440 / 16,493,591 (**99.969 %**); java-only 1,079, rust-only 1,542, field diffs 2,530 |
| 52149792346 | + SeqGraph k-best without resource policy/caps | 16,488,726 / 16,493,540 (**99.971 %**); java-only 1,003, rust-only 1,491, field diffs 2,320 |
| 52274473168 | + read-threading non-unique k-mers as GATK (whole read, scan from 0) | 16,490,260 / 16,492,659 (**99.985 %**); java-only 170, rust-only 610, field diffs 1,619 |

VCF on the same branch (51944790773, + finalizeRegion `ReadCoordinateComparator` order):
197,751 / 200,971 (98.398 %, was 98.35 %); java-only 114 (was 144), rust-only 81 (was 86);
Rust SNP FP 4,155 = Java.

