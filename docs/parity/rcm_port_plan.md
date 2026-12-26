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
