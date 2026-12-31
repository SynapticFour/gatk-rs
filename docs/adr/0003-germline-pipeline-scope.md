# ADR 0003: Germline short-variant pipeline, then Mutect2

- **Status:** Accepted
- **Date:** 2026-12-31
- **Supersedes:** the BQSR and Mutect2 rows of [ADR 0001](0001-scope-boundary.md). The rest of ADR 0001 stands.

## Context

ADR 0001 limited gatk-rs to HaplotypeCaller → CombineGVCFs → GenotypeGVCFs → VariantFiltration and asked users to bring recalibrated BAMs. The reasoning was to finish HaplotypeCaller parity before anything else.

That has happened. HaplotypeCaller VCF output is record-identical to Java GATK 4.4.0.0 on HG001:
- 200890/200890 records on the CI subset
- 128875/128875 records on holdout regions never used during development

Both floors are enforced by `docs/parity/record_identity_ratchet.json`.

Most users run the GATK germline short-variant Best Practices. In that pipeline BQSR is the only GATK step before HaplotypeCaller, so "bring a recalibrated BAM" leaves out the one GATK tool almost every user runs ahead of the caller. Mutect2 shares assembly, PairHMM and much of genotyping with HaplotypeCaller, so most of its engine already exists here.

## Decision

gatk-rs covers the GATK steps of the germline short-variant pipeline. Mutect2 follows as a second block. Every tool is held to the same standard as HaplotypeCaller: record-identical output against pinned GATK 4.4.0.0, enforced by a ratchet, and divergences fixed where they first arise, never by compensating code.

| Order | Stage | Tool | Status |
|---|---|---|---|
| 1 | Call | `HaplotypeCaller` (VCF and `-ERC GVCF`) | VCF identical; gVCF 99.9999 % (2026-12-31) |
| 2 | Validation | GRCh38, HG002–HG004 trio, WGS and WES, whole genome | [validation plan](../VALIDATION_PLAN.md) |
| 3 | Cohort | `CombineGVCFs`, `GenotypeGVCFs` on real trio gVCFs | synthetic gates only so far |
| 4 | Recalibrate | `BaseRecalibrator`, `ApplyBQSR` | new |
| 5 | Somatic | `Mutect2`, `FilterMutectCalls`, `GetPileupSummaries`, `CalculateContamination`, `LearnReadOrientationModel` | new, own crate, reuses the HaplotypeCaller engine |

**Still out of scope:**

| Area | Why |
|---|---|
| `MarkDuplicates` | Picard code rather than GATK engine code. `samtools markdup` and Picard itself are mature, and the duplicate flags they set are what HaplotypeCaller reads. |
| `SelectVariants`, `MergeVcfs` and other file utilities | [ADR 0002](0002-remove-gatk-tools.md): use bcftools. |
| `VariantRecalibrator` / VQSR | It only makes sense on large cohorts, and it depends on a trained Gaussian mixture model with random initialisation. Single samples and small cohorts use hard filters (`VariantFiltration`, already here), as the GATK documentation recommends. To be revisited after Mutect2, with a user who has a large cohort. |
| gCNV, SV, Funcotator | Unchanged from ADR 0001. |

## Consequences

- Each new tool lands behind its own record-identity ratchet. It does not ship before it has one on real data (GIAB BAMs), not only synthetic fixtures.
- The pinned GATK version stays 4.4.0.0 for all tools, so a pipeline mixing gatk-rs and Java steps stays coherent.
- `docs/CLAIM_MATRIX.md` gets a row per tool only when its ratchet is green on `main`.
- Mutect2 gets its own crate. Engine code it shares with HaplotypeCaller moves into a shared module instead of being copied.
