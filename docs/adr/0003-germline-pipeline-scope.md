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
| 1 | Call | `HaplotypeCaller` (VCF and `-ERC GVCF`) | VCF and gVCF byte-identical: HG001 ci-subset (VCF 200,890, gVCF 16,492,049 records), GRCh38 chr20 HG002 VCF (134,060), HG002/HG003/HG004 gVCF (9,226,515 / 9,663,255 / 9,246,818), HG003 WES VCF (31,496). Ratchet on all of them (2027-01-02) |
| 2 | Validation | GRCh38, HG002–HG004 trio, WGS and WES | chr20 WGS trio and WES done on GitHub runners; whole genome ([validation plan](../VALIDATION_PLAN.md) Phase B) still open |
| 3 | Cohort | `CombineGVCFs`, `GenotypeGVCFs` (incl. `--include-non-variant-sites`) on real trio gVCFs | byte-identical on chr20: 21,989,189 combined, 182,923 joint, 2,000,000 all-sites records; gated in `giab-joint` (2027-01-02) |
| 3b | Filter | `VariantFiltration` hard filters | byte-identical on the trio's 182,923 joint records (gated in `giab-joint`, #252) |
| 4 | Recalibrate | `BaseRecalibrator`, `ApplyBQSR` | HG001 chr20 (13.6 M reads): table byte-identical, ApplyBQSR 13,614,787/13,614,787 records, static quantization too; gated in `bqsr-equivalence` (2027-01-02) |
| 5 | Somatic | `Mutect2`, `FilterMutectCalls`, `GetPileupSummaries`, `CalculateContamination`, `LearnReadOrientationModel` | not started; own crate, reuses the HaplotypeCaller engine |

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
