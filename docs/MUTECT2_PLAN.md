# Mutect2 in gatk-rs: plan

Block 2 of [ADR 0003](adr/0003-germline-pipeline-scope.md). It is held to the same standard as the germline tools: output byte-identical to pinned GATK 4.4.0.0 on real data, enforced by a ratchet, and every divergence fixed where it first arises, never by compensating code.

## What Mutect2 is, in terms of what we already have

GATK 4.4.0.0, `tools/walkers/mutect` (about 7,000 lines of Java), plus `contamination` (1,300 lines) and `readorientation` (1,800 lines).

`Mutect2Engine.callRegion` follows the same path as `HaplotypeCallerEngine.callRegion` up to the read likelihoods. It calls the same `AssemblyBasedCallerUtils` steps:
- `cleanOverlappingReadPairs`
- `assembleReads`
- `addGivenAlleles`
- the PairHMM `computeReadLikelihoods`
- `realignReadsToTheirBestHaplotype`
- `finalizeRegion`
- `splitReadsBySample`

gatk-rs already has all of these, byte-identical for HaplotypeCaller.

New code:

| Part | Java | Size | Notes |
|---|---|---|---|
| Walker, arguments, read filters, transformer | `Mutect2`, `M2ArgumentCollection`, `Mutect2Engine` (filters, header) | ~1,000 | MQ ≥ 20 and the standard filters, ITR-artifact clipping, tumor/normal sample roles |
| Activity | `Mutect2Engine.isActive`, `PileupQualBuffer`, `logLikelihoodRatio` | ~250 | A Beta-binomial log-odds on pileup qualities, not the HC genotype-likelihood model |
| Genotyping | `SomaticGenotypingEngine.callMutations`, `SomaticLikelihoodsEngine` | ~520 | Dirichlet allele-fraction posteriors by fixed-point iteration, TLOD/NLOD, germline and normal-artifact log odds |
| Reference confidence (`-ERC GVCF`) | `SomaticReferenceConfidenceModel`, `SomaticRefVsAnyResult` | ~150 | Later; most users run VCF mode |
| Annotations | the Mutect2 default annotation groups (`StandardMutectAnnotation`) | — | Partly shared with HC (MQ, rank sums...); new ones: TLOD, POPAF, GERMQ, MBQ, MMQ, MFRL, MPOS, STR/RU/RPA, ... |
| Stats and F1R2 outputs | `MutectStats`, `F1R2CountsCollector` | ~320 | Inputs for FilterMutectCalls and LearnReadOrientationModel |
| FilterMutectCalls | `filtering/*` | ~1,800 | Threshold from a posterior over somatic clusters (`SomaticClusteringModel`, Beta-binomial) |
| GetPileupSummaries, CalculateContamination | `contamination/*` | ~1,300 | |
| LearnReadOrientationModel | `readorientation/*` | ~1,800 | EM over artifact states |

## Numerical foundation (the real risk)

HaplotypeCaller lives mostly in log10 space with `Math.log10`, which gatk-rs ports bit-exactly (HotSpot's x86-64 intrinsic, #237). Mutect2 works in natural-log space and uses:
- `Math.log` and `Math.exp`: HotSpot intrinsics on x86-64, with different results from glibc in the last bit. They need the same kind of bit-exact port as `hotspot_log10`.
- Apache Commons Math 3: `FastMath.exp`, `FastMath.log`, `Gamma.logGamma`, `Gamma.digamma`, `Beta`, the `MathArrays` helpers. These are pure Java (tables plus double arithmetic), so they can be ported exactly and checked against Java with fixture files.
- GATK `MathUtils` and `NaturalLogUtils`: `log10Factorial` (cached table), `fastBernoulliEntropy`, `digamma`, `logSumExp`, `posteriors`, `normalizeFromLogToLinearSpace`.

Each gets a fixture test against the real Java values (a small Java harness prints them, as for `hotspot_log10`), before any Mutect2 code uses it.

## Test data

For parity we need Java's output, not a somatic truth set. We use GIAB BAMs already in the harness (GRCh38 chr20, 35x):
- **Tumor-normal:** tumor = HG002, with 10 % of HG003's reads merged in (read group sample renamed to `tumor`); normal = HG004 (`normal`). Sites where HG002 differs from HG004, and HG003's private variants at about 5 % allele fraction, exercise high- and low-AF somatic calls, normal evidence and germline filtering.
- **Tumor-only:** the same tumor BAM without a normal (the most common clinical mode).
- **Later:** a germline resource (gnomAD AF-only subset for chr20) and a panel of normals. With these resources, the filtering and `isActive` branches that use them are covered too.

A somatic truth set (SEQC2 HCC1395) can follow for hap.py-style accuracy reports. Those reports are informational only; they are not parity gates.

## Milestones

Each milestone is gated against Java on the chr20 slices. Stage dumps are extended where needed, so a divergence shows where it first arises.

| # | Milestone | Gate |
|---|---|---|
| M0 | Harness: `mutect2-equivalence` workflow builds the tumor/normal slices and runs Java Mutect2 (tumor-normal, tumor-only) and gatk-rs | Java outputs produced; record diff wired up (gatk-rs absent at first) |
| M1 | Math foundation: `Math.log` and `Math.exp` HotSpot ports, Commons Math `FastMath`, `Gamma`, digamma; GATK `NaturalLogUtils` | Fixture tests bit-identical to Java |
| M2 | `Mutect2` CLI, read filters and transformer, sample roles; `isActive` | Activity profile identical (stage dump) |
| M3 | Assembly, likelihoods, realignment with Mutect2's arguments (HC engine, shared) | Haplotypes and likelihoods identical (stage dumps) |
| M4 | `SomaticLikelihoodsEngine`, `SomaticGenotypingEngine`, VCF writing and header | VCF byte-identical, tumor-only and tumor-normal, without annotations outside the core set |
| M5 | Mutect2 default annotations | VCF byte-identical with defaults; ratchet rows |
| M6 | Stats and F1R2 outputs | Files identical |
| M7 | GetPileupSummaries, CalculateContamination | Tables identical |
| M8 | LearnReadOrientationModel | Model identical |
| M9 | FilterMutectCalls | Filtered VCF byte-identical; end to end Java vs gatk-rs |
| M10 | `-ERC GVCF`, germline resource, panel of normals | Identical with resources |

## Code layout

A new crate, `gatk-mutect`, depends on `gatk-haplotypecaller` for the shared engine (assembly, PairHMM, region iterator, realignment). ADR 0003 asks for shared code to move into a shared module, not be copied. Where Mutect2 needs a shared step with different arguments, the step takes them as parameters (as in Java's `AssemblyBasedCallerUtils`) instead of getting a second copy.

The math ports live in `gatk-common` (`java_math`), so both crates use the same functions.
