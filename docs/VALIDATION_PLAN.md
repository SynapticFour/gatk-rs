# Validation plan: from HG001 subsets to public benchmarks

Today's evidence covers one sample (HG001), one reference (GRCh37), and parts of the genome:
- HaplotypeCaller VCF: 200890/200890 records on the CI subset (full chr20, full chr21, and one 50 kb probe on each other autosome), and 128875/128875 on the holdout regions.
- gVCF: 99.9999 %.

This plan widens that to the data and benchmarks that reviewers expect. Each step measures two things:

1. **Equivalence:** record-by-record diff against Java GATK 4.4.0.0 on the same shard and the same machine (`scripts/parity/vcf_record_diff.py`). The target is 100 % identical, enforced by `docs/parity/record_identity_ratchet.json`.
2. **Accuracy:** hap.py against the GIAB truth sets with the GA4GH stratifications: precision, recall and F1 for SNPs and indels, overall and per stratum. If step 1 holds, gatk-rs and Java score the same. Reporting both shows that.

## Data

All inputs are public. The GRCh38 BAMs come from the precisionFDA Truth Challenge V2 reads (Illumina NovaSeq, PCR-free, 35x), aligned and deduplicated by the DeepVariant team. They are hosted on Google Cloud Storage, so they can be read from Google Cloud without egress cost.

| Sample | Reference | Data | Source |
|---|---|---|---|
| HG001 | GRCh37 (hs37d5) | WGS 30x | GIAB FTP (already used) |
| HG002, HG003, HG004 | GRCh38 no-alt | WGS 35x, chr20 and whole genome | `storage.googleapis.com/deepvariant/case-study-testdata/` |
| HG003 | GRCh38 no-alt | WES 100x, IDT capture | `storage.googleapis.com/deepvariant/exome-case-study-testdata/` |

Truth sets:
- GIAB v4.2.1 for all samples
- HG002 v5.0q (T2T-HG002 based, harder regions)
- CMRG (challenging medically relevant genes)
- GA4GH/GIAB stratifications v3.x for GRCh38

## Phase A: free, on GitHub-hosted runners

These fit the existing `giab-genomewide.yml` sharding.

| Step | What | Gate |
|---|---|---|
| A1 | GRCh38 support in `lib_giab.sh`: reference download, contig names, stratifications | dry run |
| A2 | HG002, HG003, HG004 chr20, VCF and gVCF | record identity 100 %, new ratchet rows |
| A3 | HG003 WES on the capture targets, VCF and gVCF | record identity 100 % |
| A4 | Trio chr20: gVCFs → CombineGVCFs → GenotypeGVCFs, Java vs gatk-rs at each step | record identity 100 % |
| A5 | hap.py for A2–A4 against v4.2.1 and CMRG; for HG002 also against v5.0q | report only |

## Phase B: whole genome, on Google Cloud (paid, starts only after approval)

The pattern is the same as the sct Vultr benchmarks:
- a `workflow_dispatch` workflow with `dry-run` as the default
- a `max_usd` stop computed before anything is created
- spot VMs that are always deleted at the end, plus a janitor workflow as a safety net

The workflow uses Cloud Batch with spot VMs. Each task runs one shard for both engines on the same VM, so CPU features (AVX-512 versus AVX2, which selects the GKL PairHMM kernel) are identical for Java and gatk-rs.

| Step | What |
|---|---|
| B1 | HG002 whole genome GRCh38, VCF and gVCF |
| B2 | HG003 and HG004 whole genome, gVCF; trio joint genotyping |
| B3 | HG001 whole genome GRCh37, VCF (closes the gap between ci-subset and genome) |
| B4 | One shard set on an AVX2-only machine type, to cover the second PairHMM kernel |

### Cost estimate

Measured: the HG001 gVCF CI-subset run (52984026498) took 8.8 job-hours for Java and 8.0 for gatk-rs on 4-vCPU runners. That run covers about 3.8 % of the genome. The job-hours include per-shard setup and BAM slicing over the network.

Scaled to a whole genome, that is about 450 job-hours or 1800 vCPU-hours per sample and mode, both engines together.

Spot prices in us-central1 (December 2026):
- C3D (AMD Genoa, AVX-512): about 0.0045 USD per vCPU-hour
- N2D: about 0.0057 USD per vCPU-hour
- memory: about 0.0006 to 0.0008 USD per GiB-hour

With 4 GiB per vCPU that is roughly 0.007 to 0.009 USD per vCPU-hour.

| Item | Estimate |
|---|---|
| One sample, one mode, whole genome, Java + gatk-rs | 8 to 20 USD |
| B1–B4 together (about 6 sample-modes plus joint genotyping) | 50 to 120 USD |
| Storage and logs | under 5 USD |

The upper end assumes GitHub-runner overhead. With the BAM in the same region and no per-shard setup, the real figure should be nearer the lower end. The workflow's `max_usd` default would be 120. A dry run prints the computed bound before anything is created.

### Setup needed once (by the account owner)

1. A Google Cloud project with billing and a budget alert, for example 150 USD.
2. Workload Identity Federation for `SynapticFour/gatk-rs`, so GitHub Actions gets short-lived credentials and no service-account key is stored. The roles are limited to Batch job creation, Compute spot instances and one results bucket.
3. Repository variables `GCP_PROJECT`, `GCP_WIF_PROVIDER`, `GCP_SERVICE_ACCOUNT`. These are not secrets.

## What gets published

Per step:
- a dated report in `docs/RESULTS/` with the identity counts and hap.py tables
- the run id
- a new `CLAIM_MATRIX.md` row once the ratchet is green on `main`

Nothing is claimed for a sample, reference or mode that has not been run.
