#!/usr/bin/env bash
# Walks one fixture through the HaplotypeCaller stages in pipeline order and finds the first
# stage where gatk-rs and Java GATK 4.4 disagree. A mismatch is best fixed where it starts:
# later stages often agree again once an earlier one does.
#
#   stage_ladder.sh <fixture> <fixture_dir> <ref.fa> <interval> <rust_dump_bin>
#
# Runs the same subcommand of hc_full_parity_gate_dump (Rust) and HcFullParityGateDump (Java)
# per stage, writes both outputs and a diff into <fixture_dir>/ladder/, and prints one TSV line:
#   fixture  first_diff  stage=status(java_lines/rust_lines/diff_lines) ...
# status is match, match~ (equal up to float formatting), diff, or error (a dump failed or wrote
# nothing).
set -uo pipefail
fx="$1"; d="$2"; ref="$3"; interval="$4"; rust_dump="$5"; core="${6:-}"
# The PairHMM dumps take the first active region of their interval. Given the fixture's core
# (the divergent cluster), they get the core +-150 bp, so that region is the one compared.
pairhmm_interval="${interval}"
if [[ "${core}" =~ ^([^:]+):([0-9]+)-([0-9]+)$ ]]; then
  pairhmm_interval="${BASH_REMATCH[1]}:$(( BASH_REMATCH[2] > 150 ? BASH_REMATCH[2] - 150 : 1 ))-$(( BASH_REMATCH[3] + 150 ))"
fi
here="$(cd "$(dirname "$0")/.." && pwd)"
java_dump="${here}/run_hc_full_parity_java_dump.sh"
bam="$(cd "$(dirname "${d}/reads.bam")" && pwd)/reads.bam"
out="${d}/ladder"
mkdir -p "${out}"

# Pipeline order: read filters/transforms/downsampling, per-locus pileup depth, per-locus
# ref-vs-any genotype likelihoods, per-locus activity (raw, its HQ soft-clip mean that widens HIGH_QUALITY_SOFT_CLIPS states, then band-pass smoothed), active regions, reads per region, reads after region finalize (clipping/trimming),
# per-read haplotype likelihoods, then the region's called VCF records (genotyping, annotation).
stages=(
  "read-shard-pipeline|bam"
  "locus-pileup|ref bam interval"
  "genotype-likelihoods|ref bam interval"
  "raw-activity|ref bam interval"
  "soft-clip-mean|ref bam interval"
  "smoothed-activity|ref bam interval"
  "assembly-regions|ref bam interval"
  "assembly-region-reads|ref bam interval"
  "assembly-region-finalize-reads|ref bam interval"
  "assembly-region-assembly-stages-finalize|ref bam interval"
  "assembly-region-kmer-probe|ref bam interval"
  "assembly-region-haplotypes|ref bam interval"
  "assembly-region-pairhmm-likelihoods|ref bam interval"
  "region-calls|ref bam interval"
)

first=""
cols=()
for entry in "${stages[@]}"; do
  stage="${entry%%|*}"
  args=()
  for a in ${entry#*|}; do
    case "$a" in
      ref) args+=("${ref}") ;;
      bam) args+=("${bam}") ;;
      interval)
        # Stages that work on the first active region of their interval run at the core.
        if [[ "${stage}" == assembly-region-pairhmm-likelihoods || "${stage}" == assembly-region-kmer-probe \
              || "${stage}" == assembly-region-haplotypes || "${stage}" == assembly-region-assembly-stages-finalize \
              || "${stage}" == region-calls ]]; then
          args+=("${pairhmm_interval}")
        else
          args+=("${interval}")
        fi ;;
    esac
  done
  # The assembly-stages dumps also print one line per dangling-end recovery attempt.
  trace=()
  [[ "${stage}" == assembly-region-assembly-stages-finalize ]] && trace=(env GATK_RS_DANGLING_TRACE=1)
  # Production k-best haplotypes with their path scores (Rust: written while assembling).
  [[ "${stage}" == assembly-region-haplotypes ]] && rm -f "${out}/rust_kbest.txt" \
    && rm -f "${out}/rust_graph.txt" \
    && rm -f "${out}/rust_seqgraph_stages.txt" \
    && trace=(env "GATK_RS_KBEST_DUMP=${out}/rust_kbest.txt" "GATK_RS_GRAPH_DUMP=${out}/rust_graph.txt" \
      "GATK_RS_SEQGRAPH_STAGES=${out}/rust_seqgraph_stages.txt")
  timeout 900 "${trace[@]}" "${rust_dump}" "${stage}" "${args[@]}" > "${out}/rust_${stage}.tsv" 2> "${out}/rust_${stage}.err"
  timeout 900 "${trace[@]}" bash "${java_dump}" "${stage}" "${args[@]}" > "${out}/java_${stage}.tsv" 2> "${out}/java_${stage}.err"
  if [[ "${stage}" == raw-activity && -n "${GATK_RS_HQ_TRACE_POS:-}" ]]; then
    { grep -h '^HQT' "${out}/java_${stage}.err" | sed 's/^/J /'
      grep -h '^HQT' "${out}/rust_${stage}.err" | sed 's/^/R /'; } >&2 || true
  fi
  jn=$(wc -l < "${out}/java_${stage}.tsv"); rn=$(wc -l < "${out}/rust_${stage}.tsv")
  if [[ "${jn}" -eq 0 || "${rn}" -eq 0 ]]; then
    status="error"; dn=0
  elif cmp -s "${out}/java_${stage}.tsv" "${out}/rust_${stage}.tsv"; then
    status="match"; dn=0
  else
    # Numbers equal to a relative 1e-9 count as equal: the two print floats differently.
    # Likelihoods are compared by read and haplotype sequence, not by index.
    if [[ "${stage}" == assembly-region-pairhmm-likelihoods ]]; then
      python3 "${here}/giab/pairhmm_compare.py" "${out}/java_${stage}.tsv" "${out}/rust_${stage}.tsv" --head 12 \
        > "${out}/diff_${stage}.txt"
    else
      python3 "${here}/giab/ladder_diff.py" "${out}/java_${stage}.tsv" "${out}/rust_${stage}.tsv" --head 16 \
        > "${out}/diff_${stage}.txt"
    fi
    dn=$(head -n 1 "${out}/diff_${stage}.txt")
    status="diff"
    [[ "${dn}" == "0" ]] && status="match~"
  fi
  if [[ "${status}" == "diff" ]]; then
    if [[ -z "${first}" ]]; then
      first="${stage}"
      {
        echo "--- ${fx}: first difference at ${stage} (< java, > rust; ${dn} lines differ) ---"
        tail -n +2 "${out}/diff_${stage}.txt"
        grep -h '^dangling_reason' "${out}/rust_${stage}.err" 2>/dev/null | cut -c1-200 | head -n 8
        # Head-merge inputs on both sides, where they differ.
        diff <(grep -hE '^(dangling_detail|seq_struct)' "${out}/java_${stage}.err" 2>/dev/null | sort) \
             <(grep -hE '^(dangling_detail|seq_struct)' "${out}/rust_${stage}.err" 2>/dev/null | sort) | grep '^[<>]' | cut -c1-900 | head -n 40
        # The small graph both sides agree on before simplification (context for seq_struct diffs).
        grep -h $'^seq_struct\tafter_zip_orphans_prune' "${out}/java_${stage}.err" 2>/dev/null | sed 's/^/= /' | cut -c1-300 | head -n 20
        # Rust's first simplify, step by step (GATK has no per-step dump).
        grep -h $'^seq_struct\tsimplify[0-9]' "${out}/rust_${stage}.err" 2>/dev/null | sed 's/^/R /' | cut -c1-300 | head -n 120
      } >&2
    fi
  fi
  if [[ "${status}" == "diff" && "${stage}" == assembly-region-haplotypes ]]; then
    loc="${GATK_RS_DUMP_REGION_START:-}"
    [[ -z "${loc}" && "${pairhmm_interval}" =~ :([0-9]+)- ]] && loc=$(( BASH_REMATCH[1] + 150 ))
    mkdir -p "${out}/java_graph_debug"
    GATK_RS_JAVA_GRAPH_DEBUG_DIR="$(cd "${out}/java_graph_debug" && pwd)" \
    GATK_RS_KBEST_ONLY=1 GATK_RS_JAVA_GRAPH_OUT="$(cd "${out}" && pwd)/java_graph.dot" timeout 900 bash "${java_dump}" seqgraph-kbest-at-loc "${ref}" "${bam}" "${pairhmm_interval}" "${loc}" \
      > "${out}/java_kbest.txt" 2> "${out}/java_kbest.err" || true
    python3 "${here}/giab/kbest_compare.py" "${out}/java_kbest.txt" "${out}/rust_kbest.txt" >&2 || true
    python3 "${here}/giab/seqgraph_compare.py" "${out}/java_graph.dot" "${out}/rust_graph.txt" >&2 || true
    # k=25 seq-graph stages, both sides, one record per line (replayed offline).
    { ls "${out}/java_graph_debug" | sed 's/^/GL /'
      for f in "${out}"/java_graph_debug/*sequenceGraph.25.1.*.dot; do
        [[ -f "${f}" ]] || continue
        echo "GF $(basename "${f}")"
        sed 's/\];\t/];\n\t/g' "${f}" | sed 's/^/GJ /'
      done
      awk '$1=="stage"{p=($2==25)} p' "${out}/rust_seqgraph_stages.txt" 2>/dev/null | sed 's/^/GR /'
    } >&2 || true
    { echo "--- ${fx}: haplotypes that only one side has ---"
      python3 "${here}/giab/hap_diff.py" "${out}/java_${stage}.tsv" "${out}/rust_${stage}.tsv" --max 8 2>&1 | cut -c1-400
      # Region status lines and the per-k assembly probe (Java side; Rust's matched or is
      # shown above), to see where one side's alt haplotypes are lost.
      grep -vE $'^[0-9]+\t' "${out}/java_${stage}.tsv" | sed 's/^/J /' | head -n 8
      grep -vE $'^[0-9]+\t' "${out}/rust_${stage}.tsv" | sed 's/^/R /' | head -n 8
      sed 's/^/P /' "${out}/java_assembly-region-kmer-probe.tsv" 2>/dev/null | cut -c1-240 | head -n 24
      # Rank, score and sequence id on both sides (the sequences are too long for the log).
      python3 - "${out}/java_${stage}.tsv" "${out}/rust_${stage}.tsv" <<'PY'
import hashlib, sys
def load(p):
    rows = []
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 3 and f[0].isdigit():
            rows.append((int(f[0]), f[1], f[2], f[3] if len(f) > 3 else ""))
    return rows
j, r = load(sys.argv[1]), load(sys.argv[2])
jr = {s: k for k, s, _, _ in j}
rr = {s: k for k, s, _, _ in r}
print("S side rank score is_ref id other_rank")
for side, rows, other in (("J", j, rr), ("R", r, jr)):
    for k, s, sc, ref in rows:
        print("S", side, k, sc, ref, hashlib.md5(s.encode()).hexdigest()[:8], other.get(s, "-"))
PY
    } >&2
  fi
  if [[ "${status}" == error ]]; then
    { echo "--- ${fx}: ${stage} dump failed ---"; for e in "${out}/java_${stage}.err" "${out}/rust_${stage}.err"; do echo "${e##*/}:"; { grep -m 3 -E 'Exception|Error|error' "${e}" || tail -n 3 "${e}"; } | cut -c1-240; done; } >&2
  fi
  cols+=("${stage}=${status}(${jn}/${rn}/${dn})")
done
# Region read sets: where the reads that only one side has went on the other side.
if [[ -s "${out}/diff_assembly-region-reads.txt" ]] && [[ "$(head -n 1 "${out}/diff_assembly-region-reads.txt")" != 0 ]]; then
  {
    echo "--- ${fx}: region reads that only one side has, and where the other side put them ---"
    python3 "${here}/giab/region_reads_where.py" "${out}/java_assembly-region-reads.tsv" \
      "${out}/rust_assembly-region-reads.tsv" --regions 2 --reads 6
  } >&2
fi
# Side by side at the first loci where the per-locus stages differ: depth, likelihoods, activity.
for st in locus-pileup genotype-likelihoods raw-activity; do
  [[ -s "${out}/diff_${st}.txt" ]] && [[ "$(head -n 1 "${out}/diff_${st}.txt")" != 0 ]] || continue
  mapfile -t loci < <(tail -n +2 "${out}/diff_${st}.txt" | awk -F'\t' '{print $2}' | awk '!seen[$0]++' | head -n 4)
  {
    echo "--- ${fx}: per-locus stages at the first loci where ${st} differs ---"
    for pos in "${loci[@]}"; do
      for s2 in locus-pileup genotype-likelihoods raw-activity; do
        for side in java rust; do
          awk -F'\t' -v p="${pos}" -v tag="${s2} ${side}" '$2 == p {print tag ": " $0; exit}' \
            "${out}/${side}_${s2}.tsv" | cut -c1-200
        done
      done
    done
  } >&2
  # Which reads make the difference: the pileup's reads at those loci, Java against gatk-rs.
  for pos in "${loci[@]:0:3}"; do
    one="${interval%%:*}:${pos}-${pos}"
    timeout 600 "${rust_dump}" locus-pileup-reads "${ref}" "${bam}" "${one}" > "${out}/rust_reads_${pos}.tsv" 2>/dev/null
    timeout 600 bash "${java_dump}" locus-pileup-reads "${ref}" "${bam}" "${one}" > "${out}/java_reads_${pos}.tsv" 2>/dev/null
    {
      echo "--- ${fx}: pileup reads at ${one} that differ (< java, > rust; qname flag start cigar base qual) ---"
      python3 "${here}/giab/ladder_diff.py" "${out}/java_reads_${pos}.tsv" "${out}/rust_reads_${pos}.tsv" --head 8 \
        | tail -n +2
    } >&2
  done
  break
done
printf '%s\t%s\t%s\n' "${fx}" "${first:-none}" "$(IFS=$'\t'; echo "${cols[*]}")"
