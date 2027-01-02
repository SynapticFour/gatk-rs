#!/usr/bin/env bash
# One Cloud Batch task of Phase B (docs/VALIDATION_PLAN.md): Java GATK 4.4.0.0 and gatk-rs
# HaplotypeCaller on the same BAM slice, window by window, on the same VM.
#
# The job mounts the results bucket at ${MNT} (gcsfuse). Inputs under ${RUN}:
#   tasks.tsv                  task index → windows (comma-separated "chr:start-end")
#   gatk-rs-image.tar.gz       `docker save` of the repository Dockerfile image
# and under ${MNT}/ref/: GRCh38_no_alt.fa{,.fai} and .dict.
# Outputs under ${RUN}/out/task_NNNN/: {java,rust}.<window>.g.vcf.gz, timings, cpu.txt, DONE.
#
# Cost cap: every task keeps ${RUN}/ledger/task_NNNN.<attempt>.sec up to date (its elapsed
# seconds, rewritten every 5 minutes, so a preempted VM still counts). Before it starts, a
# task adds up the ledger; when the cost so far plus this task's worst case would pass
# MAX_USD it writes ${RUN}/STOP and exits 0, and so does every task after it.
set -euo pipefail
: "${RUN_ID:?}" "${SAMPLE:?}" "${EMIT:?}" "${MAX_USD:?}" "${USD_PER_VCPU_HOUR:?}" "${VCPUS:?}"
: "${TASK_MAX_HOURS:?}" "${BAM_URL:?}"
MNT="${PHASEB_MNT:-/mnt/disks/phaseb}"
RUN="${MNT}/runs/${RUN_ID}"
idx="${BATCH_TASK_INDEX:?}"
tag="$(printf 'task_%04d' "${idx}")"
out="${RUN}/out/${tag}"
ledger="${RUN}/ledger"
attempt="$(date +%s)"
mkdir -p "${out}" "${ledger}"
# The task's output also goes to the bucket (Batch's own log view does not show it).
exec > >(tee -a "${out}/task.log") 2>&1
echo "[phase-b] ${tag} attempt ${attempt} on $(hostname)"

if [[ -f "${out}/DONE" ]]; then
  echo "[phase-b] ${tag} already done"
  exit 0
fi
if [[ -f "${RUN}/STOP" ]]; then
  echo "[phase-b] ${tag}: run stopped ($(cat "${RUN}/STOP"))"
  exit 0
fi

# Cost so far, from the ledger (seconds of every task attempt that has started).
spent_sec="$( { cat "${ledger}"/*.sec 2>/dev/null || true; } | awk '{s += $1} END {print s + 0}')"
worst_usd="$(awk -v s="${spent_sec}" -v h="${TASK_MAX_HOURS}" -v v="${VCPUS}" -v p="${USD_PER_VCPU_HOUR}" \
  'BEGIN {printf "%.2f", (s / 3600 + h) * v * p}')"
if awk -v w="${worst_usd}" -v m="${MAX_USD}" 'BEGIN {exit !(w > m)}'; then
  echo "cost cap: ${worst_usd} USD worst case after ${tag} > ${MAX_USD}" > "${RUN}/STOP"
  echo "[phase-b] $(cat "${RUN}/STOP")"
  exit 0
fi

start="$(date +%s)"
(
  while sleep 300; do
    echo $(( $(date +%s) - start )) > "${ledger}/${tag}.${attempt}.sec"
  done
) &
heartbeat=$!
finish() {
  kill "${heartbeat}" 2>/dev/null || true
  echo $(( $(date +%s) - start )) > "${ledger}/${tag}.${attempt}.sec"
}
trap finish EXIT
echo 0 > "${ledger}/${tag}.${attempt}.sec"

{
  grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | xargs
  echo "avx512f=$(grep -qw avx512f /proc/cpuinfo && echo yes || echo no) fma=$(grep -qw fma /proc/cpuinfo && echo yes || echo no) nproc=$(nproc)"
} > "${out}/cpu.txt"
cat "${out}/cpu.txt"

need=()
command -v docker >/dev/null || need+=(docker.io)
command -v samtools >/dev/null || need+=(samtools)
if [[ "${#need[@]}" -gt 0 ]]; then
  apt-get update -qq && DEBIAN_FRONTEND=noninteractive apt-get install -y -qq "${need[@]}" >/dev/null
fi

# Per-VM caches (the local disk outlives one task).
W=/var/tmp/phaseb
mkdir -p "${W}/ref"
if [[ ! -f "${W}/ref/GRCh38_no_alt.dict" ]]; then
  cp "${MNT}/ref/GRCh38_no_alt.fa" "${MNT}/ref/GRCh38_no_alt.fa.fai" "${MNT}/ref/GRCh38_no_alt.dict" "${W}/ref/"
fi
if ! docker image inspect "gatk-rs:${RUN_ID}" >/dev/null 2>&1; then
  loaded="$(docker load < "${RUN}/gatk-rs-image.tar.gz" | awk '/Loaded image/ {print $NF}')"
  docker tag "${loaded}" "gatk-rs:${RUN_ID}"
fi
GATK_IMG=us.gcr.io/broad-gatk/gatk:4.4.0.0
docker image inspect "${GATK_IMG}" >/dev/null 2>&1 || docker pull -q "${GATK_IMG}"

T="${W}/${tag}"
rm -rf "${T}"
mkdir -p "${T}"
windows="$(awk -F'\t' -v i="${idx}" '$1 == i {print $2}' "${RUN}/tasks.tsv")"
[[ -n "${windows}" ]] || { echo "[phase-b] no windows for ${tag}" >&2; exit 1; }
IFS=',' read -r -a wins <<< "${windows}"

# One slice for the task's span (first window start to last window end, same contig).
first="${wins[0]}"; last="${wins[${#wins[@]}-1]}"
contig="${first%%:*}"
span="${contig}:${first#*:}"; span="${span%-*}-${last##*-}"
ok=0
for try in 1 2 3 4; do
  url="${BAM_URL}"
  [[ "${try}" -ge 3 ]] && url="http://${url#https://}"
  if samtools view -b -X "${url}" "${url}.bai" "${span}" -o "${T}/reads.bam" \
      && samtools quickcheck "${T}/reads.bam"; then
    ok=1; break
  fi
  rm -f "${T}/reads.bam"
  sleep $(( try * 20 ))
done
[[ "${ok}" -eq 1 ]] || { echo "[phase-b] slicing ${span} failed" >&2; exit 1; }
samtools index "${T}/reads.bam"
echo "[phase-b] ${tag}: ${span}, $(samtools view -c "${T}/reads.bam") reads, ${#wins[@]} windows"

ref="${W}/ref/GRCh38_no_alt.fa"
java_args=(); rust_args=()
if [[ "${EMIT}" == gvcf ]]; then java_args=(-ERC GVCF); rust_args=(--output-mode GVCF); fi
ext=vcf; [[ "${EMIT}" == gvcf ]] && ext=g.vcf
for w in "${wins[@]}"; do
  name="${w//[:-]/_}"
  s0="$(date +%s)"
  docker run --rm -v "${T}:${T}" -v "${W}/ref:${W}/ref" -w "${T}" "${GATK_IMG}" \
    gatk HaplotypeCaller -R "${ref}" -I "${T}/reads.bam" -O "${T}/java.${name}.${ext}" \
    --verbosity ERROR --native-pair-hmm-threads "${VCPUS}" "${java_args[@]}" -L "${w}"
  s1="$(date +%s)"
  docker run --rm --user 0:0 -v "${T}:${T}" -v "${W}/ref:${W}/ref" -w "${T}" -e RAYON_NUM_THREADS="${VCPUS}" \
    --entrypoint /usr/local/bin/gatk-rs "gatk-rs:${RUN_ID}" \
    HaplotypeCaller -R "${ref}" -I "${T}/reads.bam" -O "${T}/rust.${name}.${ext}" "${rust_args[@]}" -L "${w}"
  s2="$(date +%s)"
  printf '%s\t%s\t%s\n' "${w}" $(( s1 - s0 )) $(( s2 - s1 )) >> "${T}/times.tsv"
  for e in java rust; do
    gzip -c "${T}/${e}.${name}.${ext}" > "${out}/${e}.${name}.${ext}.gz"
  done
done
cp "${T}/times.tsv" "${out}/times.tsv"
rm -rf "${T}"
date -u +%FT%TZ > "${out}/DONE"
echo "[phase-b] ${tag} done"
