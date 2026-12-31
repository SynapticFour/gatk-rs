#!/usr/bin/env bash
# GIAB v4.2.1 GRCh38 truth VCFs/BEDs for HG001-HG004, plus the GRCh38 stratification BEDs that
# the GRCh37 run uses. Same layout as fetch_giab_truthsets.sh: <sample>_GRCh38_1_22_v4.2.1_benchmark.{vcf.gz,bed}.
#
# Env: GIAB_TRUTH_ROOT (parity/giab/truth), GIAB_STRAT_ROOT (parity/giab/stratifications/GRCh38),
#      GIAB_SAMPLES (comma list, default HG002,HG003,HG004), GIAB_FORCE=1 to re-download.
set -euo pipefail

repo_root="$(cd "$(dirname "$0")/../../.." && pwd)"
truth_root="${GIAB_TRUTH_ROOT:-${repo_root}/parity/giab/truth}"
strat_root="${GIAB_STRAT_ROOT_GRCH38:-${repo_root}/parity/giab/stratifications/GRCh38}"
release="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release"
strat_base="${release}/genome-stratifications/v3.3/GRCh38@all"
force="${GIAB_FORCE:-0}"
mkdir -p "${truth_root}" "${strat_root}"

download() {
  local url="$1" dest="$2"
  if [[ -f "${dest}" && "${force}" != "1" ]]; then
    echo "[giab-fetch] reuse $(basename "${dest}")"
    return 0
  fi
  echo "[giab-fetch] GET ${url}"
  curl -fL --retry 3 --retry-delay 2 -o "${dest}.partial" "${url}" || { rm -f "${dest}.partial"; return 1; }
  mv -f "${dest}.partial" "${dest}"
}

sample_dir() {
  case "$1" in
    HG001) echo "NA12878_HG001" ;;
    HG002) echo "AshkenazimTrio/HG002_NA24385_son" ;;
    HG003) echo "AshkenazimTrio/HG003_NA24149_father" ;;
    HG004) echo "AshkenazimTrio/HG004_NA24143_mother" ;;
    *) echo "[giab-fetch] no GRCh38 truth wired for $1" >&2; return 1 ;;
  esac
}

IFS=',' read -r -a samples <<< "${GIAB_SAMPLES:-HG002,HG003,HG004}"
for s in "${samples[@]}"; do
  s="$(echo "${s}" | tr -d '[:space:]')"
  [[ -z "${s}" ]] && continue
  dir="${release}/$(sample_dir "${s}")/NISTv4.2.1/GRCh38"
  stem="${s}_GRCh38_1_22_v4.2.1_benchmark"
  download "${dir}/${stem}.vcf.gz" "${truth_root}/${stem}.vcf.gz"
  download "${dir}/${stem}.vcf.gz.tbi" "${truth_root}/${stem}.vcf.gz.tbi" || true
  # The trio publishes *_noinconsistent.bed; HG001 publishes the plain name.
  download "${dir}/${stem}_noinconsistent.bed" "${truth_root}/${stem}.bed" \
    || download "${dir}/${stem}.bed" "${truth_root}/${stem}.bed"
done

for rel in \
  "LowComplexity/GRCh38_AllTandemRepeatsandHomopolymers_slop5.bed.gz" \
  "SegmentalDuplications/GRCh38_segdups.bed.gz" \
  "Union/GRCh38_alldifficultregions.bed.gz" \
  "Union/GRCh38_notinalldifficultregions.bed.gz" \
  "OtherDifficult/GRCh38_MHC.bed.gz"
do
  download "${strat_base}/${rel}" "${strat_root}/$(basename "${rel}")"
done
echo "[giab-fetch] GRCh38 done"
