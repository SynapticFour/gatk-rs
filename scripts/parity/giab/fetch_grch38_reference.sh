#!/usr/bin/env bash
# Fetch the GRCh38 no-alt analysis set (the reference the public GIAB/DeepVariant GRCh38 BAMs
# were aligned to) and build .fai and .dict next to it.
#
# Source: NCBI GCA_000001405.15 seqs_for_alignment_pipelines.ucsc_ids, checked against the
# md5checksums.txt NCBI publishes in the same directory.
#
# Output: parity/realworld/assets/GRCh38_no_alt.fa{,.fai} and GRCh38_no_alt.dict
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
data_dir="${GIAB_REF_DATA_DIR:-${repo_root}/parity/realworld/assets}"
mkdir -p "${data_dir}"

base="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids"
name="GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
ref_fa="${data_dir}/GRCh38_no_alt.fa"
ref_dict="${data_dir}/GRCh38_no_alt.dict"

if [[ -f "${ref_fa}" && -f "${ref_fa}.fai" && -f "${ref_dict}" ]]; then
  echo "[grch38-ref] already present: ${ref_fa}"
  exit 0
fi

download() {
  local url="$1" out="$2"
  echo "[grch38-ref] GET ${url}"
  curl -fL --retry 5 --retry-delay 5 --connect-timeout 30 -o "${out}.partial" "${url}"
  mv "${out}.partial" "${out}"
}

tmp="${data_dir}/.grch38-download"
mkdir -p "${tmp}"
download "${base}/md5checksums.txt" "${tmp}/md5checksums.txt"
download "${base}/${name}" "${tmp}/${name}"

want="$(awk -v n="${name}" '{f=$2; sub(/^\.\//, "", f)} f == n {print $1}' "${tmp}/md5checksums.txt")"
have="$(md5sum "${tmp}/${name}" | cut -d' ' -f1)"
if [[ -z "${want}" || "${want}" != "${have}" ]]; then
  echo "[grch38-ref] md5 mismatch for ${name}: want '${want}' have '${have}'" >&2
  exit 1
fi
echo "[grch38-ref] md5 ok (${have})"

gzip -dc "${tmp}/${name}" > "${ref_fa}.partial"
mv "${ref_fa}.partial" "${ref_fa}"
rm -rf "${tmp}"
samtools faidx "${ref_fa}"
samtools dict -a GRCh38 -s "Homo sapiens" -o "${ref_dict}" "${ref_fa}"
echo "[grch38-ref] contigs: $(wc -l < "${ref_fa}.fai" | tr -d ' ')"
ls -lh "${ref_fa}" "${ref_fa}.fai" "${ref_dict}"
