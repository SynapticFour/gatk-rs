#!/usr/bin/env bash
# Downloads every artifact of a workflow run whose name matches a glob, one at a time, into the
# current directory (contents merged, like download-artifact's merge-multiple).
#
#   download_run_artifacts.sh <run_id> '<glob>'      (needs GH_TOKEN and GITHUB_REPOSITORY)
#
# actions/download-artifact fetches a pattern's artifacts in parallel; with the ~230 shard
# artifacts of a genome-wide run that hits GitHub's secondary rate limit. Sequential downloads
# with a back-off on 403/429 stay under it.
set -euo pipefail
run_id="$1"; glob="$2"
repo="${GITHUB_REPOSITORY:?}"
tmp="$(mktemp -d)"
trap 'rm -rf "${tmp}"' EXIT

with_backoff() {
  local attempt
  for attempt in 1 2 3 4 5 6; do
    "$@" && return 0
    [[ "${attempt}" -eq 6 ]] && return 1
    echo "retry ${attempt} after $((attempt * 30)) s: $*" >&2
    sleep $((attempt * 30))
  done
}

with_backoff gh api --paginate "repos/${repo}/actions/runs/${run_id}/artifacts?per_page=100" \
  --jq '.artifacts[] | select(.expired | not) | "\(.id)\t\(.name)"' > "${tmp}/list.tsv"

n=0
while IFS=$'\t' read -r id name; do
  # shellcheck disable=SC2053 # glob match is intended
  [[ "${name}" == ${glob} ]] || continue
  with_backoff gh api "repos/${repo}/actions/artifacts/${id}/zip" > "${tmp}/a.zip"
  unzip -oq "${tmp}/a.zip" -d .
  n=$((n + 1))
done < "${tmp}/list.tsv"
echo "downloaded ${n} artifacts matching ${glob} from run ${run_id}"
[[ "${n}" -gt 0 ]]
