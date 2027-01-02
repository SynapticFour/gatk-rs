#!/usr/bin/env bash
# One-time Google Cloud setup for Phase B of docs/VALIDATION_PLAN.md (run in Cloud Shell by the
# account owner, in the project created for it).
#
#   bash setup_phase_b.sh <project-id> <billing-account-id> <budget-eur>
#
# Creates, idempotently:
# - a results bucket in us-central1 whose objects are deleted after 30 days
# - the service account `phaseb-runner` with only what Cloud Batch jobs need:
#     batch.jobsEditor, batch.agentReporter, logging.logWriter (project),
#     storage.objectAdmin (results bucket only), serviceAccountUser (on itself)
# - Workload Identity Federation for GitHub Actions of SynapticFour/gatk-rs only, so the
#   workflow gets short-lived credentials and no service-account key exists
# - a budget on the project with e-mail alerts at 50 %, 90 % and 100 %, computed on the cost
#   before credits (otherwise the free-trial credit keeps it at 0 until the credit is gone).
#   A budget only alerts; the hard stop is the workflow's max cost and the janitor.
#
# Prints the three repository variables at the end.
set -euo pipefail
P="${1:?project id}"; BILLING="${2:?billing account id}"; EUR="${3:?budget in EUR}"
REPO="SynapticFour/gatk-rs"
gcloud config set project "${P}" >/dev/null
N="$(gcloud projects describe "${P}" --format='value(projectNumber)')"
B="${P}-results"
SA="phaseb-runner@${P}.iam.gserviceaccount.com"

if ! gcloud storage buckets describe "gs://${B}" >/dev/null 2>&1; then
  gcloud storage buckets create "gs://${B}" --location=us-central1 --uniform-bucket-level-access
fi
printf '{"rule":[{"action":{"type":"Delete"},"condition":{"age":30}}]}' > /tmp/phaseb_lifecycle.json
gcloud storage buckets update "gs://${B}" --lifecycle-file=/tmp/phaseb_lifecycle.json >/dev/null

if ! gcloud iam service-accounts describe "${SA}" >/dev/null 2>&1; then
  gcloud iam service-accounts create phaseb-runner --display-name='gatk-rs Phase B runner'
  sleep 15
fi
for role in roles/batch.jobsEditor roles/batch.agentReporter roles/logging.logWriter; do
  gcloud projects add-iam-policy-binding "${P}" --member="serviceAccount:${SA}" --role="${role}" \
    --condition=None --quiet >/dev/null
done
gcloud iam service-accounts add-iam-policy-binding "${SA}" --member="serviceAccount:${SA}" \
  --role=roles/iam.serviceAccountUser --quiet >/dev/null
gcloud storage buckets add-iam-policy-binding "gs://${B}" --member="serviceAccount:${SA}" \
  --role=roles/storage.objectAdmin >/dev/null

if ! gcloud iam workload-identity-pools describe github --location=global >/dev/null 2>&1; then
  gcloud iam workload-identity-pools create github --location=global --display-name='GitHub Actions'
fi
if ! gcloud iam workload-identity-pools providers describe gatk-rs --location=global \
    --workload-identity-pool=github >/dev/null 2>&1; then
  gcloud iam workload-identity-pools providers create-oidc gatk-rs --location=global \
    --workload-identity-pool=github --issuer-uri=https://token.actions.githubusercontent.com \
    --attribute-mapping='google.subject=assertion.sub,attribute.repository=assertion.repository,attribute.ref=assertion.ref' \
    --attribute-condition="assertion.repository=='${REPO}'"
fi
gcloud iam service-accounts add-iam-policy-binding "${SA}" --role=roles/iam.workloadIdentityUser \
  --member="principalSet://iam.googleapis.com/projects/${N}/locations/global/workloadIdentityPools/github/attribute.repository/${REPO}" \
  --quiet >/dev/null

if ! gcloud billing budgets list --billing-account="${BILLING}" --format='value(displayName)' \
    | grep -qx 'gatk-rs Phase B'; then
  gcloud billing budgets create --billing-account="${BILLING}" --display-name='gatk-rs Phase B' \
    --budget-amount="${EUR}EUR" --filter-projects="projects/${P}" \
    --credit-types-treatment=exclude-all-credits \
    --threshold-rule=percent=0.5 --threshold-rule=percent=0.9 --threshold-rule=percent=1.0
fi

echo "PHASEB-SETUP-OK"
echo "GCP_PROJECT=${P}"
echo "GCP_SERVICE_ACCOUNT=${SA}"
echo "GCP_WIF_PROVIDER=projects/${N}/locations/global/workloadIdentityPools/github/providers/gatk-rs"
echo "GCP_BUCKET=${B}"
