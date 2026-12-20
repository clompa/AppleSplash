#!/usr/bin/env bash
# Six envelope cases, sequential; numerical or data-audit failure stops the queue.
set -euo pipefail
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$root"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}" OMP_DYNAMIC=FALSE
mkdir -p operator_learning/reports
for index in 014 002 026 012 000 024; do
  id="gaot8s_rm1_pilot_${index}_train"
  /usr/bin/bash scripts/local_batch.sh --no-build "operator_learning/generated/pilot_8s_removal_v1/${id}.json"
  python3 operator_learning/audit_run.py "outputs/$id/records" > "operator_learning/reports/${id}_audit.json"
  python3 operator_learning/activity_report.py "outputs/$id/records" > "operator_learning/reports/${id}_activity.json"
done
