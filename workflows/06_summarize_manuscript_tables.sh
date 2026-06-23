#!/usr/bin/env bash
# Step 6: Build manuscript Tables 4, 5, and 6 from per-sample outputs.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="${1:-${ROOT}/config/sample_manifest.json}"

export PYTHONPATH="${ROOT}:${PYTHONPATH:-}"

python "${ROOT}/prepare_eval/summarize_manuscript_tables.py" \
  --manifest "${MANIFEST}" \
  --output-dir "${ROOT}/output/manuscript_tables" \
  --classification-mode gnomad_nfe_observed

echo "Manuscript tables written to ${ROOT}/output/manuscript_tables"
