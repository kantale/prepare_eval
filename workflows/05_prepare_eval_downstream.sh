#!/usr/bin/env bash
# Step 5: Export pharmacogene annotation tables and PREPARE panel report.
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <sample_id> <annotated_vcf.gz>" >&2
  exit 1
fi

SAMPLE_ID="$1"
ANNOTATED_VCF="$2"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="${ROOT}/output/${SAMPLE_ID}"
mkdir -p "${OUT}"

export PYTHONPATH="${ROOT}:${PYTHONPATH:-}"

python "${ROOT}/prepare_eval/extract_prepare_panel_report.py" \
  "${ANNOTATED_VCF}" \
  --snps "${ROOT}/config/prepare_snps.json" \
  -o "${OUT}/${SAMPLE_ID}.prepare_panel.tsv"

python "${ROOT}/prepare_eval/annotate_pharmacogene_variants.py" \
  "${ANNOTATED_VCF}" \
  --panel prepare \
  -o "${OUT}/${SAMPLE_ID}.prepare_genes_nofilter.tsv"

python "${ROOT}/prepare_eval/annotate_pharmacogene_variants.py" \
  "${ANNOTATED_VCF}" \
  --panel pypgx \
  -o "${OUT}/${SAMPLE_ID}.pypgx_genes_nofilter.tsv"

python "${ROOT}/prepare_eval/filter_prepare_snps.py" \
  "${ANNOTATED_VCF}" \
  --snps "${ROOT}/config/prepare_snps.json" \
  -o "${OUT}/${SAMPLE_ID}.prepare_variants.json"

python "${ROOT}/prepare_eval/match_prepare_signatures.py" \
  --samples "${OUT}" \
  --signatures "${ROOT}/data/reference/prepare_translation.json" \
  -o "${OUT}/${SAMPLE_ID}.prepare_signatures.xlsx"

echo "Patrinos PREPARE Evaluation outputs written to ${OUT}"
