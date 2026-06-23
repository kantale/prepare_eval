#!/usr/bin/env bash
# Step 3: Run nf-core/hlatyping (OptiType) for HLA class I typing.
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <samplesheet.csv> <output_dir>" >&2
  exit 1
fi

SAMPLESHEET="$1"
OUTDIR="$2"

nextflow run nf-core/hlatyping \
  --input "${SAMPLESHEET}" \
  --outdir "${OUTDIR}" \
  -profile docker \
  -resume
