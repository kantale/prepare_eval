#!/usr/bin/env bash
# Step 1: Install Nextflow and download Sarek reference/annotation caches.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REFERENCE="${REFERENCE:-${ROOT}/reference}"
ANNOTATION_CACHE="${ANNOTATION_CACHE:-${ROOT}/annotation_cache}"

if ! command -v nextflow >/dev/null 2>&1; then
  curl -s https://get.nextflow.io | bash
  export PATH="${PWD}:${PATH}"
fi

nextflow run nf-core/sarek \
  --outdir "${ROOT}/results_sarek" \
  --outdir_cache "${ANNOTATION_CACHE}" \
  --genome GATK.GRCh38 \
  --tools vep \
  --download_cache \
  --save_reference \
  --build_only_index \
  --input false \
  -profile docker

CLINVAR="${ROOT}/annotation/clinvar"
mkdir -p "${CLINVAR}"
wget -O "${CLINVAR}/clinvar.vcf.gz" \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz
wget -O "${CLINVAR}/clinvar.vcf.gz.tbi" \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi

DBNSFP="${ROOT}/annotation/dbNSFP"
mkdir -p "${DBNSFP}"
wget -O "${DBNSFP}/dbNSFP5.2a_grch38.vcf.gz" \
  "https://download.genos.us/dbnsfp/academic/01f8c3/dbNSFP5.2a_grch38.gz"
wget -O "${DBNSFP}/dbNSFP5.2a_grch38.vcf.gz.tbi" \
  "https://download.genos.us/dbnsfp/academic/01f8c3/dbNSFP5.2a_grch38.gz.tbi"

echo "Reference data ready under ${ROOT}"
