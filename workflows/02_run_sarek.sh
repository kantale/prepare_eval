#!/usr/bin/env bash
# Step 2: Run nf-core/sarek with DeepVariant and VEP per sample.
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <sample_sheet.csv> <output_dir>" >&2
  exit 1
fi

SAMPLE_SHEET="$1"
OUTDIR="$2"
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

REFERENCE="${REFERENCE:-${ROOT}/reference}"
ANNOTATION_CACHE="${ANNOTATION_CACHE:-${ROOT}/annotation_cache}"
CLINVAR="${ROOT}/annotation/clinvar/clinvar.vcf.gz"
DBNSFP="${ROOT}/annotation/dbNSFP/dbNSFP5.2a_grch38.vcf.gz"
DBNSFP_TBI="${ROOT}/annotation/dbNSFP/dbNSFP5.2a_grch38.vcf.gz.tbi"

nextflow run nf-core/sarek \
  --input "${SAMPLE_SHEET}" \
  --outdir "${OUTDIR}" \
  --igenomes_base "${REFERENCE}" \
  --vep_custom_args "--everything --filter_common --per_gene --total_length --offline --format vcf --custom file=${CLINVAR},short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN" \
  --tools deepvariant,vep \
  --outdir_cache "${ANNOTATION_CACHE}" \
  --vep_cache "${ANNOTATION_CACHE}/vep_cache" \
  --vep_dbnsfp \
  --dbnsfp "${DBNSFP}" \
  --dbnsfp_tbi "${DBNSFP_TBI}" \
  --dbnsfp_fields "rs_dbSNP,HGVSc_VEP,HGVSp_VEP,1000Gp3_EAS_AF,1000Gp3_AMR_AF,LRT_score,GERP++_RS,gnomAD_exomes_AF,AlphaMissense_score,AlphaMissense_rankscore,AlphaMissense_pred,CADD_raw,CADD_raw_rankscore,CADD_phred,DANN_score,DANN_rankscore,clinvar_id,clinvar_clnsig,clinvar_trait,clinvar_review,clinvar_hgvs,clinvar_var_source,clinvar_MedGen_id,clinvar_OMIM_id,clinvar_Orphanet_id" \
  --save_reference \
  --save_mapped \
  --save_output_as_bam \
  --normalize_vcfs \
  -profile docker \
  -resume
