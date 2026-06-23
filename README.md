# Journal Code & Data — Patrinos PREPARE Evaluation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20808836.svg)](https://doi.org/10.5281/zenodo.20808836)

**Publication:** *Comprehensive whole genome sequencing-based pharmacogenomics profiling* (Patrinou et al.)  
**Authors:** Patrinou et al.  
**Repository purpose:** FAIR-compliant code and reference data accompanying the Frontiers manuscript.

This repository contains the minimum source code and reference data required to reproduce the pharmacogenomic analyses described in the paper. It does **not** contain personal genomic data from study participants.

---

## Overview

**Patrinos PREPARE Evaluation** is a two-step analytical pipeline for whole-genome pharmacogenomics:

| Step | Report | Input | Tools |
|------|--------|-------|-------|
| 1 | Variant calling & annotation | FASTQ | [nf-core/sarek](https://nf-co.re/sarek) (DeepVariant + VEP) |
| 2a | Basic PGx report (12 PREPARE genes) | Annotated VCF | `prepare_eval` Python package |
| 2b | Comprehensive PGx report (87 genes) | BAM | [PyPGx](https://github.com/sbslee/pypgx) via Nextflow |
| — | HLA typing | FASTQ | [nf-core/hlatyping](https://nf-co.re/hlatyping) (OptiType) |

---

## Directory structure

```
Journal_Code_Data/
├── README.md                 # This file
├── requirements.txt          # Python dependencies
├── config/                   # Gene panels and PREPARE SNP metadata
├── data/
│   ├── reference/            # Public DPWG translation table and signatures
│   └── example/              # Synthetic demo data (no participant genomes)
├── prepare_eval/             # Patrinos PREPARE Evaluation analysis scripts
└── workflows/                # Nextflow/bash workflow steps
```

---

## FAIR data statement

| Principle | Implementation |
|-----------|----------------|
| **Findable** | Persistent repository linked from the manuscript; descriptive README and structured directories |
| **Accessible** | Open-source code; reference pharmacogenomic panels from PREPARE/DPWG |
| **Interoperable** | Standard formats (VCF, JSON, BED, CSV); GRCh38 coordinates |
| **Reusable** | Documented workflows, version-pinned containers, example data for testing |

### Genomic sequence data (mandatory deposit)

Study whole-genome sequencing reads are classified as mandatory genomic data by Frontiers and must be deposited in a community repository (e.g. [ENA](https://www.ebi.ac.uk/ena) or [SRA](https://www.ncbi.nlm.nih.gov/sra)) before publication. **Those files are not included here.** Contact the corresponding author for accession numbers and access conditions.

This repository provides analysis code and non-personal reference data only.

---

## Requirements

### Software

- [Nextflow](https://www.nextflow.io/) ≥ 22.10
- [Docker](https://www.docker.com/) or [Singularity](https://sylabs.io/)
- Python ≥ 3.10
- [bcftools](https://samtools.github.io/bcftools/) ≥ 1.15 (for PREPARE SNP extraction)
- Java ≥ 11 (for Nextflow)

### Python packages

```bash
pip install -r requirements.txt
```

---

## Quick start (example data)

Run signature matching on synthetic demonstration data:

```bash
cd Journal_Code_Data
pip install -r requirements.txt
export PYTHONPATH=.

python -m prepare_eval.match_prepare_signatures \
  --samples data/example \
  --signatures data/reference/prepare_translation.json \
  -o output/example_signature_matches.xlsx
```

---

## Full pipeline

### 1. Environment setup

Download reference genomes, VEP cache, ClinVar, and dbNSFP:

```bash
bash workflows/01_setup_environment.sh
```

### 2. Variant calling and annotation (per sample)

Create a Sarek samplesheet (`patient,sample,lane,fastq_1,fastq_2`) and run:

```bash
bash workflows/02_run_sarek.sh sample_sheet.csv results_sarek
```

### 3. PyPGx comprehensive report (per sample)

Requires PyPGx nf-core modules and resource bundle. Run from the directory containing the modules:

```bash
nextflow run workflows/03_run_pypgx.nf \
  -c workflows/pypgx.config \
  --input_bam results_sarek/preprocessing/recalibrated/SAMPLE/SAMPLE.recal.bam \
  --input_bai results_sarek/preprocessing/recalibrated/SAMPLE/SAMPLE.recal.bam.bai \
  --sample_id SAMPLE \
  --reference_fasta reference/Homo_sapiens/GATK/GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta \
  --resource_bundle /path/to/pypgx-bundle \
  --control_gene VDR \
  --outdir results_pypgx
```

Extract diplotype tables:

```bash
python -m prepare_eval.extract_pypgx_results \
  --results-dir results_pypgx/pypgx/SAMPLE/ \
  -o output/SAMPLE_pypgx.csv
```

### 4. HLA typing

```bash
bash workflows/04_run_hlatyping.sh hlatyping_samplesheet.csv results_hla
```

### 5. Downstream analysis and manuscript tables

Run per-sample exports from the **full annotated VCF** (not the PREPARE-only subset):

```bash
bash workflows/05_prepare_eval_downstream.sh SAMPLE \
  results_sarek/annotation/deepvariant/SAMPLE/SAMPLE.deepvariant_VEP.ann.vcf.gz
```

This creates, for each sample:

| Output | Used for |
|--------|----------|
| `SAMPLE.prepare_panel.tsv` | Table 4 clinically actionable PREPARE variants |
| `SAMPLE.prepare_genes_nofilter.tsv` | Tables 4–5 (12-gene panel) |
| `SAMPLE.pypgx_genes_nofilter.tsv` | Tables 4 & 6 (87-gene panel) |
| `SAMPLE.prepare_signatures.xlsx` | PREPARE phenotype matching |

Edit `config/sample_manifest.json` with your sample IDs and publication labels
(e.g. `M/55`, `F/54`, `F/22`), then build Tables 4–6:

```bash
bash workflows/06_summarize_manuscript_tables.sh
```

Outputs are written to `output/manuscript_tables/`:

- `table4_summary.csv` / `.md` — variant counts (basic vs comprehensive)
- `table5_prepare_by_position.csv` — PREPARE panel by genomic position
- `table6_pypgx_by_position.csv` — PyPGx panel by genomic position

Published reference values from *Patrinou et al.* are in
`data/reference/manuscript_table4_reference.csv` for validation.

#### Rare vs novel classification

Manuscript **Tables 4–6** use the `gnomad_nfe_observed` rule (default):

- **Rare:** `gnomADg_NFE_AF` is present in the dbNSFP annotation
- **Novel:** `gnomADg_NFE_AF` is absent

This matches the gene-variant annotation tables used during manuscript preparation.
The Methods section additionally describes a MAF \< 1% threshold; to apply that
definition instead, pass `--classification-mode maf_below_threshold` to
`summarize_manuscript_tables.py`.

---

## Python modules (`prepare_eval`)

| Module | Description |
|--------|-------------|
| `prepare_eval.vcf_parser` | Parse VEP-annotated VCF to JSON |
| `prepare_eval.filter_prepare_snps` | Extract PREPARE panel variants |
| `prepare_eval.extract_prepare_panel_report` | PREPARE 50-SNP panel TSV (Table 4 actionable count) |
| `prepare_eval.annotate_pharmacogene_variants` | Export pharmacogene annotation tables from VCF |
| `prepare_eval.match_prepare_signatures` | Match genotypes to DPWG/PREPARE phenotypes |
| `prepare_eval.filter_rare_variants` | Filter VCF to rare/novel pharmacogene JSON |
| `prepare_eval.rare_novel_variants` | Build rare/novel variant Excel tables |
| `prepare_eval.summarize_manuscript_tables` | Generate manuscript Tables 4, 5, and 6 |
| `prepare_eval.extract_pypgx_results` | Parse PyPGx Nextflow output |
| `prepare_eval.build_translation_json` | Regenerate signature JSON from DPWG table |
| `prepare_eval.extract_snp_positions` | Resolve rsID coordinates via Ensembl API |

---

## Reference data included

| File | Description | Source |
|------|-------------|--------|
| `config/prepare_snps.json` | 50 PREPARE tag SNPs with allele metadata | PREPARE / U-PGx supplementary tables |
| `config/prepare_genes.json` | 12 pharmacogenes (basic report) | PREPARE study |
| `config/pypgx_genes.json` | 87 pharmacogenes (comprehensive report) | PyPGx gene list |
| `config/prepare_snps_pos.bed` | GRCh38 coordinates for PREPARE SNPs | Ensembl / dbSNP |
| `data/reference/prepare_translation.json` | Genotype-to-phenotype signatures | DPWG translation table |
| `data/reference/2020-08-13_variant_result_genotype_translation.xls` | Original DPWG translation spreadsheet | Dutch Pharmacogenomics Working Group |

---

## Data not included (privacy)

The following are intentionally excluded:

- Raw FASTQ, BAM, and per-participant VCF files
- Per-participant genotype calls and PGx reports
- Sample identifiers linked to individuals

---

## Citation

If you use this code, please cite Patrinou et al. (*Frontiers in Pharmacology*) and acknowledge the underlying tools: nf-core/sarek, DeepVariant, Ensembl VEP, PyPGx, and the PREPARE/U-PGx consortium resources.

---

## License

Copyright 2026 George Patrinos.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

Code in this repository is provided for reproducibility of the published study. Third-party tools (Sarek, PyPGx, etc.) are subject to their own licenses.


---

## Contact

Corresponding author: George P. Patrinos — `gpatrinos@upatras.gr`
