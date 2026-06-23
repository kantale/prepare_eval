# Workflow scripts

Shell and Nextflow scripts for the Patrinos PREPARE Evaluation pipeline described in the manuscript.

| Script | Step | Description |
|--------|------|-------------|
| `01_setup_environment.sh` | 0 | Install caches, ClinVar, dbNSFP |
| `02_run_sarek.sh` | 1 | DeepVariant + VEP per sample |
| `03_run_pypgx.nf` | 2b | PyPGx diplotype calling (87 genes) |
| `pypgx.config` | — | PyPGx container configuration |
| `04_run_hlatyping.sh` | — | OptiType HLA class I typing |
| `05_prepare_eval_downstream.sh` | 2a | PREPARE panel + pharmacogene TSV export |
| `06_summarize_manuscript_tables.sh` | 5 | Build Tables 4, 5, and 6 |

## PyPGx module dependency

`03_run_pypgx.nf` expects nf-core PyPGx modules at `./modules/nf-core/pypgx/`.
Install them with:

```bash
nf-core modules install pypgx/createinputvcf
nf-core modules install pypgx/preparedepthofcoverage
nf-core modules install pypgx/computecontrolstatistics
nf-core modules install pypgx/runngspipeline
```

Run all workflows from the repository root or adjust paths accordingly.
