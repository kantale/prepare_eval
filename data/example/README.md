# Example data

This folder contains **synthetic demonstration data only**. It does not include
genomic data from study participants.

## `example_prepare_variants.json`

A minimal JSON file in the same schema as the output of
`prepare_eval/filter_prepare_snps.py`. It contains two well-known, population-level
PREPARE tag SNPs with illustrative genotypes for pipeline testing.

To run the signature-matching step on this example:

```bash
python -m prepare_eval.match_prepare_signatures \
  --samples data/example \
  --signatures data/reference/prepare_translation.json \
  -o output/example_signature_matches.xlsx
```

## Study participant data

Raw FASTQ files, BAM files, and per-participant VCF/genotype files from this
study are **not** included in this repository. Per Frontiers data-sharing
requirements, whole-genome sequencing reads must be deposited in a public
genomic archive (for example, ENA or SRA) under controlled or open access as
approved by the study ethics committee. Contact the corresponding author for
access details.
