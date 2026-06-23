#!/usr/bin/env python3
"""
Export pharmacogene variant annotations from a VEP-annotated VCF to TSV.

This reproduces the per-sample gene-variant tables used to build manuscript
Tables 4–6 (equivalent to GS script.py --save_tsv with pharmacogene filters
and without consequence-type exclusions).
"""

from __future__ import annotations

import argparse
import os
import sys
from typing import Dict, Iterable, List, Optional

import pandas as pd

from prepare_eval.genesets import PREPARE_GENES, PYPGX_GENES
from prepare_eval.variant_utils import parse_af, parse_genotype_alleles
from prepare_eval.vcf_parser import VCF

PANELS = {
    "prepare": PREPARE_GENES,
    "pypgx": PYPGX_GENES,
}

OUTPUT_COLUMNS = [
    "Chromosome", "Position", "Reference", "Alternative", "Genotype",
    "Consequence", "Allele", "Feature", "SYMBOL", "CANONICAL", "MANE",
    "MANE_SELECT", "MANE_PLUS_CLINICAL", "TSL", "APPRIS", "BIOTYPE",
    "CDS_position", "HGVSc", "HGVSp", "Existing_variation",
    "SIFT", "PolyPhen", "gnomADe_AF", "gnomADe_NFE_AF",
    "gnomADg_AF", "gnomADg_NFE_AF",
    "ClinVar", "ClinVar_CLNSIG", "ClinVar_CLNREVSTAT", "ClinVar_CLNDN",
]


def csq_to_row(entry: dict, csq: dict) -> dict:
  genotype = entry.get("genotype", [None, None])
  return {
    "Chromosome": entry["chr"].replace("chr", ""),
    "Position": entry["pos"],
    "Reference": entry["ref"],
    "Alternative": "/".join(entry["alt"]),
    "Genotype": f"{genotype[0]}/{genotype[1]}",
    "Consequence": csq.get("Consequence", ""),
    "Allele": csq.get("Allele", ""),
    "Feature": csq.get("Feature", ""),
    "SYMBOL": csq.get("SYMBOL", ""),
    "CANONICAL": csq.get("CANONICAL", ""),
    "MANE": csq.get("MANE", ""),
    "MANE_SELECT": csq.get("MANE_SELECT", ""),
    "MANE_PLUS_CLINICAL": csq.get("MANE_PLUS_CLINICAL", ""),
    "TSL": csq.get("TSL", ""),
    "APPRIS": csq.get("APPRIS", ""),
    "BIOTYPE": csq.get("BIOTYPE", ""),
    "CDS_position": csq.get("CDS_position", ""),
    "HGVSc": csq.get("HGVSc_VEP", csq.get("HGVSc", "")),
    "HGVSp": csq.get("HGVSp_VEP", csq.get("HGVSp", "")),
    "Existing_variation": csq.get("Existing_variation", ""),
    "SIFT": csq.get("SIFT", ""),
    "PolyPhen": csq.get("PolyPhen", ""),
    "gnomADe_AF": csq.get("gnomADe_AF", ""),
    "gnomADe_NFE_AF": csq.get("gnomADe_NFE_AF", ""),
    "gnomADg_AF": csq.get("gnomADg_AF", ""),
    "gnomADg_NFE_AF": csq.get("gnomADg_NFE_AF", ""),
    "ClinVar": csq.get("ClinVar", ""),
    "ClinVar_CLNSIG": csq.get("ClinVar_CLNSIG", ""),
    "ClinVar_CLNREVSTAT": csq.get("ClinVar_CLNREVSTAT", ""),
    "ClinVar_CLNDN": csq.get("ClinVar_CLNDN", ""),
  }


def export_variants(
  vcf_path: str,
  genes: Iterable[str],
  *,
  progress_every: int = 500_000,
) -> pd.DataFrame:
  geneset = set(genes)
  records: List[dict] = []

  for index, entry in enumerate(VCF(vcf_path).parse()):
    if progress_every and index and index % progress_every == 0:
      print(f"Processed {index:,} VCF records...", file=sys.stderr)

    if parse_genotype_alleles(entry.get("genotype"), entry["ref"]) is None:
      continue

    for csq in entry.get("CSQ_data", []):
      symbol = csq.get("SYMBOL", "")
      if symbol not in geneset:
        continue
      records.append(csq_to_row(entry, csq))

  return pd.DataFrame(records, columns=OUTPUT_COLUMNS)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("vcf", help="VEP-annotated VCF (.vcf or .vcf.gz)")
  parser.add_argument(
    "--panel",
    choices=sorted(PANELS),
    required=True,
    help="Pharmacogene panel",
  )
  parser.add_argument("-o", "--output", required=True, help="Output TSV path")
  args = parser.parse_args()

  if not os.path.isfile(args.vcf):
    print(f"Error: VCF not found: {args.vcf}", file=sys.stderr)
    sys.exit(1)

  df = export_variants(args.vcf, PANELS[args.panel])
  os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
  df.to_csv(args.output, sep="\t", index=False)
  print(f"Wrote {len(df)} annotation rows to {args.output}", file=sys.stderr)


if __name__ == "__main__":
  main()
