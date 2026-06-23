#!/usr/bin/env python3
"""
Build the PREPARE 50-SNP panel report table from an annotated VCF.

Each row corresponds to one detected PREPARE tag SNP annotation. This table
is used to count clinically actionable PGx variants (Table 4).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from typing import Dict, List

import pandas as pd

from prepare_eval.filter_prepare_snps import load_prepare_rsids, variant_matches_prepare
from prepare_eval.vcf_parser import VCF

REPORT_COLUMNS = [
    "Chromosome", "Position", "Reference", "Alternative", "Genotype",
    "Consequence", "SYMBOL", "Existing_variation", "gnomADg_NFE_AF",
    "ClinVar_CLNSIG", "Gene", "Allele", "Major Nucleotide Variation",
    "Effect on Protein", "Functional Status", "dbSNP RS ID", "Source",
]


def annotate_prepare_metadata(entry: dict, rsid: str, lookup: Dict[str, List[dict]]) -> List[dict]:
  genotype = entry.get("genotype", [None, None])
  rows = []
  for snp_meta in lookup.get(rsid, []):
    rows.append({
      "Chromosome": entry["chr"].replace("chr", ""),
      "Position": entry["pos"],
      "Reference": entry["ref"],
      "Alternative": "/".join(entry["alt"]),
      "Genotype": f"{genotype[0]}/{genotype[1]}",
      "Consequence": _primary_consequence(entry, rsid),
      "SYMBOL": snp_meta.get("Gene", ""),
      "Existing_variation": rsid,
      "gnomADg_NFE_AF": _lookup_af(entry, rsid),
      "ClinVar_CLNSIG": _lookup_clinsig(entry, rsid),
      "Gene": snp_meta.get("Gene", ""),
      "Allele": snp_meta.get("Allele", ""),
      "Major Nucleotide Variation": snp_meta.get("Major Nucleotide Variation", ""),
      "Effect on Protein": snp_meta.get("Effect on Protein", ""),
      "Functional Status": snp_meta.get("Functional Status", ""),
      "dbSNP RS ID": rsid,
      "Source": snp_meta.get("Source", ""),
    })
  return rows


def _primary_consequence(entry: dict, rsid: str) -> str:
  for csq in entry.get("CSQ_data", []):
    existing = csq.get("Existing_variation", "")
    if rsid in existing.split("&") or csq.get("rs_dbSNP") == rsid:
      return csq.get("Consequence", "")
  return ""


def _lookup_af(entry: dict, rsid: str) -> str:
  for csq in entry.get("CSQ_data", []):
    existing = csq.get("Existing_variation", "")
    if rsid in existing.split("&") or csq.get("rs_dbSNP") == rsid:
      return csq.get("gnomADg_NFE_AF", "")
  return ""


def _lookup_clinsig(entry: dict, rsid: str) -> str:
  for csq in entry.get("CSQ_data", []):
    existing = csq.get("Existing_variation", "")
    if rsid in existing.split("&") or csq.get("rs_dbSNP") == rsid:
      return csq.get("ClinVar_CLNSIG", "")
  return ""


def matching_rsid(entry: dict, lookup: Dict[str, List[dict]]) -> str:
  for csq in entry.get("CSQ_data", []):
    for token in csq.get("Existing_variation", "").split("&"):
      if token in lookup:
        return token
    rsid = csq.get("rs_dbSNP", "")
    if rsid in lookup:
      return rsid
  return ""


def build_prepare_report(vcf_path: str, prepare_snps_json: str) -> pd.DataFrame:
  lookup = load_prepare_rsids(prepare_snps_json)
  records: List[dict] = []

  for entry in VCF(vcf_path).parse():
    if not variant_matches_prepare(entry, lookup):
      continue
    rsid = matching_rsid(entry, lookup)
    if not rsid:
      continue
    records.extend(annotate_prepare_metadata(entry, rsid, lookup))

  return pd.DataFrame(records, columns=REPORT_COLUMNS)


def count_actionable_variants(report_tsv: str) -> int:
  """Count clinically actionable PREPARE panel variants (Table 4)."""
  df = pd.read_csv(report_tsv, sep="\t")
  return int(len(df))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("vcf", help="Annotated VCF containing PREPARE tag SNPs")
  parser.add_argument(
    "--snps",
    default="config/prepare_snps.json",
    help="PREPARE SNP metadata JSON",
  )
  parser.add_argument("-o", "--output", required=True, help="Output TSV path")
  args = parser.parse_args()

  df = build_prepare_report(args.vcf, args.snps)
  os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
  df.to_csv(args.output, sep="\t", index=False)
  actionable = count_actionable_variants(args.output)
  print(
    f"Wrote {len(df)} rows ({actionable} actionable rsIDs) to {args.output}",
    file=sys.stderr,
  )


if __name__ == "__main__":
  main()
