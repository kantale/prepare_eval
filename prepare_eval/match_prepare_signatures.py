#!/usr/bin/env python3
"""Match sample genotypes against PREPARE/DPWG pharmacogenomic signatures."""

from __future__ import annotations

import argparse
import glob
import json
import os
import sys
from typing import Dict, List, Optional, Tuple

import pandas as pd


def normalize_genotype(alleles: List[str]) -> Optional[str]:
  if len(alleles) != 2:
    return None
  return f"{sorted(alleles)[0]}:{sorted(alleles)[1]}"


def find_rsid(sample_data: List[dict], rs_id: str) -> Optional[dict]:
  for variant in sample_data:
    for csq in variant.get("CSQ_data", []):
      existing = csq.get("Existing_variation", "")
      if rs_id in existing.split("&"):
        return variant
      if csq.get("rs_dbSNP") == rs_id:
        return variant
  return None


def check_snp_match(
  sample_data: List[dict],
  rs_id: str,
  signature_genotype: str,
  has_alt_allele: bool,
) -> Tuple[bool, str]:
  variant = find_rsid(sample_data, rs_id)

  if not has_alt_allele and variant is None:
    return True, "reference allele absent (wild-type assumed)"

  if has_alt_allele and variant is None:
    return False, "required alternate allele not found"

  if has_alt_allele and variant is not None:
    sample_gt = normalize_genotype(variant.get("genotype", []))
    expected_gt = normalize_genotype(signature_genotype.split(":"))
    if sample_gt == expected_gt:
      return True, "genotypes match"
    return False, f"genotype mismatch (sample={sample_gt}, expected={expected_gt})"

  if not has_alt_allele and variant is not None:
    sample_gt = normalize_genotype(variant.get("genotype", []))
    expected_gt = normalize_genotype(signature_genotype.split(":"))
    if sample_gt == expected_gt:
      return True, "reference genotype matches"
    return False, f"reference mismatch (sample={sample_gt}, expected={expected_gt})"

  return False, "unhandled case"


def signature_matches(sample_data: List[dict], signature: dict) -> bool:
  for rs_id, genotype_info in signature.get("match", {}).items():
    if not isinstance(genotype_info, list) or len(genotype_info) < 2:
      return False
    signature_genotype, allele_name = genotype_info[0], genotype_info[1]
    matched, _ = check_snp_match(
      sample_data, rs_id, signature_genotype, allele_name is not None
    )
    if not matched:
      return False
  return True


def process_sample(sample_path: str, signatures: Dict[str, dict]) -> Tuple[str, pd.DataFrame]:
  sample_id = (
    os.path.basename(sample_path)
    .replace(".filtered.json", "")
    .replace(".json", "")
  )
  with open(sample_path) as handle:
    sample_data = json.load(handle)

  rows = []
  for sig_id, signature in signatures.items():
    if signature_matches(sample_data, signature):
      rows.append({
        "ID": sig_id,
        "phenotype": signature.get("phenotype", ""),
        "gene": signature.get("gene", ""),
        "name": signature.get("name", ""),
      })

  return sample_id, pd.DataFrame(rows, columns=["ID", "phenotype", "gene", "name"])


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--samples",
    default="data/example",
    help="Directory containing per-sample JSON files",
  )
  parser.add_argument(
    "--signatures",
    default="data/reference/prepare_translation.json",
    help="PREPARE signature translation JSON",
  )
  parser.add_argument(
    "-o",
    "--output",
    default="output/prepare_signature_matches.xlsx",
    help="Output Excel workbook (one sheet per sample)",
  )
  args = parser.parse_args()

  with open(args.signatures) as handle:
    signatures = json.load(handle)

  sample_files = glob.glob(os.path.join(args.samples, "*.json"))
  if not sample_files:
    print(f"No JSON files found in {args.samples}", file=sys.stderr)
    sys.exit(1)

  os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)

  with pd.ExcelWriter(args.output, engine="openpyxl") as writer:
    for sample_path in sorted(sample_files):
      sample_id, df = process_sample(sample_path, signatures)
      sheet_name = sample_id[:31]
      df.to_excel(writer, sheet_name=sheet_name, index=False)
      print(f"{sample_id}: {len(df)} matching signatures", file=sys.stderr)

  print(f"Results written to {args.output}", file=sys.stderr)


if __name__ == "__main__":
  main()
