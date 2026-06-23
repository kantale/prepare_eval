#!/usr/bin/env python3
"""Extract PREPARE panel variants from parsed VCF JSON records."""

from __future__ import annotations

import argparse
import json
import re
import sys
from typing import Any, Dict, List

from prepare_eval.vcf_parser import VCF


def load_prepare_rsids(snps_file: str) -> Dict[str, List[dict]]:
  with open(snps_file) as handle:
    snps = json.load(handle)

  lookup: Dict[str, List[dict]] = {}
  for snp in snps:
    rsid = snp.get("dbSNP RS ID", "")
    if re.fullmatch(r"rs\d+", rsid):
      lookup.setdefault(rsid, []).append(snp)
  return lookup


def variant_matches_prepare(entry: dict, lookup: Dict[str, List[dict]]) -> bool:
  for csq in entry.get("CSQ_data", []):
    existing = csq.get("Existing_variation", "")
    for token in existing.split("&"):
      if token in lookup:
        return True
    if csq.get("rs_dbSNP") in lookup:
      return True
  return False


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("vcf", help="Annotated VCF file")
  parser.add_argument(
    "--snps",
    default="config/prepare_snps.json",
    help="PREPARE SNP metadata JSON",
  )
  parser.add_argument("-o", "--output", required=True, help="Output JSON file")
  args = parser.parse_args()

  lookup = load_prepare_rsids(args.snps)
  matches: List[dict] = []

  for index, entry in enumerate(VCF(args.vcf).parse()):
    if index and index % 100_000 == 0:
      print(f"Processed {index} variants...", file=sys.stderr)
    if variant_matches_prepare(entry, lookup):
      matches.append(entry)

  with open(args.output, "w") as handle:
    json.dump(matches, handle, indent=2)

  print(f"Wrote {len(matches)} PREPARE variants to {args.output}", file=sys.stderr)


if __name__ == "__main__":
  main()
