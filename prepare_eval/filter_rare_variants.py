#!/usr/bin/env python3
"""Filter annotated VCF records to rare/novel pharmacogene variants (JSON output)."""

from __future__ import annotations

import argparse
import json
import os
import sys

from prepare_eval.genesets import PREPARE_GENES, PYPGX_GENES
from prepare_eval.variant_utils import classify_rare_novel
from prepare_eval.vcf_parser import VCF

PANELS = {
    "prepare": PREPARE_GENES,
    "pypgx": PYPGX_GENES,
}


def variant_matches_panel(entry: dict, genes: set, classification_mode: str, maf_threshold: float) -> bool:
  for csq in entry.get("CSQ_data", []):
    if csq.get("SYMBOL") not in genes:
      continue
    kind = classify_rare_novel(
      gnomad_nfe_af=csq.get("gnomADg_NFE_AF", ""),
      mode=classification_mode,
      maf_threshold=maf_threshold,
    )
    if kind is not None:
      return True
  return False


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("vcf", help="VEP-annotated VCF")
  parser.add_argument(
    "--panel",
    choices=sorted(PANELS),
    default="prepare",
    help="Pharmacogene panel",
  )
  parser.add_argument("-o", "--output", required=True, help="Output JSON file")
  parser.add_argument(
    "--classification-mode",
    choices=["gnomad_nfe_observed", "maf_below_threshold"],
    default="maf_below_threshold",
    help="Rare/novel inclusion rule for variant-level filtering",
  )
  parser.add_argument("--maf-threshold", type=float, default=0.01)
  args = parser.parse_args()

  genes = PANELS[args.panel]
  matches = []
  for index, entry in enumerate(VCF(args.vcf).parse()):
    if index and index % 500_000 == 0:
      print(f"Processed {index:,} records...", file=sys.stderr)
    if variant_matches_panel(entry, genes, args.classification_mode, args.maf_threshold):
      matches.append(entry)

  os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
  with open(args.output, "w") as handle:
    json.dump(matches, handle, indent=2)
  print(f"Wrote {len(matches)} variants to {args.output}", file=sys.stderr)


if __name__ == "__main__":
  main()
