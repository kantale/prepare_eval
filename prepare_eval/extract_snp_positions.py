#!/usr/bin/env python3
"""Resolve GRCh38 coordinates for dbSNP rsIDs using the Ensembl REST API."""

from __future__ import annotations

import argparse
import json
import sys
import time
from typing import Any, Dict, List, Optional

import requests


def fetch_variant(rsid: str) -> Optional[Dict[str, Any]]:
  url = f"https://rest.ensembl.org/variation/human/{rsid}"
  try:
    response = requests.get(url, headers={"Content-Type": "application/json"}, timeout=30)
    if response.status_code == 404:
      print(f"Warning: {rsid} not found", file=sys.stderr)
      return None
    response.raise_for_status()
    return response.json()
  except requests.RequestException as exc:
    print(f"Error querying {rsid}: {exc}", file=sys.stderr)
    return None


def hg38_positions(variant: Dict[str, Any]) -> List[Dict[str, Any]]:
  positions = []
  for mapping in variant.get("mappings", []):
    if mapping.get("assembly_name") != "GRCh38":
      continue
    chrom = mapping.get("seq_region_name")
    start = mapping.get("start")
    end = mapping.get("end")
    if chrom and start is not None and end is not None:
      positions.append({"chrom": chrom, "start": start, "end": end})
  return positions


def rsids_from_file(path: str) -> List[str]:
  with open(path) as handle:
    return [line.strip() for line in handle if line.strip().startswith("rs")]


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("rsid_file", help="Text file with one rsID per line")
  parser.add_argument("-o", "--output", required=True, help="Output JSON file")
  parser.add_argument("--bed", help="Optional BED output (chr start end rsid)")
  parser.add_argument("--delay", type=float, default=0.1, help="Delay between API calls")
  args = parser.parse_args()

  results = {}
  bed_lines = []

  for rsid in rsids_from_file(args.rsid_file):
    variant = fetch_variant(rsid)
    time.sleep(args.delay)
    if not variant:
      continue
    positions = hg38_positions(variant)
    results[rsid] = {"rsid": rsid, "positions": positions}
    for pos in positions:
      chrom = pos["chrom"]
      if not chrom.startswith("chr"):
        chrom = f"chr{chrom}"
      bed_lines.append(f"{chrom}\t{pos['start'] - 1}\t{pos['end']}\t{rsid}")

  with open(args.output, "w") as handle:
    json.dump(results, handle, indent=2)

  if args.bed:
    with open(args.bed, "w") as handle:
      handle.write("\n".join(bed_lines) + "\n")

  print(f"Resolved {len(results)} rsIDs", file=sys.stderr)


if __name__ == "__main__":
  main()
