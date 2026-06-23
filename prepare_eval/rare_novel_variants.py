#!/usr/bin/env python3
"""Build rare and novel pharmacogene variant tables from annotated VCF JSON."""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import sys
from itertools import groupby
from typing import Dict, Iterator, List

import pandas as pd

from prepare_eval.variant_utils import classify_rare_novel, map_consequence_to_position
from prepare_eval.genesets import PREPARE_GENES, PYPGX_GENES


def _appris_rank(value: str) -> int:
  return {
    "P1": 11, "P2": 12, "P3": 13, "P4": 14,
    "A1": 101, "A2": 102, "": 1000,
  }.get(value, 1000)


def _tsl_rank(value: str) -> int:
  return {"1": 1, "5": 5, "": 100}.get(value, 100)


def select_best_transcripts(csq_data: List[dict]) -> List[dict]:
  """Pick the most clinically relevant transcript per variant."""
  if not csq_data:
    return []

  best_appris = min(_appris_rank(c["APPRIS"]) for c in csq_data)
  candidates = [c for c in csq_data if _appris_rank(c["APPRIS"]) == best_appris]

  mane = [c for c in candidates if c.get("MANE") == "MANE_Select"]
  if len(mane) == 1:
    return mane

  if mane:
    candidates = mane

  best_tsl = min(_tsl_rank(c.get("TSL", "")) for c in candidates)
  return [c for c in candidates if _tsl_rank(c.get("TSL", "")) == best_tsl]


def iter_records(path: str, grouped: bool) -> Iterator[dict]:
  with open(path) as handle:
    if grouped:
      for _, group in groupby(handle, lambda line: line == "}\n"):
        if _:
          continue
        yield json.loads("".join(group) + "}")
    else:
      yield from json.load(handle)


def collect_rsids(csq: dict) -> str:
  rsids = set(re.findall(r"rs\d+", csq.get("Existing_variation", "")))
  if csq.get("rs_dbSNP"):
    rsids.add(csq["rs_dbSNP"])
  return ",".join(sorted(rsids))


def build_table(
  input_glob: str,
  geneset: frozenset,
  grouped: bool,
  classification_mode: str = "gnomad_nfe_observed",
  maf_threshold: float = 0.01,
) -> pd.DataFrame:
  records = []
  paths = glob.glob(input_glob)
  if not paths and os.path.isfile(input_glob):
    paths = [input_glob]

  for path in paths:
    sample_id = re.search(r"/([^/]+)\.", path).group(1)

    for variant in iter_records(path, grouped):
      genotype = variant.get("genotype", [None, None])
      if genotype[0] is None and genotype[1] is None:
        continue
      if genotype[0] == variant["ref"] and genotype[1] == variant["ref"]:
        continue

      csq_data = [c for c in variant["CSQ_data"] if c.get("SYMBOL") in geneset]
      for transcript in select_best_transcripts(csq_data):
        nfe_af = transcript.get("gnomADg_NFE_AF", "")
        kind = classify_rare_novel(
          gnomad_nfe_af=nfe_af,
          mode=classification_mode,
          maf_threshold=maf_threshold,
        )
        if kind is None:
          continue
        records.append({
          "sample": sample_id,
          "gene": transcript["SYMBOL"],
          "chr:pos": f"{variant['chr']}:{variant['pos']}",
          "ref": variant["ref"],
          "alt": ";".join(variant["alt"]),
          "genotype": f"{genotype[0]}/{genotype[1]}",
          "transcript": transcript.get("MANE_SELECT", ""),
          "hgvs_c": "&".join(set(transcript.get("HGVSc_VEP", "").split("&"))),
          "Consequence": transcript.get("Consequence", ""),
          "position": map_consequence_to_position(transcript.get("Consequence", "")),
          "dbsnp": collect_rsids(transcript),
          "gnomADg_NFE_AF": nfe_af,
          "classification": kind,
          "novel": kind == "novel",
          "rare": kind == "rare",
          "AlphaMissense_pred": transcript.get("AlphaMissense_pred", ""),
          "AlphaMissense_rankscore": transcript.get("AlphaMissense_rankscore", ""),
          "AlphaMissense_score": transcript.get("AlphaMissense_score", ""),
          "PolyPhen": transcript.get("PolyPhen", ""),
          "SIFT": transcript.get("SIFT", ""),
        })

  return pd.DataFrame(records)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "input_glob",
    help="Glob pattern for annotated JSON files (use * for wildcard)",
  )
  parser.add_argument("-o", "--output", required=True, help="Output Excel file")
  parser.add_argument(
    "--panel",
    choices=["prepare", "pypgx"],
    default="prepare",
    help="Pharmacogene panel to apply",
  )
  parser.add_argument(
    "--grouped-json",
    action="store_true",
    help="Input is newline-grouped JSON (one object per block)",
  )
  parser.add_argument(
    "--classification-mode",
    choices=["gnomad_nfe_observed", "maf_below_threshold"],
    default="gnomad_nfe_observed",
    help="Rare/novel classification used in manuscript Tables 4–6",
  )
  parser.add_argument("--maf-threshold", type=float, default=0.01)
  args = parser.parse_args()

  geneset = PREPARE_GENES if args.panel == "prepare" else PYPGX_GENES
  df = build_table(
    args.input_glob,
    geneset,
    args.grouped_json,
    classification_mode=args.classification_mode,
    maf_threshold=args.maf_threshold,
  )

  os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
  df.to_excel(args.output, index=False)
  print(f"Wrote {len(df)} rows to {args.output}", file=sys.stderr)


if __name__ == "__main__":
  main()
