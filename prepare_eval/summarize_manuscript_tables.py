#!/usr/bin/env python3
"""Generate manuscript Tables 4, 5, and 6 from Patrinos PREPARE Evaluation outputs."""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter, defaultdict
from typing import Dict, List, Tuple

import pandas as pd

from prepare_eval.extract_prepare_panel_report import count_actionable_variants
from prepare_eval.variant_utils import TABLE_POSITIONS, classify_rare_novel, map_consequence_to_position


def load_manifest(path: str) -> Dict[str, dict]:
  with open(path) as handle:
    manifest = json.load(handle)
  return manifest["samples"]


def summarize_variant_table(
  tsv_path: str,
  *,
  classification_mode: str,
  maf_threshold: float,
) -> Tuple[Counter, int, int]:
  df = pd.read_csv(tsv_path, sep="\t")
  position_counts: Counter = Counter()

  for _, row in df.iterrows():
    kind = classify_rare_novel(
      gnomad_nfe_af=row.get("gnomADg_NFE_AF", ""),
      mode=classification_mode,
      maf_threshold=maf_threshold,
    )
    if kind is None:
      continue
    position = map_consequence_to_position(row.get("Consequence", ""))
    position_counts[(position, kind)] += 1

  rare = sum(value for (_, kind), value in position_counts.items() if kind == "rare")
  novel = sum(value for (_, kind), value in position_counts.items() if kind == "novel")
  return position_counts, rare, novel


def build_table4_row(
  label: str,
  prepare_report_tsv: str,
  prepare_gene_tsv: str,
  pypgx_gene_tsv: str,
  *,
  classification_mode: str,
  maf_threshold: float,
) -> dict:
  actionable = count_actionable_variants(prepare_report_tsv)
  _, prepare_rare, prepare_novel = summarize_variant_table(
    prepare_gene_tsv,
    classification_mode=classification_mode,
    maf_threshold=maf_threshold,
  )
  _, pypgx_rare, pypgx_novel = summarize_variant_table(
    pypgx_gene_tsv,
    classification_mode=classification_mode,
    maf_threshold=maf_threshold,
  )
  return {
    "individual": label,
    "basic_actionable": actionable,
    "basic_rare": prepare_rare,
    "basic_novel": prepare_novel,
    "basic_total": actionable + prepare_rare + prepare_novel,
    "comprehensive_actionable": actionable,
    "comprehensive_rare": pypgx_rare,
    "comprehensive_novel": pypgx_novel,
    "comprehensive_total": actionable + pypgx_rare + pypgx_novel,
  }


def pivot_position_table(
  sample_counts: Dict[str, Counter],
  sample_labels: List[str],
) -> pd.DataFrame:
  rows = []
  for position in TABLE_POSITIONS:
    row = {"Position": position}
    for label in sample_labels:
      counter = sample_counts[label]
      row[f"{label}_Rare"] = counter.get((position, "rare"), 0)
      novel = counter.get((position, "novel"), 0)
      row[f"{label}_Novel"] = novel if novel else "-"
    rows.append(row)

  total_row = {"Position": "TOTAL"}
  for label in sample_labels:
    counter = sample_counts[label]
    rare = sum(value for (pos, kind), value in counter.items() if kind == "rare")
    novel = sum(value for (pos, kind), value in counter.items() if kind == "novel")
    total_row[f"{label}_Rare"] = rare
    total_row[f"{label}_Novel"] = novel
  rows.append(total_row)
  return pd.DataFrame(rows)


def format_table4_markdown(table4: pd.DataFrame, labels: List[str]) -> str:
  header = "| | " + " | ".join([f"**{label}**" for label in labels] * 2) + " |"
  separator = "|---|" + "|".join(["---"] * (len(labels) * 2)) + "|"
  subheader = (
    "| | "
    + " | ".join(["**Basic**"] * len(labels))
    + " | "
    + " | ".join(["**Comprehensive**"] * len(labels))
    + " |"
  )

  lines = [
    "## Table 4. Variant counts per individual",
    "",
    header,
    separator,
    subheader,
  ]

  metrics = [
    ("Clinically actionable PGx variants *", "basic_actionable", "comprehensive_actionable"),
    ("Rare PGx variants", "basic_rare", "comprehensive_rare"),
    ("Novel PGx variants", "basic_novel", "comprehensive_novel"),
    ("TOTAL", "basic_total", "comprehensive_total"),
  ]

  for title, basic_col, comp_col in metrics:
    basic_vals = []
    comp_vals = []
    for label in labels:
      row = table4.loc[table4["individual"] == label].iloc[0]
      basic_vals.append(str(row[basic_col]))
      comp_vals.append(str(row[comp_col]))
    lines.append(f"| **{title}** | " + " | ".join(basic_vals + comp_vals) + " |")

  lines.extend([
    "",
    "\\* From the 50-variant PREPARE pharmacogenomic panel.",
    "",
  ])
  return "\n".join(lines)


def write_markdown_table4(table4: pd.DataFrame, labels: List[str], path: str) -> None:
  with open(path, "w") as handle:
    handle.write(format_table4_markdown(table4, labels))


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument(
    "--manifest",
    default="config/sample_manifest.json",
    help="Sample manifest with publication labels and file paths",
  )
  parser.add_argument(
    "--output-dir",
    default="output/manuscript_tables",
    help="Directory for generated tables",
  )
  parser.add_argument(
    "--classification-mode",
    choices=["gnomad_nfe_observed", "maf_below_threshold"],
    default="gnomad_nfe_observed",
    help=(
      "Rare/novel classification. Use gnomad_nfe_observed to reproduce "
      "manuscript Tables 4–6; use maf_below_threshold for Methods-text MAF < 1%."
    ),
  )
  parser.add_argument("--maf-threshold", type=float, default=0.01)
  args = parser.parse_args()

  samples = load_manifest(args.manifest)
  os.makedirs(args.output_dir, exist_ok=True)

  table4_rows = []
  prepare_position_counts: Dict[str, Counter] = defaultdict(Counter)
  pypgx_position_counts: Dict[str, Counter] = defaultdict(Counter)
  labels: List[str] = []

  for sample_id, info in samples.items():
    label = info["label"]
    labels.append(label)
    row = build_table4_row(
      label,
      info["prepare_report_tsv"],
      info["prepare_gene_tsv"],
      info["pypgx_gene_tsv"],
      classification_mode=args.classification_mode,
      maf_threshold=args.maf_threshold,
    )
    table4_rows.append(row)

    prepare_position_counts[label], _, _ = summarize_variant_table(
      info["prepare_gene_tsv"],
      classification_mode=args.classification_mode,
      maf_threshold=args.maf_threshold,
    )
    pypgx_position_counts[label], _, _ = summarize_variant_table(
      info["pypgx_gene_tsv"],
      classification_mode=args.classification_mode,
      maf_threshold=args.maf_threshold,
    )

  table4 = pd.DataFrame(table4_rows)
  table5 = pivot_position_table(prepare_position_counts, labels)
  table6 = pivot_position_table(pypgx_position_counts, labels)

  table4.to_csv(os.path.join(args.output_dir, "table4_summary.csv"), index=False)
  table5.to_csv(os.path.join(args.output_dir, "table5_prepare_by_position.csv"), index=False)
  table6.to_csv(os.path.join(args.output_dir, "table6_pypgx_by_position.csv"), index=False)
  write_markdown_table4(table4, labels, os.path.join(args.output_dir, "table4_summary.md"))

  print(f"Wrote manuscript tables to {args.output_dir}", file=sys.stderr)


if __name__ == "__main__":
  main()
