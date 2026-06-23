"""Shared helpers for pharmacogene variant classification and reporting."""

from __future__ import annotations

from typing import Iterable, List, Optional, Set

# Genomic positions used in manuscript Tables 5 and 6.
TABLE_POSITIONS: List[str] = [
    "Upstream",
    "5' UTR",
    "Missense",
    "Synonymous",
    "Intronic",
    "Intronic - Splice donor",
    "Intronic - Splice polypyrimidine track",
    "3' UTR",
    "Downstream",
]


def map_consequence_to_position(consequence: str) -> str:
  """Map VEP consequence strings to manuscript table rows."""
  tokens = str(consequence or "").lower().replace(" ", "_").split("&")
  mapped: Set[str] = set()
  for token in tokens:
    if "splice_donor" in token:
      mapped.add("Intronic - Splice donor")
    elif "splice_polypyrimidine" in token:
      mapped.add("Intronic - Splice polypyrimidine track")
    elif "intron" in token:
      mapped.add("Intronic")
    elif "upstream" in token:
      mapped.add("Upstream")
    elif "downstream" in token:
      mapped.add("Downstream")
    elif "5_prime_utr" in token:
      mapped.add("5' UTR")
    elif "3_prime_utr" in token:
      mapped.add("3' UTR")
    elif "missense" in token:
      mapped.add("Missense")
    elif "synonymous" in token:
      mapped.add("Synonymous")
  if not mapped:
    return "Other"
  # Prefer the most specific mapped category when VEP lists multiple tokens.
  for position in TABLE_POSITIONS:
    if position in mapped:
      return position
  return sorted(mapped)[0]


def parse_genotype_alleles(genotype: Iterable[Optional[str]], reference: str) -> Optional[List[str]]:
  if genotype is None:
    return None
  alleles = list(genotype)
  if len(alleles) != 2 or alleles[0] is None or alleles[1] is None:
    return None
  if alleles[0] == reference and alleles[1] == reference:
    return None
  return alleles


def parse_af(value: object) -> Optional[float]:
  if value in ("", None, ".", "-"):
    return None
  try:
    return float(value)
  except (TypeError, ValueError):
    return None


def classify_rare_novel(
  *,
  gnomad_nfe_af: object,
  mode: str = "gnomad_nfe_observed",
  maf_threshold: float = 0.01,
) -> Optional[str]:
  """
  Classify a variant annotation as rare or novel.

  Modes
  -----
  gnomad_nfe_observed
      Matches the counting approach used for manuscript Tables 4–6:
      rare if gnomAD NFE allele frequency is present in dbNSFP, novel if absent.
  maf_below_threshold
      Matches the manuscript Methods text: rare if MAF < 1% in gnomAD NFE,
      novel if absent from gnomAD NFE.
  """
  af = parse_af(gnomad_nfe_af)
  if mode == "gnomad_nfe_observed":
    return "novel" if af is None else "rare"
  if mode == "maf_below_threshold":
    if af is None:
      return "novel"
    return "rare" if af < maf_threshold else None
  raise ValueError(f"Unknown classification mode: {mode}")
