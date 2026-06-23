#!/usr/bin/env python3
"""Parse annotated single-sample VCF files into JSON records for downstream PGx analysis."""

from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sys
from typing import Any, Dict, Iterator, List, Optional


class VCFEntry:
  """One variant row from a VCF file."""

  def __init__(self, line: str) -> None:
    line = line.replace("mg\u2009d", "mg_d")
    fields = line.strip().split()
    if len(fields) != 10:
      raise ValueError(f"Expected 10 VCF columns, got {len(fields)}")

    self.chromosome = fields[0]
    self.pos = int(fields[1])
    self.variant_id = fields[2]
    self.ref = fields[3]
    self.alt = fields[4].split(",")
    self.all_alleles = [self.ref, *self.alt]
    self.filter_ = fields[6]
    self.info_data = dict(
      (part.split("=", 1) if "=" in part else (part, True))
      for part in fields[7].split(";")
    )
    self.format_fields = fields[8].split(":")
    self.genotype_fields = fields[9].split(":")
    self.genotype_data = dict(zip(self.format_fields, self.genotype_fields))
    self.genotype_vcf = self.genotype_data["GT"]
    gt_parts = self.genotype_vcf.split("/")
    if gt_parts == [".", "."]:
      self.genotype: List[Optional[str]] = [None, None]
    else:
      indices = list(map(int, gt_parts))
      self.genotype = [self.all_alleles[i] for i in indices]


class VCF:
  """Streaming parser for VEP-annotated VCF files."""

  def __init__(self, filename: str) -> None:
    self.filename = filename
    self.csq_fields: List[str] = []
    self._file = None

  def _open(self):
    if self.filename.endswith(".gz"):
      return gzip.open(self.filename, "rt")
    return open(self.filename)

  def _load_header(self, handle) -> None:
    for line in handle:
      line = line.strip()
      match = re.fullmatch(r"##INFO=<(.*?)>", line)
      if match:
        info = match.group(1)
        info_id = re.search(r"ID=(\w+)", info).group(1)
        description = re.search(r'Description="(.*?)"', info).group(1)
        if info_id == "CSQ":
          self.csq_fields = re.search(r"Format: (.*)", description).group(1).split("|")
      if not line.startswith("##"):
        self.sample = line.split()[-1]
        break

  @staticmethod
  def _valid_sequence(seq: str) -> bool:
    return bool(re.fullmatch(r"[ACGTN]+", seq))

  def _parse_csq(self, info: Dict[str, Any]) -> List[Dict[str, str]]:
    if "CSQ" not in info:
      return []
    entries = []
    for transcript in info["CSQ"].split(","):
      fields = transcript.split("|")
      entries.append(dict(zip(self.csq_fields, fields)))
    return entries

  def parse(self) -> Iterator[Dict[str, Any]]:
    with self._open() as handle:
      self._load_header(handle)
      for line in handle:
        entry = VCFEntry(line)
        record = {
          "chr": entry.chromosome,
          "pos": entry.pos,
          "id": entry.variant_id,
          "ref": entry.ref,
          "alt": entry.alt,
          "filter": entry.filter_,
          "genotype": entry.genotype,
          "CSQ_data": self._parse_csq(entry.info_data),
        }
        if not self._valid_sequence(record["ref"]):
          raise ValueError(f"Invalid REF at {record['chr']}:{record['pos']}")
        yield record


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  parser.add_argument("vcf", help="Annotated VCF file (.vcf or .vcf.gz)")
  parser.add_argument(
    "-o", "--output", help="Write JSON array to file instead of stdout"
  )
  args = parser.parse_args()

  if not os.path.isfile(args.vcf):
    print(f"Error: VCF not found: {args.vcf}", file=sys.stderr)
    sys.exit(1)

  records = list(VCF(args.vcf).parse())
  if args.output:
    with open(args.output, "w") as handle:
      json.dump(records, handle, indent=2)
    print(f"Wrote {len(records)} variants to {args.output}", file=sys.stderr)
  else:
    json.dump(records, sys.stdout, indent=2)


if __name__ == "__main__":
  main()
