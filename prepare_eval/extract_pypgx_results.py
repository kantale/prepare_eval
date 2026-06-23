#!/usr/bin/env python3
"""Extract PyPGx diplotype results from Nextflow output directories."""

from __future__ import annotations

import argparse
import csv
import io
import os
import re
import sys
import tarfile
import tempfile
import zipfile
from dataclasses import asdict, dataclass, field
from typing import Any, Iterator, List, Optional

import pandas as pd


@dataclass
class PyPGxResult:
  Gene: str
  Genotype: Optional[str] = None
  Phenotype: Optional[str] = None
  Haplotype1: Optional[str] = None
  Haplotype2: Optional[str] = None
  AlternativePhase: Optional[str] = None
  VariantData: Optional[Any] = None
  CNV: Optional[str] = None


@dataclass
class PyPGxResults:
  results: List[PyPGxResult] = field(default_factory=list)

  def to_csv(self, path: str) -> None:
    keys = PyPGxResult.__dataclass_fields__.keys()
    with open(path, "w", newline="") as handle:
      writer = csv.writer(handle)
      writer.writerow(keys)
      for result in self.results:
        row = asdict(result)
        writer.writerow(row[key] for key in keys)

  def to_excel(self, path: str) -> None:
    pd.DataFrame([asdict(r) for r in self.results]).to_excel(path, index=False)


@dataclass
class ExtractedFile:
  filepath: str
  content: bytes


def iter_tar_files(path: str) -> Iterator[ExtractedFile]:
  with tempfile.TemporaryDirectory() as tmpdir:
    with tarfile.open(path, "r:gz") as archive:
      archive.extractall(path=tmpdir)
      for member in archive.getmembers():
        if member.isfile():
          full_path = os.path.join(tmpdir, member.name)
          with open(full_path, "rb") as handle:
            yield ExtractedFile(filepath=full_path, content=handle.read())


def iter_directory_files(root: str) -> Iterator[ExtractedFile]:
  for dirpath, _, filenames in os.walk(root):
    for filename in filenames:
      full_path = os.path.join(dirpath, filename)
      with open(full_path, "rb") as handle:
        yield ExtractedFile(filepath=full_path, content=handle.read())


def iter_zip_bytes(data: bytes) -> Iterator[ExtractedFile]:
  with zipfile.ZipFile(io.BytesIO(data)) as archive:
    for info in archive.infolist():
      if not info.is_dir():
        with archive.open(info) as handle:
          yield ExtractedFile(filepath=info.filename, content=handle.read())


def parse_data_tsv(content: bytes) -> dict:
  reader = csv.DictReader(io.StringIO(content.decode("utf-8")), delimiter="\t")
  rows = [row for row in reader if any(row.values())]
  if len(rows) != 1:
    raise ValueError(f"Expected one data row, found {len(rows)}")
  return rows[0]


class PyPGxExtractor:
  def __init__(self, *, results_dir: Optional[str] = None, archive: Optional[str] = None):
    if not results_dir and not archive:
      raise ValueError("Provide either results_dir or archive")
    self._results_dir = results_dir
    self._archive = archive
    self.results = self._collect()

  @staticmethod
  def _gene_from_path(path: str) -> str:
    match = re.search(r"/(\w+)/\w+_pypgx_output/results\.zip$", path)
    if not match:
      match = re.search(r"/(\w+)/", path)
    return match.group(1)

  def _iter_files(self) -> Iterator[ExtractedFile]:
    if self._archive:
      yield from iter_tar_files(self._archive)
    else:
      yield from iter_directory_files(self._results_dir)

  def _collect(self) -> PyPGxResults:
    results: List[PyPGxResult] = []
    for item in self._iter_files():
      if not item.filepath.endswith("results.zip"):
        continue
      gene = self._gene_from_path(item.filepath)
      with zipfile.ZipFile(io.BytesIO(item.content)) as archive:
        archive.testzip()
      for inner in iter_zip_bytes(item.content):
        if inner.filepath.endswith("data.tsv"):
          entry = parse_data_tsv(inner.content)
          results.append(PyPGxResult(Gene=gene, **entry))
    return PyPGxResults(results=results)


def main() -> None:
  parser = argparse.ArgumentParser(description=__doc__)
  source = parser.add_mutually_exclusive_group(required=True)
  source.add_argument("--results-dir", help="PyPGx Nextflow output directory for one sample")
  source.add_argument("--archive", help="Tar archive of PyPGx results")
  parser.add_argument("-o", "--output-csv", required=True, help="Output CSV file")
  args = parser.parse_args()

  extractor = PyPGxExtractor(results_dir=args.results_dir, archive=args.archive)
  os.makedirs(os.path.dirname(args.output_csv) or ".", exist_ok=True)
  extractor.results.to_csv(args.output_csv)

  excel_path = args.output_csv.replace(".csv", ".xlsx")
  extractor.results.to_excel(excel_path)
  print(f"Wrote {len(extractor.results.results)} genes to {args.output_csv}", file=sys.stderr)


if __name__ == "__main__":
  main()
