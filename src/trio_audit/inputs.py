"""Stream human autosomal VCF records and read complete trio definitions."""

import csv
import gzip
from collections.abc import Iterator
from dataclasses import dataclass
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
from re import IGNORECASE, fullmatch
from typing import TextIO

AUTOSOMES = {alias for n in range(1, 23) for alias in (str(n), f"chr{n}")}
VCF_COLUMNS = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT".split()
PEDIGREE_COLUMNS = ("family", "child", "father", "mother")


@dataclass(frozen=True)
class Trio:
    family: str
    child: str
    father: str
    mother: str

    def samples(self) -> tuple[str, str, str]:
        return self.child, self.father, self.mother


@dataclass(frozen=True)
class Record:
    key: tuple[str, str, str, str, str]
    status: str
    format_field: tuple[str, ...]
    samples: tuple[str, ...]
    line_number: int

    @property
    def allele_count(self) -> int:
        return len(self.key[4].split(",")) + 1


def read_trios(path: Path) -> list[Trio]:
    result = []
    ancestry: dict[str, tuple[str, str]] = {}
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t", strict=True)
        if tuple(reader.fieldnames or ()) != PEDIGREE_COLUMNS:
            raise ValueError(
                "pedigree must have tab-separated family, child, father, mother columns"
            )
        for row in reader:
            if None in row or any(
                not field or field.strip() != field for field in row.values()
            ):
                raise ValueError(
                    f"pedigree line {reader.line_num}: invalid or empty identifier"
                )
            trio = Trio(*(row[column] for column in PEDIGREE_COLUMNS))
            if len(set(trio.samples())) != 3:
                raise ValueError(
                    f"pedigree line {reader.line_num}: trio members must be distinct"
                )
            if trio.child in ancestry:
                raise ValueError(
                    f"pedigree line {reader.line_num}: duplicate child {trio.child!r}"
                )
            ancestry[trio.child] = trio.father, trio.mother
            result.append(trio)
    if not result:
        raise ValueError("pedigree contains no trios")
    try:
        tuple(TopologicalSorter(ancestry).static_order())
    except CycleError as error:
        raise ValueError(
            "pedigree contains a cycle of parent-child relationships"
        ) from error
    return result


def open_vcf(path: Path) -> TextIO:
    function = gzip.open if path.suffix.lower() in {".gz", ".bgz", ".bgzf"} else open
    return function(path, "rt", encoding="utf-8-sig")


def read_header(source: TextIO) -> tuple[list[str], int]:
    for number, line in enumerate(source, 1):
        if line.startswith("##"):
            continue
        columns = line.rstrip("\r\n").split("\t")
        if columns[:9] != VCF_COLUMNS or len(columns) < 10:
            break
        samples = columns[9:]
        if len(set(samples)) != len(samples) or any(not value for value in samples):
            raise ValueError(
                "VCF header contains duplicate or empty sample identifiers"
            )
        return samples, number
    raise ValueError("expected a VCF header with FORMAT and named sample columns")


def records(source: TextIO, sample_count: int, header_line: int) -> Iterator[Record]:
    for number, line in enumerate(source, header_line + 1):
        if not line.strip():
            continue
        fields = line.rstrip("\r\n").split("\t")
        if len(fields) != 9 + sample_count:
            raise ValueError(f"VCF line {number}: wrong number of columns")
        chrom, position, _, reference, alternate, _, filtration, _, fmt, *values = (
            fields
        )
        if not fullmatch(r"[0-9]+", position) or int(position) < 1:
            raise ValueError(f"VCF line {number}: position must be a positive integer")
        alleles = [reference, *alternate.split(",")]
        if chrom not in AUTOSOMES:
            status = "non_autosomal"
        elif filtration not in {"PASS", "."}:
            status = "site_filtered"
        elif not all(
            fullmatch(r"[ACGT]+", allele, flags=IGNORECASE) for allele in alleles
        ):
            status = "non_sequence_alleles"
        elif len(set(map(str.upper, alleles))) != len(alleles):
            raise ValueError(f"VCF line {number}: duplicate REF or ALT allele")
        else:
            status = "eligible"
        tags = tuple(fmt.split(":"))
        if status == "eligible" and len(tags) != len(set(tags)):
            raise ValueError(f"VCF line {number}: repeated FORMAT field")
        yield Record(tuple(fields[:5]), status, tags, tuple(values), number)
