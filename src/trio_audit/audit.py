"""Quality gating, transmission accounting and reports."""

import csv
from collections import Counter
from dataclasses import asdict, dataclass
from pathlib import Path
from re import fullmatch, split

from .inheritance import Alleles, evaluate
from .inputs import Record, Trio, open_vcf, read_header, records

STATES = (
    "consistent",
    "child_allele_absent_from_parents",
    "impossible_parental_combination",
    "missing_genotype",
    "non_diploid_genotype",
    "quality_unavailable",
    "low_quality",
)


@dataclass(frozen=True)
class Call:
    genotype: str
    alleles: Alleles | None
    reason: str


def genotype(raw: str, record: Record, min_dp: int, min_gq: int) -> Call:
    fields = raw.split(":")
    if len(fields) > len(record.format_field):
        raise ValueError(
            f"VCF line {record.line_number}: sample has extra FORMAT values"
        )
    tags = dict(zip(record.format_field, fields))
    gt = tags.get("GT", ".")
    alleles = split(r"[/|]", gt)
    if any(not fullmatch(r"[0-9]+|\.", value) for value in alleles):
        raise ValueError(f"VCF line {record.line_number}: invalid genotype {gt!r}")
    if "." in alleles:
        return Call(gt, None, "missing_genotype")
    indices = tuple(map(int, alleles))
    if any(index >= record.allele_count for index in indices):
        raise ValueError(
            f"VCF line {record.line_number}: genotype allele outside REF/ALT"
        )
    if len(indices) != 2:
        return Call(gt, None, "non_diploid_genotype")

    missing_quality = False
    low_quality = False
    for key, minimum in (("DP", min_dp), ("GQ", min_gq)):
        if minimum == 0:
            continue
        value = tags.get(key, ".")
        if value == ".":
            missing_quality = True
        elif not fullmatch(r"[0-9]+", value):
            raise ValueError(f"VCF line {record.line_number}: invalid {key} value")
        elif int(value) < minimum:
            low_quality = True
    if missing_quality:
        return Call(gt, None, "quality_unavailable")
    if low_quality:
        return Call(gt, None, "low_quality")
    return Call(gt, (indices[0], indices[1]), "")


def audit(
    vcf_path: Path, trios: list[Trio], min_dp: int, min_gq: int, output: Path
) -> dict:
    sums = [Counter(dict.fromkeys(STATES, 0)) for _ in trios]
    exclusions = [Counter() for _ in trios]
    site_counts: Counter = Counter()
    with (
        open_vcf(vcf_path) as source,
        (output / "inconsistencies.tsv").open(
            "w", newline="", encoding="utf-8"
        ) as errors,
    ):
        samples, first_line = read_header(source)
        column = {name: i for i, name in enumerate(samples)}
        requested = sorted({name for trio in trios for name in trio.samples()})
        if missing := set(requested).difference(column):
            raise ValueError(
                "pedigree sample(s) absent from VCF: " + ", ".join(sorted(missing))
            )
        writer = csv.writer(errors, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "chrom",
                "position",
                "id",
                "ref",
                "alt",
                "family",
                "child",
                "father",
                "mother",
                "child_gt",
                "father_gt",
                "mother_gt",
                "pattern",
                "absent_allele_indices",
            )
        )
        for record in records(source, len(samples), first_line):
            site_counts[record.status] += 1
            if record.status != "eligible":
                continue
            calls = {
                name: genotype(record.samples[column[name]], record, min_dp, min_gq)
                for name in requested
            }
            for index, trio in enumerate(trios):
                trio_calls = [calls[name] for name in trio.samples()]
                reasons = {call.reason for call in trio_calls if call.reason}
                if reasons:
                    exclusions[index].update(reasons)
                    # Count one primary exclusion per trio and record.
                    reason = next(state for state in STATES if state in reasons)
                    sums[index][reason] += 1
                    continue
                child, father, mother = (call.alleles for call in trio_calls)
                assert child is not None and father is not None and mother is not None
                result = evaluate(child, father, mother)
                sums[index][result.state] += 1
                if result.resolved_origin:
                    sums[index]["resolved_heterozygous_origin"] += 1
                if result.state != "consistent":
                    writer.writerow(
                        (
                            *record.key,
                            trio.family,
                            *trio.samples(),
                            *(call.genotype for call in trio_calls),
                            result.state,
                            ",".join(map(str, result.absent_alleles)) or ".",
                        )
                    )

    summary = {
        "thresholds": {"min_dp": min_dp, "min_gq": min_gq},
        "records": dict(sorted(site_counts.items())),
        "trios": [],
    }
    for trio, counts, reasons in zip(trios, sums, exclusions):
        discordant = sum(counts[state] for state in STATES[1:3])
        assessed = counts["consistent"] + discordant
        summary["trios"].append(
            {
                **asdict(trio),
                "assessed": assessed,
                "inconsistent": discordant,
                "inconsistency_rate": discordant / assessed if assessed else None,
                "resolved_heterozygous_origin": counts["resolved_heterozygous_origin"],
                "status_counts": {state: counts[state] for state in STATES},
                "all_exclusion_reasons": dict(sorted(reasons.items())),
            }
        )
    return summary
