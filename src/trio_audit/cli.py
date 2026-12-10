"""Command-line entry point for the human trio inheritance audit."""

import argparse
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .audit import audit
from .inputs import read_trios


def markdown(summary: dict) -> str:
    eligible = summary["records"].get("eligible", 0)
    lines = [
        "# Human Trio Inheritance Audit",
        "",
        f"{eligible:,} eligible autosomal variant records per trio",
        "",
        "| Trio | Assessed | Inconsistent | Inconsistency rate | Resolved origin |",
        "| --- | ---: | ---: | ---: | ---: |",
    ]
    for index, row in enumerate(summary["trios"], 1):
        rate = row["inconsistency_rate"]
        display = "Unavailable" if rate is None else f"{rate:.2%}"
        lines.append(
            f"| {index} | {row['assessed']:,} | {row['inconsistent']:,} | {display} | "
            f"{row['resolved_heterozygous_origin']:,} |"
        )
    lines.extend(
        (
            "",
            "Trio numbers follow pedigree order. The JSON summary includes identifiers "
            "and exclusion counts. Resolved origin counts heterozygous child genotypes "
            "with a unique parental assignment.",
            "",
        )
    )
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="trio-audit", description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True, help="sampled VCF or VCF.gz")
    parser.add_argument(
        "--trios", type=Path, required=True, help="trio definitions in TSV format"
    )
    parser.add_argument(
        "--output", type=Path, required=True, help="new output directory"
    )
    parser.add_argument(
        "--min-dp", type=int, default=8, help="minimum sample DP [8]; 0 disables"
    )
    parser.add_argument(
        "--min-gq", type=int, default=20, help="minimum sample GQ [20]; 0 disables"
    )
    args = parser.parse_args(argv)
    if min(args.min_dp, args.min_gq) < 0:
        parser.error("DP and GQ thresholds must be non-negative")
    output = args.output.absolute()
    if output.exists() or output.is_symlink():
        parser.error(f"output already exists: {output}")
    try:
        trios = read_trios(args.trios)
        with TemporaryDirectory(prefix=".trio-audit-", dir=output.parent) as temp:
            stage = Path(temp) / "result"
            stage.mkdir()
            summary = audit(args.vcf, trios, args.min_dp, args.min_gq, stage)
            (stage / "summary.json").write_text(
                json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                encoding="utf-8",
            )
            (stage / "report.md").write_text(markdown(summary), encoding="utf-8")
            stage.rename(output)
    except (OSError, ValueError, EOFError, csv.Error) as error:
        parser.exit(2, f"trio-audit: {error}\n")
    print(output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
