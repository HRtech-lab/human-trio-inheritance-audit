import gzip
import itertools
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from trio_audit.inheritance import evaluate
from trio_audit.inputs import read_trios

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


class TransmissionTests(unittest.TestCase):
    def test_exhaustive_three_allele_transmission(self):
        genotypes = tuple(itertools.combinations_with_replacement(range(3), 2))
        for child, father, mother in itertools.product(genotypes, repeat=3):
            result = evaluate(child, father, mother)
            first, second = child
            feasible = (first in father and second in mother) or (
                second in father and first in mother
            )
            self.assertEqual(result.state == "consistent", feasible)
            self.assertEqual(evaluate(child[::-1], father, mother), result)

    def test_origin_and_inconsistency_patterns(self):
        self.assertTrue(evaluate((0, 2), (1, 2), (0, 0)).resolved_origin)
        self.assertFalse(evaluate((0, 1), (0, 1), (0, 1)).resolved_origin)
        self.assertEqual(
            evaluate((1, 2), (1, 2), (0, 0)).state, "impossible_parental_combination"
        )
        self.assertEqual(evaluate((1, 2), (1, 1), (0, 0)).absent_alleles, (2,))

    def test_pedigree_rejects_cycles(self):
        with tempfile.TemporaryDirectory() as temp:
            pedigree = Path(temp) / "trios.tsv"
            pedigree.write_text(
                "family\tchild\tfather\tmother\nF\ta\tb\tc\nF\tb\ta\td\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "cycle"):
                read_trios(pedigree)


class CLITests(unittest.TestCase):
    def call(self, path, out, *flags):
        command = [
            sys.executable,
            "-m",
            "trio_audit.cli",
            "--vcf",
            str(path),
            "--trios",
            str(EXAMPLES / "families.tsv"),
            "--output",
            str(out),
            *flags,
        ]
        return subprocess.run(command, capture_output=True, text=True, check=False)

    def test_demo_gzip_and_denominators(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "calls.vcf.gz"
            path.write_bytes(gzip.compress((EXAMPLES / "calls.vcf").read_bytes()))
            out = Path(temp) / "audit"
            result = self.call(path, out)
            self.assertEqual(result.returncode, 0, result.stderr)
            summary = json.loads((out / "summary.json").read_text())
            self.assertEqual(summary["records"]["eligible"], 8)
            first, second = summary["trios"]
            self.assertEqual((first["assessed"], first["inconsistent"]), (5, 2))
            self.assertEqual((second["assessed"], second["inconsistent"]), (6, 0))
            self.assertEqual(second["resolved_heterozygous_origin"], 3)
            for trio in summary["trios"]:
                self.assertEqual(sum(trio["status_counts"].values()), 8)
            text = (out / "inconsistencies.tsv").read_text()
            self.assertIn("child_allele_absent_from_parents\t1", text)
            self.assertIn("impossible_parental_combination", text)
            self.assertEqual(len(text.splitlines()), 3)

    def test_quality_disabled(self):
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "audit"
            result = self.call(
                EXAMPLES / "calls.vcf", out, "--min-dp", "0", "--min-gq", "0"
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            summary = json.loads((out / "summary.json").read_text())
            self.assertEqual([trio["assessed"] for trio in summary["trios"]], [6, 7])

    def test_bad_allele_index_does_not_leave_partial_output(self):
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "bad.vcf"
            original = (EXAMPLES / "calls.vcf").read_text()
            path.write_text(original.replace("0|1:22:60", "0|4:22:60", 1))
            out = Path(temp) / "audit"
            result = self.call(path, out)
            self.assertEqual(result.returncode, 2)
            self.assertIn("outside REF/ALT", result.stderr)
            self.assertFalse(out.exists())
