"""Regression tests for the shipped FASTA example used in the documentation."""

import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from helixory_bio import iter_fasta, qc_records

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "toy.fasta"
EXPECTED_IDS = ["toy_alpha", "toy_beta", "toy_gamma", "toy_delta"]


class ShippedExampleTests(unittest.TestCase):
    def test_documented_permissive_report(self):
        with TemporaryDirectory() as directory:
            report = Path(directory) / "qc.csv"
            process = subprocess.run(
                [
                    sys.executable, "-m", "helixory_bio", "fasta-qc",
                    str(EXAMPLE), "--allow-ambiguous", "-o", str(report),
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(process.returncode, 1, process.stderr)
            self.assertEqual(process.stdout, "")
            self.assertEqual(process.stderr.strip(), "Records: 4; failed: 2.")
            with report.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([row["id"] for row in rows], EXPECTED_IDS)
            self.assertEqual([row["record_number"] for row in rows], ["1", "2", "3", "4"])
            self.assertEqual([row["length"] for row in rows], ["8", "4", "4", "0"])
            self.assertEqual([row["canonical_length"] for row in rows], ["8", "3", "", ""])
            self.assertEqual([row["ambiguous_count"] for row in rows], ["0", "1", "", ""])
            self.assertEqual([row["gc_percent"] for row in rows], ["75.00", "66.67", "", ""])
            self.assertEqual([row["status"] for row in rows], ["pass", "review", "fail", "fail"])
            self.assertTrue(rows[1]["reason"])
            self.assertTrue(rows[2]["reason"])
            self.assertEqual(rows[3]["reason"], "empty sequence")

    def test_documented_strict_practice(self):
        with EXAMPLE.open(encoding="utf-8") as stream:
            rows = list(qc_records(iter_fasta(stream)))
        self.assertEqual([row.id for row in rows], EXPECTED_IDS)
        self.assertEqual([row.status for row in rows], ["pass", "fail", "fail", "fail"])
        self.assertAlmostEqual(rows[0].gc_percent, 75.0)
        self.assertTrue(all(row.gc_percent is None for row in rows[1:]))

    def test_shipped_example_never_overwrites_report(self):
        with TemporaryDirectory() as directory:
            report = Path(directory) / "qc.csv"
            existing = b"my important report\n"
            report.write_bytes(existing)
            process = subprocess.run(
                [
                    sys.executable, "-m", "helixory_bio", "fasta-qc",
                    str(EXAMPLE), "--allow-ambiguous", "-o", str(report),
                ],
                cwd=ROOT, capture_output=True, text=True,
            )
            self.assertEqual(process.returncode, 2, process.stderr)
            self.assertIn("output already exists", process.stderr)
            self.assertEqual(report.read_bytes(), existing)


if __name__ == "__main__":
    unittest.main()
