import contextlib
import csv
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from helixory_bio.cli import main


def invoke(*args):
    stdout, stderr = StringIO(), StringIO()
    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
        try:
            code = main(args)
        except SystemExit as error:
            code = error.code
    return code, stdout.getvalue(), stderr.getvalue()


class CLITests(unittest.TestCase):
    def test_cli_help_and_version(self):
        code, output, _ = invoke("--help")
        self.assertEqual(code, 0)
        self.assertIn("fasta-qc", output)
        self.assertEqual(invoke("--version")[:2], (0, "helixory-bio 0.1.0\n"))

    def test_cli_stats_json(self):
        code, output, errors = invoke("stats", "ATGC")
        self.assertEqual((code, errors), (0, ""))
        self.assertEqual(json.loads(output)["gc_percent"], 50.0)

    def test_cli_undefined_json_null(self):
        code, output, _ = invoke("stats", "NN", "--allow-ambiguous")
        self.assertEqual(code, 0)
        self.assertIsNone(json.loads(output)["gc_percent"])

    def test_cli_validation(self):
        self.assertEqual(invoke("validate", "AUGC", "--molecule", "rna")[:2],
                         (0, "Valid RNA sequence (4 bases).\n"))

    def test_cli_bad_sequence_is_clear_error(self):
        code, output, errors = invoke("stats", "ATGX")
        self.assertEqual(code, 2)
        self.assertEqual(output, "")
        self.assertIn("invalid DNA character", errors)

    def test_cli_transform(self):
        self.assertEqual(invoke("revcomp", "ATGC")[:2], (0, "GCAT\n"))
        self.assertEqual(invoke("transcribe", "ATGC")[:2], (0, "AUGC\n"))

    def test_cli_bad_molecule(self):
        code, _, errors = invoke("stats", "ATGC", "--molecule", "protein")
        self.assertEqual(code, 2)
        self.assertIn("invalid choice", errors)

    def test_cli_file_report_and_failed_exit(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "test.fa"
            target = Path(directory) / "qc.csv"
            source.write_text(">a\nATGC\n>b\nATGN\n>c\nATGX\n", encoding="utf-8")
            code, output, errors = invoke(
                "fasta-qc", str(source), "-o", str(target), "--allow-ambiguous"
            )
            self.assertEqual(code, 1)
            self.assertEqual(output, "")
            self.assertIn("Records: 3; failed: 1.", errors)
            with target.open(newline="") as file:
                rows = list(csv.DictReader(file))
            self.assertEqual([r["status"] for r in rows], ["pass", "review", "fail"])

    def test_cli_stdout_csv_clean(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "test.fa"
            source.write_text(">a\nATGC\n", encoding="utf-8")
            code, output, errors = invoke("fasta-qc", str(source))
            self.assertEqual(code, 0)
            self.assertIn("Records: 1; failed: 0.", errors)
            self.assertEqual(next(csv.DictReader(StringIO(output)))["id"], "a")

    def test_cli_malformed_fasta_no_partial_report(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "test.fa"
            target = Path(directory) / "qc.csv"
            source.write_text(">ok\nATGC\n>bad\nA\n>\n", encoding="utf-8")
            code, output, errors = invoke("fasta-qc", str(source), "-o", str(target))
            self.assertEqual(code, 2)
            self.assertEqual(output, "")
            self.assertIn("missing FASTA identifier", errors)
            self.assertFalse(target.exists())

    def test_cli_no_overwrite(self):
        with TemporaryDirectory() as directory:
            source = Path(directory) / "test.fa"
            source.write_text(">a\nATGC\n", encoding="utf-8")
            self.assertEqual(invoke("fasta-qc", str(source), "-o", str(source))[0], 2)
            self.assertEqual(source.read_text(), ">a\nATGC\n")

    def test_cli_missing_file(self):
        with TemporaryDirectory() as directory:
            code, _, errors = invoke("fasta-qc", str(Path(directory) / "absent.fa"))
            self.assertEqual(code, 2)
            self.assertIn("helixory-bio:", errors)

    def test_module_entrypoint(self):
        result = subprocess.run(
            [sys.executable, "-m", "helixory_bio", "revcomp", "ATGC"],
            capture_output=True, text=True, check=True,
        )
        self.assertEqual(result.stdout, "GCAT\n")
