import csv
from io import StringIO
import unittest

from helixory_bio import FastaFormatError, FastaRecord, iter_fasta, qc_records, write_qc_csv


class FastaTests(unittest.TestCase):
    def test_wrapped_records_and_description(self):
        records = list(iter_fasta(StringIO(">alpha one sample\nAT GC\nGG\n\n>beta\ncc\n")))
        self.assertEqual(records, [
            FastaRecord("alpha", "one sample", "ATGCGG"),
            FastaRecord("beta", "", "cc"),
        ])

    def test_bom_crlf(self):
        self.assertEqual(list(iter_fasta(["\ufeff>r\r\n", "ATGC\r\n"])),
                         [FastaRecord("r", "", "ATGC")])

    def test_empty_records_retained(self):
        records = list(iter_fasta([">a", ">b", "ATGC", ">c"]))
        self.assertEqual([r.sequence for r in records], ["", "ATGC", ""])

    def test_duplicates_preserved(self):
        records = list(iter_fasta([">same first", "A", ">same second", "C"]))
        self.assertEqual([r.id for r in records], ["same", "same"])

    def test_no_records(self):
        with self.assertRaises(FastaFormatError):
            list(iter_fasta(["", " "]))

    def test_missing_id(self):
        with self.assertRaisesRegex(FastaFormatError, "line 3"):
            list(iter_fasta([">a", "ATGC", "> "]))

    def test_sequence_before_header(self):
        with self.assertRaisesRegex(FastaFormatError, "line 1"):
            list(iter_fasta(["ATGC", ">a"]))

    def test_string_requires_splitlines(self):
        with self.assertRaises(TypeError):
            list(iter_fasta(">a\nATGC"))

    def test_is_lazy(self):
        def lines():
            yield ">a"
            yield "AT"
            yield ">b"
            raise AssertionError("parser read too far")
        first = next(iter_fasta(lines()))
        self.assertEqual(first, FastaRecord("a", "", "AT"))


class QCTests(unittest.TestCase):
    def setUp(self):
        self.records = [
            FastaRecord("a", "", "ATGC"),
            FastaRecord("b", "", "ACGN"),
            FastaRecord("c", "", "AX"),
            FastaRecord("d", "", ""),
            FastaRecord("a", "", "NN"),
        ]

    def test_strict_preserves_failures(self):
        rows = list(qc_records(self.records))
        self.assertEqual([r.status for r in rows], ["pass", "fail", "fail", "fail", "fail"])
        self.assertEqual([r.record_number for r in rows], [1, 2, 3, 4, 5])
        self.assertEqual(rows[-1].id, "a")
        self.assertEqual(rows[3].reason, "empty sequence")
        self.assertEqual(rows[2].length, 2)
        self.assertIsNone(rows[2].gc_percent)

    def test_ambiguity_review(self):
        rows = list(qc_records(self.records, allow_ambiguous=True))
        self.assertEqual([r.status for r in rows], ["pass", "review", "fail", "fail", "review"])
        self.assertIsNone(rows[-1].gc_percent)
        self.assertEqual(rows[-1].ambiguous_count, 2)
        self.assertEqual(rows[1].canonical_length, 3)

    def test_rna_qc(self):
        rows = list(qc_records([FastaRecord("r", "", "AUGC")], molecule="rna"))
        self.assertEqual(rows[0].status, "pass")
        self.assertEqual(rows[0].gc_percent, 50)

    def test_csv_exact_columns_and_rounding(self):
        stream = StringIO()
        self.assertEqual(write_qc_csv(qc_records(self.records, allow_ambiguous=True), stream), (5, 2))
        rows = list(csv.DictReader(StringIO(stream.getvalue())))
        self.assertEqual(list(rows[0]), [
            "record_number", "id", "length", "canonical_length",
            "ambiguous_count", "gc_percent", "status", "reason",
        ])
        self.assertEqual(rows[0]["gc_percent"], "50.00")
        self.assertEqual(rows[1]["gc_percent"], "66.67")
        self.assertEqual(rows[2]["gc_percent"], "")
        self.assertEqual(rows[4]["gc_percent"], "")

    def test_formula_id_escaped_in_export_only(self):
        record = FastaRecord("=1+1", "", "A")
        row = next(qc_records([record]))
        self.assertEqual(row.id, "=1+1")
        stream = StringIO()
        write_qc_csv([row], stream)
        self.assertEqual(next(csv.DictReader(StringIO(stream.getvalue())))["id"], "'=1+1")

    def test_invalid_molecule_even_if_no_records(self):
        with self.assertRaises(ValueError):
            list(qc_records([], molecule="protein"))
