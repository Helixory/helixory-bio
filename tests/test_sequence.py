import unittest

from helixory_bio import (
    SequenceError, gc_content, normalize_sequence, reverse_complement,
    sequence_stats, transcribe, validate_sequence,
)


class SequenceTests(unittest.TestCase):
    def test_normalizes_case_whitespace(self):
        self.assertEqual(normalize_sequence("at g\tc\n"), "ATGC")
        self.assertEqual(validate_sequence("at\ngc"), "ATGC")

    def test_dna_counts(self):
        stats = sequence_stats("ATGCGC")
        self.assertEqual(stats.length, 6)
        self.assertEqual(stats.counts, {"A": 1, "C": 2, "G": 2, "T": 1})
        self.assertEqual(stats.canonical_length, 6)
        self.assertEqual(stats.ambiguous_count, 0)
        self.assertAlmostEqual(stats.gc_percent, 100 * 4 / 6)

    def test_gc_extremes(self):
        self.assertEqual(gc_content("AATT"), 0)
        self.assertEqual(gc_content("GCGC"), 100)
        self.assertEqual(gc_content("ATGC"), 50)

    def test_rna(self):
        self.assertEqual(validate_sequence("auGC", molecule="rna"), "AUGC")
        self.assertEqual(gc_content("AUGC", molecule="rna"), 50)

    def test_wrong_alphabet_rejected(self):
        for seq, molecule in [("ATGC", "rna"), ("AUGC", "dna"), ("AT-X", "dna")]:
            with self.subTest(sequence=seq, molecule=molecule):
                with self.assertRaises(SequenceError):
                    validate_sequence(seq, molecule=molecule)

    def test_blank_is_invalid(self):
        for seq in ["", " \n\t"]:
            with self.subTest(seq=seq):
                with self.assertRaises(SequenceError):
                    gc_content(seq)

    def test_ambiguity_opt_in(self):
        with self.assertRaises(SequenceError):
            sequence_stats("ACGN")
        stats = sequence_stats("ACGN", allow_ambiguous=True)
        self.assertAlmostEqual(stats.gc_percent, 200 / 3)
        self.assertEqual(stats.canonical_length, 3)
        self.assertEqual(stats.ambiguous_count, 1)
        self.assertEqual(stats.counts["N"], 1)

    def test_all_ambiguous_gc_undefined(self):
        stats = sequence_stats("NNRY", allow_ambiguous=True)
        self.assertEqual(stats.canonical_length, 0)
        self.assertEqual(stats.ambiguous_count, 4)
        self.assertIsNone(stats.gc_percent)

    def test_iupac_codes(self):
        self.assertEqual(
            validate_sequence("acgtryswkmbdhvn", allow_ambiguous=True),
            "ACGTRYSWKMBDHVN",
        )
        self.assertEqual(
            reverse_complement("ACGTRYSWKMBDHVN", allow_ambiguous=True),
            "NBDHVKMWSRYACGT",
        )

    def test_dna_reverse_complement(self):
        self.assertEqual(reverse_complement("ATGCGC"), "GCGCAT")

    def test_rna_reverse_complement(self):
        self.assertEqual(reverse_complement("AUGC", molecule="rna"), "GCAU")
        self.assertEqual(
            reverse_complement("AUGR", molecule="rna", allow_ambiguous=True),
            "YCAU",
        )

    def test_reverse_complement_is_involution(self):
        for molecule, seq in [("dna", "ACGTRYSWKMBDHVN"), ("rna", "ACGURYSWKMBDHVN")]:
            with self.subTest(molecule=molecule):
                first = reverse_complement(seq, molecule=molecule, allow_ambiguous=True)
                self.assertEqual(
                    reverse_complement(first, molecule=molecule, allow_ambiguous=True), seq
                )

    def test_transcription(self):
        self.assertEqual(transcribe("ATGCGC"), "AUGCGC")
        self.assertEqual(transcribe("ATGN", allow_ambiguous=True), "AUGN")
        with self.assertRaises(SequenceError):
            transcribe("AUGC")

    def test_non_ascii_symbols_rejected(self):
        for seq in ["ATGß", "ATGſ", "ＡTGC", "ATG🙂"]:
            with self.subTest(seq=seq):
                with self.assertRaises(SequenceError):
                    validate_sequence(seq, allow_ambiguous=True)

    def test_invalid_molecule(self):
        with self.assertRaises(ValueError):
            validate_sequence("ATGC", molecule="protein")

    def test_non_string(self):
        with self.assertRaises(TypeError):
            validate_sequence(None)
