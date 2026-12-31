# Helixory Bio v0.1 reference

## Python API

Import functions directly from `helixory_bio`. Sequences are strings. For
functions with a molecule parameter, the default is `molecule="dna"` and
`molecule="rna"` is the alternative. Where supported,
`allow_ambiguous=False` is the default.

| Function | Return value |
| --- | --- |
| `normalize_sequence(sequence)` | String without whitespace, with ASCII letters uppercased; this is **not validation**. |
| `validate_sequence(sequence, *, molecule, allow_ambiguous)` | Normalized, nonempty sequence or a `SequenceError`. |
| `sequence_stats(sequence, *, molecule, allow_ambiguous)` | `SequenceStats` containing molecule, length, canonical_length, ambiguous_count, counts and gc_percent. |
| `gc_content(sequence, *, molecule, allow_ambiguous)` | GC percentage as a float (0–100), or `None` if no canonical bases remain. |
| `reverse_complement(sequence, *, molecule, allow_ambiguous)` | Reverse-complement sequence string. |
| `transcribe(sequence, *, allow_ambiguous)` | Validated coding-strand DNA with T replaced by U. |
| `iter_fasta(lines)` | Iterator of `FastaRecord(id, description, sequence)`; accepts an iterable of text lines or an open text stream, not a whole string. |
| `qc_records(records, *, molecule, allow_ambiguous)` | Iterator of `QCRow` values preserving record order and duplicate IDs. |
| `write_qc_csv(rows, output)` | Writes rows to an open text stream and returns `(total, failed)`; open files with `newline=""`. |

The `counts` mapping in `SequenceStats` always includes the four canonical
bases, even with zero counts, and includes ambiguity symbols only if observed.
Length includes ambiguous positions after whitespace removal. GC percentage
uses canonical positions only, with no fractional allocation of ambiguous
bases. Strict DNA rejects U; strict RNA rejects T. Accepted optional
ambiguity codes are R, Y, S, W, K, M, B, D, H, V, N. Gaps are unsupported.

Invalid or empty sequences raise `SequenceError` (a `ValueError` subclass).
An unsupported molecule raises `ValueError`; a non-string sequence raises
`TypeError`. Structural FASTA errors, such as sequence text before a header,
raise `FastaFormatError`. Empty sequence records are retained for QC rather
than treated as structural errors.

## CLI

Use `helixory-bio --help` or `helixory-bio COMMAND --help` for options.

| Command | Output |
| --- | --- |
| `validate SEQUENCE` | Human-readable validation message |
| `stats SEQUENCE` | JSON sequence statistics |
| `revcomp SEQUENCE` | Reverse-complement sequence |
| `transcribe SEQUENCE` | Coding-strand RNA sequence |
| `fasta-qc INPUT` | CSV to standard output, or to a new path using `-o PATH` |

All commands support `--allow-ambiguous`; all except `transcribe` also accept
`--molecule dna\|rna`. Input FASTA files must be plain UTF-8 text; gzip and
FASTQ are not supported. Quote sequences that contain whitespace.

| Exit code | Meaning |
| --- | --- |
| 0 | Operation succeeded; a QC report has no failed rows. Review rows are permitted. |
| 1 | QC report was written and contains one or more failed rows. |
| 2 | Invalid arguments, invalid direct sequence, malformed FASTA or I/O/encoding error. |

CSV is written only after the complete FASTA structure has been parsed.
Existing files are never overwritten. Other I/O errors may still interrupt
the write.

## QC report fields

| Field | Meaning |
| --- | --- |
| record_number | One-based position in the original FASTA |
| id | Header's first token; duplicate identifiers retained |
| length | Number of non-whitespace positions |
| canonical_length | Count of known bases; blank for failed rows |
| ambiguous_count | Count of permitted ambiguity positions; blank for failed rows |
| gc_percent | GC percentage rounded to two decimals for CSV; blank when undefined or failed |
| status | pass, review or fail |
| reason | Explanation for review or failure; blank for pass |

The Python API retains raw IDs. IDs that could be interpreted as formulas in
common spreadsheet clients are apostrophe-prefixed in CSV. The raw report
API is preferable for workflows that must preserve exact identifiers.

This is an educational sequence-alphabet toolkit, not a FASTQ quality scorer,
contamination detector, functional annotation system or clinical tool.
