# Helixory Bio

**Small, transparent nucleotide analysis tools for learners and researchers.**

Helixory Bio is an early-stage, dependency-free Python library and command-line toolkit from [Helixory](https://github.com/Helixory). It introduces biological sequence analysis using clear operations that can be combined into reproducible workflows.

## Learn and contribute

- [Beginner tutorial](docs/first-steps.md) — one command or concept at a time, with expected results and practice.
- [Practice notebooks](notebooks/README.md) — interactive Jupyter notebooks using original synthetic examples (optional Jupyter dependency).
- [API and CLI reference](docs/reference.md) — inputs, outputs, error handling and report fields.
- [Helixory Academy](https://helixory.vercel.app/#courses) — companion lessons in Python ([DNA strings](https://helixory.vercel.app/#courses/python/dna-strings), [GC functions](https://helixory.vercel.app/#courses/python/gc-functions)), [sequence records](https://helixory.vercel.app/#courses/bioinfo/sequence-records), [Linux pipes & filters](https://helixory.vercel.app/#courses/linux/pipes-filters), and [Git remotes & collaboration](https://helixory.vercel.app/#courses/git/remotes-collaboration).
- [Contributing](CONTRIBUTING.md) — make a focused change and run the tests.
- [MIT license](LICENSE).

## Quick start

Requires Python 3.10 or newer. Install from the repository checkout (the package is not yet published on PyPI):

```bash
git clone https://github.com/Helixory/helixory-bio.git
cd helixory-bio
python -m venv .venv
```

Activate the environment in your shell, for example `source .venv/bin/activate` on Linux/macOS/WSL or `.venv\Scripts\Activate.ps1` in Windows PowerShell, then:

```bash
python -m pip install .
helixory-bio --help
```

Alternatively, use `python -m helixory_bio --help` inside the environment. No internet access is required to analyze sequences once installed.

## Python API

```python
from helixory_bio import gc_content, reverse_complement, transcribe

dna = "ATGCGC"
print(gc_content(dna))          # 66.66666666666667
print(reverse_complement(dna))  # GCGCAT
print(transcribe(dna))          # AUGCGC
```

Each function accepts a sequence string and checks it before calculating.

| Function | Purpose |
| --- | --- |
| `validate_sequence(sequence)` | Returns normalized, valid sequence; raises `SequenceError` otherwise |
| `sequence_stats(sequence)` | Length, nucleotide counts, ambiguity count and GC percentage |
| `gc_content(sequence)` | GC percentage (0–100), not a fraction |
| `reverse_complement(sequence)` | Reverse and complement DNA or RNA |
| `transcribe(sequence)` | Convert 5′→3′ coding-strand DNA to RNA with T → U |
| `iter_fasta(lines)` | Stream FASTA records from an open text file or sequence of lines |
| `qc_records(records)` | Stream basic per-record alphabet checks |
| `write_qc_csv(rows, output)` | Write CSV to an open text stream |

For RNA, pass `molecule="rna"` (except `transcribe`, which takes DNA).

```python
from helixory_bio import sequence_stats

result = sequence_stats("AUGCNN", molecule="rna", allow_ambiguous=True)
print(result.canonical_length)  # 4
print(result.ambiguous_count)   # 2
print(result.gc_percent)        # 50.0
```

### Scientific assumptions

- Whitespace is removed and ASCII letters are normalized to uppercase. Empty input, unsupported symbols and gaps fail validation.
- DNA uses A/C/G/T; RNA uses A/C/G/U. The default is strict. `allow_ambiguous=True` accepts IUPAC codes R, Y, S, W, K, M, B, D, H, V and N.
- GC percentage is `100 × (G + C) / number_of_canonical_bases`. When ambiguity is allowed, ambiguous bases are excluded from the denominator and counted separately. If no canonical bases remain, the percentage is undefined (`None` in Python, JSON `null`, blank in CSV). This policy may differ from other tools; report the denominator when comparing values.
- Reverse complements handle ambiguity using their IUPAC complements. Transcription is an illustrative coding-strand conversion, not a model of transcription or splicing.
- All computations are local. This toolkit does not identify organisms, infer gene function, evaluate FASTQ/Phred scores, detect contamination or assess clinical significance.

## Command line

```bash
helixory-bio validate ATGC
helixory-bio stats ATGCGC
helixory-bio revcomp ATGCGC
helixory-bio transcribe ATGC
helixory-bio stats AUGCNN --molecule rna --allow-ambiguous
```

The command `helixory-bio stats ATGC` returns JSON:

```json
{
  "molecule": "dna",
  "length": 4,
  "canonical_length": 4,
  "ambiguous_count": 0,
  "counts": {"A": 1, "C": 1, "G": 1, "T": 1},
  "gc_percent": 50.0
}
```

## FASTA quality-control report

Try the included, original synthetic FASTA file:

```bash
helixory-bio fasta-qc examples/toy.fasta --allow-ambiguous -o qc.csv
```

The input deliberately contains invalid and empty sequences, so this command creates a report and exits with status 1. Example output:

| ID | Length | Canonical | Ambiguous | GC % | Status |
| --- | ---: | ---: | ---: | ---: | --- |
| toy_alpha | 8 | 8 | 0 | 75.00 | pass |
| toy_beta | 4 | 3 | 1 | 66.67 | review |
| toy_gamma | 4 | — | — | — | fail |
| toy_delta | 0 | — | — | — | fail |

The CSV includes the record number and reason for review/failure. Every record remains in input order, including duplicate IDs. Cells that could be interpreted as spreadsheet formulas are apostrophe-prefixed for safer CSV opening; raw IDs remain unchanged in the Python API. Use a new, nonexistent output file path, or omit `-o` to write CSV to stdout. Existing files are not overwritten; malformed FASTA structure is rejected before writing a report.

| Exit code | Meaning |
| --- | --- |
| 0 | Command succeeded; FASTA records passed or had explicitly permitted ambiguity |
| 1 | FASTA report produced with one or more failed sequence records |
| 2 | Invalid direct sequence, malformed FASTA, argument error or I/O failure |

A `pass` is only an alphabet/emptiness check, not evidence of biological validity or experimental quality.

### Use the report API

```python
from helixory_bio import iter_fasta, qc_records, write_qc_csv

with open("examples/toy.fasta", encoding="utf-8") as source:
    with open("my_qc.csv", "x", encoding="utf-8", newline="") as output:
        total, failed = write_qc_csv(
            qc_records(iter_fasta(source), allow_ambiguous=True), output
        )
print(total, failed)  # 4 2
```

## Development

The library has no third-party runtime dependencies. Install locally and run the standard-library test suite. The [GitHub Actions workflow](.github/workflows/ci.yml) also runs tests on Python 3.10, 3.12 and 3.13.

```bash
python -m pip install -e .
python -m unittest discover -s tests -v
```

## Roadmap

- v0.1: core DNA/RNA sequence operations, FASTA parser, basic QC CSV and CLI.
- Future ideas: compressed FASTA input, more reporting formats, educational notebooks, sequence k-mer summaries and performance benchmarking.

Contributions are welcome, especially clear bug reports, small tests and improvements to beginner instructions. See [Helixory's contributing guide](https://github.com/Helixory/.github/blob/main/CONTRIBUTING.md).

MIT-licensed educational/research software. Not validated for clinical use.
