# First steps with Helixory Bio

**Level:** beginner. You only need a terminal, Git and Python 3.10 or later.
No prior knowledge of bioinformatics packages is required. All examples use
short synthetic sequences.

By the end, you will count bases, calculate GC percentage, produce a reverse
complement and interpret a basic FASTA quality-control report.

## 1. Get the source

Open a terminal and run these commands one at a time.

```bash
git clone https://github.com/Helixory/helixory-bio.git
cd helixory-bio
python --version
```

Check that Python is at least 3.10. If your system uses `python3` rather than
`python`, use `python3` for the Python commands below.

Create an isolated environment:

```bash
python -m venv .venv
```

A virtual environment keeps the toolkit separate from other Python projects.

## 2. Activate the environment

Choose **one** command for your terminal.

Linux, macOS or WSL:

```bash
source .venv/bin/activate
```

Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

If activation is restricted, use the environment's Python directly
(`.venv\Scripts\python.exe` in PowerShell or `.venv/bin/python` in a POSIX
shell) and run the CLI with `python -m helixory_bio` using that executable.

## 3. Install and check your toolkit

```bash
python -m pip install .
helixory-bio --version
```

Expected result: `helixory-bio 0.1.0`.

The package is installed from your checkout. It has no third-party runtime
dependencies; installation may need the Python build tools. The analysis
commands themselves work offline.

## 4. Start with one DNA sequence

DNA is represented as text using A, C, G and T. Begin with `ATGCGC`.

```bash
helixory-bio validate ATGCGC
```

Expected result: `Valid DNA sequence (6 bases).`

Next, count the bases:

```bash
helixory-bio stats ATGCGC
```

| Base | Count |
| --- | ---: |
| A | 1 |
| T | 1 |
| G | 2 |
| C | 2 |

The output is JSON. Look at `length`, `counts` and `gc_percent` first.

GC percentage tells us what fraction of the known bases are G or C:

`GC% = 100 × (G + C) / number of canonical bases`

Here, (2 + 2) / 6 × 100 = approximately 66.67%.

**Checkpoint:** What would the GC percentage of `AATT` be? Try running
`helixory-bio stats AATT`. The answer is 0%.

## 5. Transform a sequence

A reverse complement first replaces each base with its partner (A ↔ T,
C ↔ G in DNA), then reverses the order.

```bash
helixory-bio revcomp ATGC
```

Expected result: `GCAT`.

For an illustrative coding-strand DNA-to-RNA conversion:

```bash
helixory-bio transcribe ATGC
```

Expected result: `AUGC`. This is a T → U conversion, not a simulator of
transcription, strand selection, splicing or protein translation.

## 6. Recognize uncertain bases

Real sequence files can contain uncertainty codes such as N. Strict mode
rejects them. Explicitly opt in when appropriate:

```bash
helixory-bio stats ACGN --allow-ambiguous
```

The sequence contains four positions, three known bases and one uncertain
base. GC percentage is 2 / 3 × 100 ≈ 66.67%, not 2 / 4. Helixory Bio
excludes ambiguous positions from this denominator.

For RNA use `--molecule rna`:

```bash
helixory-bio stats AUGC --molecule rna
```

If every base is ambiguous, the GC percentage is undefined (`null` in
JSON). An undefined value is not zero.

## 7. Work with a FASTA file

FASTA stores a header beginning with `>`, followed by one or more lines of
sequence. Multiple records can be in a single file.

Open [the included synthetic example](../examples/toy.fasta). From the
repository root, run:

```bash
helixory-bio fasta-qc examples/toy.fasta --allow-ambiguous -o qc.csv
```

Open the new `qc.csv` file in a text editor or spreadsheet. The expected
summary is:

| Record | Length | GC % | Status |
| --- | ---: | ---: | --- |
| toy_alpha | 8 | 75.00 | pass |
| toy_beta | 4 | 66.67 | review |
| toy_gamma | 4 | undefined | fail |
| toy_delta | 0 | undefined | fail |

- **Pass:** the sequence is nonempty and contains canonical bases only.
- **Review:** the sequence has allowed ambiguity.
- **Fail:** the sequence is empty or contains an unsupported character.

Two deliberately bad records remain in the report. The CLI prints
`Records: 4; failed: 2.` to standard error and returns exit code 1. This is
expected for this exercise, not a broken installation.

The report does not overwrite any existing file. Use a new output filename
if you repeat the command. These flags are basic alphabet/emptiness checks —
not evidence of sequencing accuracy or biological quality.

## 8. Use the same operations in Python

Create a new file called `my_first_analysis.py` in the repository root.
Start with just these three lines:

```python
from helixory_bio import gc_content

print(round(gc_content("ATGCGC"), 2))
```

Run it:

```bash
python my_first_analysis.py
```

Expected result: `66.67`.

Try a different sequence, then import and call `reverse_complement` or
`sequence_stats`. The [API and CLI reference](reference.md) explains their
inputs and results.

## Practice

1. Which base alphabet should you choose for `AUGC`?
2. What does the reverse complement of `AAAA` look like?
3. Why does `NNNN` have an undefined GC percentage with ambiguity enabled?
4. Run the same FASTA file without `--allow-ambiguous` using a different
   output name. Which record changes status?

**Answers:** 1. RNA. 2. TTTT. 3. No canonical bases are known.
4. toy_beta changes from review to fail; the other statuses stay the same.
