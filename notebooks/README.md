# Helixory Bio Practice Notebooks

Hands-on, beginner-friendly Jupyter notebooks for learning nucleotide sequence analysis and basic FASTA quality control with **Helixory Bio** (`v0.1.0`).

All examples use **original synthetic, educational sequences** and are licensed under the repository's [MIT License](../LICENSE). Notebook tooling (`jupyterlab`, `ipykernel`) and plotting (`matplotlib`) are **optional**—`helixory-bio` itself has zero third-party runtime dependencies.

## Notebooks & Academy lessons

These notebooks complement the free lessons at [Helixory Academy](https://helixory.vercel.app/#courses). We link to Academy material rather than copying it.

| Notebook | Focus | Related Academy Lessons | Optional Packages |
| --- | --- | --- | --- |
| [`01_dna_rna_sequence_foundations.ipynb`](01_dna_rna_sequence_foundations.ipynb) | Validation, normalization, nucleotide counts, canonical-base GC%, reverse complement, coding-strand transcription, IUPAC ambiguity | [DNA Strings (`python/dna-strings`)](https://helixory.vercel.app/#courses/python/dna-strings) · [GC Functions (`python/gc-functions`)](https://helixory.vercel.app/#courses/python/gc-functions) | Jupyter only |
| [`02_fasta_qc_and_reporting.ipynb`](02_fasta_qc_and_reporting.ipynb) | FASTA format anatomy, streaming with `iter_fasta`, `qc_records`, safe CSV export with `write_qc_csv`, CLI exit codes (`0`, `1`, `2`), optional GC% chart | [Sequence Records (`bioinfo/sequence-records`)](https://helixory.vercel.app/#courses/bioinfo/sequence-records) · [Pipes & Filters (`linux/pipes-filters`)](https://helixory.vercel.app/#courses/linux/pipes-filters) | Jupyter; `matplotlib` optional for bonus chart |
| [`03_kmer_composition_and_motifs.ipynb`](03_kmer_composition_and_motifs.ipynb) | Sliding-window k-mers, ambiguous-base denominators, illustrative CpG O/E ratio, both-strand motif scanning | [Base Counting (`python/base-counting`)](https://helixory.vercel.app/#courses/python/base-counting) | Jupyter; `matplotlib` optional for bonus chart |
| [`04_six_frame_translation_and_orfs.ipynb`](04_six_frame_translation_and_orfs.ipynb) | Standard genetic code (NCBI Table 1), all 6 reading frames, simple `ATG`-to-stop ORFs, frameshifts | [Sequence Records (`bioinfo/sequence-records`)](https://helixory.vercel.app/#courses/bioinfo/sequence-records) | Jupyter only |

Ready for alignment, BLAST audits, GFF3/BED coordinates, and leak-free ML? Continue with Notebooks **05–08** in [`Helixory/bioinformatics-notebooks`](https://github.com/Helixory/bioinformatics-notebooks).

New to Git forks, remotes, or pull requests? Pair [`CONTRIBUTING.md`](../CONTRIBUTING.md) with [Git Remotes & Collaboration (`git/remotes-collaboration`)](https://helixory.vercel.app/#courses/git/remotes-collaboration).

For a step-by-step non-notebook walkthrough, start with [`docs/first-steps.md`](../docs/first-steps.md).

## Running locally

From the root of your `helixory-bio` checkout:

```bash
python -m venv .venv
# Linux/macOS/WSL: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -e .
python -m pip install jupyterlab
jupyter lab notebooks/
```

If you prefer VS Code, open either `.ipynb` file and select your `.venv` Python kernel.

## Scientific & educational caveats

- Sequence checks in `helixory-bio` are **basic alphabet and emptiness checks**. They do **not** evaluate FASTQ/Phred read quality, detect contamination, identify organisms, annotate genes, or support clinical interpretation.
- `transcribe()` is an illustrative **5′→3′ coding-strand conversion** (`T → U`), not a biological model of transcription, promoter recognition, or splicing.
- When `allow_ambiguous=True`, GC percentage uses **canonical bases only** in the denominator (`A`, `C`, `G`, `T` for DNA; `A`, `C`, `G`, `U` for RNA). Always report the denominator policy when comparing values across tools.

## Practice data provenance

- `examples/toy.fasta` — original synthetic 4-record FASTA included with `helixory-bio` v0.1.0.
- `examples/practice_panel.fasta` — original synthetic 8-record educational panel created for notebook 02 (covers GC-rich, AT-rich, balanced, IUPAC ambiguity, all-`N` undefined GC%, DNA/RNA alphabet mismatch, invalid character, and empty record cases).
