"""Command line interface for Helixory Bio."""

import argparse
from collections.abc import Sequence
from dataclasses import asdict
import json
from pathlib import Path
import shutil
import sys
from tempfile import SpooledTemporaryFile

from . import __version__
from .fasta import FastaFormatError, iter_fasta
from .qc import qc_records, write_qc_csv
from .sequence import (
    SequenceError, reverse_complement, sequence_stats, transcribe, validate_sequence,
)


def _options(parser: argparse.ArgumentParser, *, molecule: bool = True) -> None:
    if molecule:
        parser.add_argument("--molecule", choices=("dna", "rna"), default="dna")
    parser.add_argument(
        "--allow-ambiguous", action="store_true",
        help="accept IUPAC ambiguity codes; ambiguous bases are excluded from the GC denominator",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="helixory-bio",
        description="Validate, summarize and transform nucleotide sequences. No network required.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subs = parser.add_subparsers(dest="command", required=True)
    for command, help_text in [
        ("validate", "check whether a sequence matches the chosen alphabet"),
        ("stats", "print nucleotide counts and canonical-base GC percentage as JSON"),
        ("revcomp", "print the reverse complement"),
        ("transcribe", "convert coding-strand DNA to RNA"),
    ]:
        sub = subs.add_parser(command, help=help_text)
        sub.add_argument("sequence", help="nucleotide sequence (quote it if it contains spaces)")
        _options(sub, molecule=command != "transcribe")
    fasta = subs.add_parser("fasta-qc", help="write basic per-record FASTA checks as CSV")
    fasta.add_argument("input", type=Path, help="path to a UTF-8 FASTA file")
    fasta.add_argument(
        "-o", "--output", default="-",
        help="CSV destination (default: stdout); existing files are never overwritten",
    )
    _options(fasta)
    return parser


def _fasta_qc(args: argparse.Namespace) -> int:
    # Spool first so a late malformed header cannot leave a partially written
    # user report. Roll over to a temporary file for large output.
    if args.output != "-" and Path(args.output).exists():
        raise FileExistsError(f"output already exists: {args.output}")
    with args.input.open("r", encoding="utf-8-sig") as source:
        with SpooledTemporaryFile(
            max_size=1024 * 1024, mode="w+", encoding="utf-8", newline=""
        ) as spool:
            rows = qc_records(
                iter_fasta(source), molecule=args.molecule,
                allow_ambiguous=args.allow_ambiguous,
            )
            total, failed = write_qc_csv(rows, spool)
            spool.seek(0)
            if args.output == "-":
                shutil.copyfileobj(spool, sys.stdout)
            else:
                # Exclusive creation prevents overwriting data even after a race.
                with Path(args.output).open("x", encoding="utf-8", newline="") as target:
                    shutil.copyfileobj(spool, target)
    print(f"Records: {total}; failed: {failed}.", file=sys.stderr)
    return 1 if failed else 0


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "fasta-qc":
            return _fasta_qc(args)
        if args.command == "transcribe":
            print(transcribe(args.sequence, allow_ambiguous=args.allow_ambiguous))
            return 0
        options = {
            "molecule": args.molecule,
            "allow_ambiguous": args.allow_ambiguous,
        }
        if args.command == "validate":
            seq = validate_sequence(args.sequence, **options)
            print(f"Valid {args.molecule.upper()} sequence ({len(seq)} bases).")
        elif args.command == "stats":
            print(json.dumps(asdict(sequence_stats(args.sequence, **options)), indent=2))
        elif args.command == "revcomp":
            print(reverse_complement(args.sequence, **options))
        return 0
    except (SequenceError, FastaFormatError, OSError, UnicodeError) as error:
        print(f"helixory-bio: {error}", file=sys.stderr)
        return 2
