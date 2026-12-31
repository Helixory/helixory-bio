"""Minimal FASTA parsing that separates file structure from biological QC."""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass


class FastaFormatError(ValueError):
    """The input does not have the supported FASTA structure."""


@dataclass(frozen=True)
class FastaRecord:
    id: str
    description: str
    sequence: str


def iter_fasta(lines: Iterable[str]) -> Iterator[FastaRecord]:
    """Yield FASTA records from an open text file or iterable of text lines.

    Blank lines are ignored and wrapped sequence lines are concatenated.
    Headers require a nonempty first token (the ID). Duplicate IDs and empty
    records are retained for reporting. Alphabet checking is a separate step.
    A leading UTF-8 BOM is accepted. Sequence text before a header is rejected.
    """
    if isinstance(lines, str):
        raise TypeError("pass an open text file or text.splitlines(), not a string")
    record_id: str | None = None
    description = ""
    parts: list[str] = []
    for line_number, raw in enumerate(lines, start=1):
        line = raw.strip()
        if line_number == 1:
            line = line.lstrip("\ufeff").strip()
        if not line:
            continue
        if line.startswith(">"):
            fields = line[1:].strip().split(maxsplit=1)
            if not fields:
                raise FastaFormatError(f"line {line_number}: missing FASTA identifier")
            if record_id is not None:
                yield FastaRecord(record_id, description, "".join(parts))
            record_id = fields[0]
            description = fields[1] if len(fields) > 1 else ""
            parts = []
        else:
            if record_id is None:
                raise FastaFormatError(
                    f"line {line_number}: sequence appears before the first header"
                )
            parts.append("".join(line.split()))
    if record_id is None:
        raise FastaFormatError("no FASTA records found")
    yield FastaRecord(record_id, description, "".join(parts))
