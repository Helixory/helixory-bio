"""Auditable per-record nucleotide checks and CSV export."""

import csv
from collections.abc import Iterable, Iterator
from dataclasses import asdict, dataclass
from typing import TextIO

from .fasta import FastaRecord
from .sequence import Molecule, SequenceError, normalize_sequence, sequence_stats


@dataclass(frozen=True)
class QCRow:
    record_number: int
    id: str
    length: int
    canonical_length: int | None
    ambiguous_count: int | None
    gc_percent: float | None
    status: str
    reason: str


def qc_records(
    records: Iterable[FastaRecord],
    *,
    molecule: Molecule = "dna",
    allow_ambiguous: bool = False,
) -> Iterator[QCRow]:
    """Emit one row for each record, preserving duplicate identifiers/order.

    pass: valid canonical alphabet, review: opted-in ambiguity, fail: empty
    or invalid sequence. These are basic alphabet checks, not read quality,
    contamination detection, or biological annotation.
    """
    if molecule not in ("dna", "rna"):
        raise ValueError("molecule must be 'dna' or 'rna'")
    for number, record in enumerate(records, start=1):
        length = len(normalize_sequence(record.sequence))
        try:
            stats = sequence_stats(
                record.sequence, molecule=molecule, allow_ambiguous=allow_ambiguous
            )
        except SequenceError as error:
            yield QCRow(number, record.id, length, None, None, None, "fail", str(error))
            continue
        review = stats.ambiguous_count > 0
        yield QCRow(
            number,
            record.id,
            stats.length,
            stats.canonical_length,
            stats.ambiguous_count,
            stats.gc_percent,
            "review" if review else "pass",
            "contains allowed IUPAC ambiguity" if review else "",
        )


def _spreadsheet_safe(value: str) -> str:
    # A leading apostrophe prevents untrusted FASTA IDs being opened as formulae
    # in common spreadsheet clients. Machine readers can use the API's raw IDs.
    if value.lstrip().startswith(("=", "+", "-", "@")) or value.startswith(("\t", "\r", "\n")):
        return "'" + value
    return value


def write_qc_csv(rows: Iterable[QCRow], output: TextIO) -> tuple[int, int]:
    """Write rows to a text CSV stream; return (total, failed).

    Undefined statistics become blank fields. IDs that could be spreadsheet
    formulas are apostrophe-prefixed in the CSV, not changed in the API.
    Open filesystem streams with newline="" for portable CSV line endings.
    """
    writer = csv.DictWriter(
        output,
        fieldnames=[
            "record_number", "id", "length", "canonical_length",
            "ambiguous_count", "gc_percent", "status", "reason",
        ],
        lineterminator="\n",
    )
    writer.writeheader()
    total = failed = 0
    for row in rows:
        values = asdict(row)
        values["id"] = _spreadsheet_safe(row.id)
        values["gc_percent"] = (
            "" if row.gc_percent is None else f"{row.gc_percent:.2f}"
        )
        writer.writerow(values)
        total += 1
        failed += row.status == "fail"
    return total, failed
