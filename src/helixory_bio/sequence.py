"""Explicit nucleotide validation and sequence-level summaries."""

from dataclasses import dataclass
from typing import Literal
from string import ascii_lowercase, ascii_uppercase

Molecule = Literal["dna", "rna"]
_ASCII_UPPER = str.maketrans(ascii_lowercase, ascii_uppercase)
_AMBIGUOUS = frozenset("RYSWKMBDHVN")
_CANONICAL = {"dna": "ACGT", "rna": "ACGU"}
_DNA_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
_RNA_COMPLEMENT = str.maketrans("ACGURYSWKMBDHVN", "UGCAYRSWMKVHDBN")


class SequenceError(ValueError):
    """The input is not valid under the selected nucleotide alphabet."""


def normalize_sequence(sequence: str) -> str:
    """Remove whitespace and uppercase ASCII letters without changing their order."""
    if not isinstance(sequence, str):
        raise TypeError("sequence must be a string")
    return "".join(sequence.split()).translate(_ASCII_UPPER)


def _alphabet(molecule: Molecule) -> str:
    if molecule not in _CANONICAL:
        raise ValueError("molecule must be 'dna' or 'rna'")
    return _CANONICAL[molecule]


def validate_sequence(
    sequence: str, *, molecule: Molecule = "dna", allow_ambiguous: bool = False
) -> str:
    """Return a normalized, nonempty sequence or raise SequenceError.

    DNA accepts A/C/G/T; RNA accepts A/C/G/U. Opt in to the standard
    IUPAC ambiguity codes with allow_ambiguous. Gaps are not accepted.
    """
    alphabet = _alphabet(molecule)
    normalized = normalize_sequence(sequence)
    if not normalized:
        raise SequenceError("empty sequence")
    allowed = set(alphabet)
    if allow_ambiguous:
        allowed.update(_AMBIGUOUS)
    invalid = sorted(set(normalized) - allowed)
    if invalid:
        shown = ", ".join(repr(char) for char in invalid[:8])
        if len(invalid) > 8:
            shown += ", ..."
        raise SequenceError(f"invalid {molecule.upper()} character(s): {shown}")
    return normalized


@dataclass(frozen=True)
class SequenceStats:
    """Nucleotide statistics; GC percentage uses canonical bases only."""

    molecule: Molecule
    length: int
    canonical_length: int
    ambiguous_count: int
    counts: dict[str, int]
    gc_percent: float | None


def sequence_stats(
    sequence: str, *, molecule: Molecule = "dna", allow_ambiguous: bool = False
) -> SequenceStats:
    """Count canonical/ambiguous bases and compute GC% over known bases.

    An all-ambiguous allowed sequence has no defined GC percentage (None).
    Empty and invalid sequences raise SequenceError rather than returning zero.
    """
    normalized = validate_sequence(
        sequence, molecule=molecule, allow_ambiguous=allow_ambiguous
    )
    alphabet = _alphabet(molecule)
    counts = {base: normalized.count(base) for base in alphabet}
    for base in sorted(set(normalized) & _AMBIGUOUS):
        counts[base] = normalized.count(base)
    canonical_length = sum(counts[base] for base in alphabet)
    gc_percent = (
        100 * (counts["G"] + counts["C"]) / canonical_length
        if canonical_length
        else None
    )
    return SequenceStats(
        molecule=molecule,
        length=len(normalized),
        canonical_length=canonical_length,
        ambiguous_count=len(normalized) - canonical_length,
        counts=counts,
        gc_percent=gc_percent,
    )


def gc_content(
    sequence: str, *, molecule: Molecule = "dna", allow_ambiguous: bool = False
) -> float | None:
    """Return canonical-base GC percentage (0–100), or None if undefined."""
    return sequence_stats(
        sequence, molecule=molecule, allow_ambiguous=allow_ambiguous
    ).gc_percent


def reverse_complement(
    sequence: str, *, molecule: Molecule = "dna", allow_ambiguous: bool = False
) -> str:
    """Reverse and complement valid DNA or RNA, including opted-in IUPAC codes."""
    normalized = validate_sequence(
        sequence, molecule=molecule, allow_ambiguous=allow_ambiguous
    )
    complement = _DNA_COMPLEMENT if molecule == "dna" else _RNA_COMPLEMENT
    return normalized.translate(complement)[::-1]


def transcribe(sequence: str, *, allow_ambiguous: bool = False) -> str:
    """Convert a DNA *coding-strand* sequence (5'→3') to RNA by replacing T with U.

    This is not strand inference, splicing, translation or a biological
    transcription simulator.
    """
    return validate_sequence(
        sequence, molecule="dna", allow_ambiguous=allow_ambiguous
    ).replace("T", "U")
