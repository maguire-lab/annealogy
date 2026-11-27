"""Primer FASTA parsing and IUPAC expansion."""

import itertools
import re
from pathlib import Path

from Bio import SeqIO

from primersweep.utils import safe_name

IUPAC: dict[str, set[str]] = {
    "A": {"A"}, "C": {"C"}, "G": {"G"}, "T": {"T"}, "U": {"T"},
    "R": {"A", "G"}, "Y": {"C", "T"}, "S": {"G", "C"}, "W": {"A", "T"},
    "K": {"G", "T"}, "M": {"A", "C"}, "B": {"C", "G", "T"},
    "D": {"A", "G", "T"}, "H": {"A", "C", "T"}, "V": {"A", "C", "G"},
    "N": {"A", "C", "G", "T"},
}

# Role suffixes accepted at the end of a primer ID (e.g. amp_fwd, amp_F).
ID_ROLE_ALIASES = {
    "fwd": "fwd", "f": "fwd", "fw": "fwd", "forward": "fwd",
    "rev": "rev", "r": "rev", "rv": "rev", "reverse": "rev",
    "probe": "probe", "p": "probe", "prb": "probe",
}
# Role words accepted in the FASTA description (e.g. ">FluA 15plex FWD ...").
# Single letters are excluded as they occur in ordinary descriptions.
DESC_ROLE_ALIASES = {k: v for k, v in ID_ROLE_ALIASES.items() if len(k) > 1}

_ID_ROLE_RE = re.compile(r"(.+)[_\-]([A-Za-z]+)")


class PrimerError(ValueError):
    """Raised for malformed or ambiguous primer input."""


def primer_role(record_id: str, description: str) -> tuple[str, str]:
    """
    Determine (pair_id, role) of a primer from its FASTA header.

    Either the ID ends in a role suffix (``amp_fwd``, ``amp_R``) or a later
    word of the description names the role, and the words before it name the
    assay (``>FluA 15plex FWD Matrix(M)`` -> ``FluA_15plex``). Assay names are
    passed through `safe_name`, as they become read and file names.
    """
    m = _ID_ROLE_RE.fullmatch(record_id)
    if m and m.group(2).lower() in ID_ROLE_ALIASES:
        return safe_name(m.group(1)), ID_ROLE_ALIASES[m.group(2).lower()]
    words = description.split()
    for i, word in enumerate(words[1:], start=1):
        if word.lower() in DESC_ROLE_ALIASES:
            return safe_name(" ".join(words[:i])), DESC_ROLE_ALIASES[word.lower()]
    raise PrimerError(f"Cannot determine role (fwd/rev/probe) of primer "
                      f"'{description}'")


def parse_primers(fasta_path: Path) -> dict[str, dict[str, str]]:
    """Parse primer fasta. Returns dict: pair_id -> {fwd: seq, rev: seq[, probe: seq]}."""
    primers: dict[str, dict[str, str]] = {}
    for rec in SeqIO.parse(fasta_path, "fasta"):
        pair_id, role = primer_role(rec.id, rec.description)
        seq = str(rec.seq).upper()
        invalid = set(seq) - IUPAC.keys()
        if not seq or invalid:
            raise PrimerError(f"Primer '{rec.description}' has invalid bases: "
                              f"{''.join(sorted(invalid)) or '(empty)'}")
        pair = primers.setdefault(pair_id, {})
        if role in pair:
            raise PrimerError(f"Duplicate {role} primer for pair '{pair_id}'")
        pair[role] = seq

    if not primers:
        raise PrimerError("No primers parsed from FASTA.")
    for pair_id, pair in primers.items():
        missing = {"fwd", "rev"} - pair.keys()
        if missing:
            raise PrimerError(f"Pair '{pair_id}' is missing {'/'.join(sorted(missing))} primer")
    return primers


def expand_iupac(seq: str) -> list[str]:
    """
    Expand a primer containing IUPAC degenerate bases into every concrete ACGT
    sequence it represents.

    bowtie2 aligns only A/C/G/T (degenerate codes would otherwise be treated as
    mismatches), so each variant is aligned separately and the best hit per
    location is kept downstream. Expansion is deterministic.
    """
    options = [sorted(IUPAC.get(base, {base})) for base in seq.upper()]
    return ["".join(combo) for combo in itertools.product(*options)]
