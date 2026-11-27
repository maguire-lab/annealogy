"""Mismatch risk classification, amplicon detection and per-genome scoring."""

import collections
import itertools
from typing import Optional

from primersweep.align import Hit

# Risk levels for genomes whose sequences span the target locus. no_match means
# the assay does not amplify/detect it.
RISK_LEVELS = ("low", "moderate", "high", "no_match")
RISK_RANK = {level: rank for rank, level in enumerate(RISK_LEVELS)}
# The genome's sequences do not span the target locus (e.g. the target segment
# or gene was not sequenced); excluded from coverage denominators.
NOT_ASSESSABLE = "not_assessable"


def classify_mismatches(mm_positions: list[int],
                        primer_len: int,
                        region_type: str = "primer") -> str:
    """
    Risk of substitutions in one oligo (positions are 0-based, 5'->3').

    High: within the last 5 nt of a primer's 3' end, or in the central probe
    region (more than 5 nt from either end). Moderate: >=3 mismatches.
    """
    if not mm_positions:
        return "low"
    for pos in mm_positions:
        if region_type == "primer" and pos >= primer_len - 5:
            return "high"
        if region_type == "probe" and 5 <= pos <= primer_len - 6:
            return "high"
    if len(mm_positions) >= 3:
        return "moderate"
    return "low"


def oligo_risk(hit: Hit, primer_len: int, role: str) -> str:
    if hit.indel_bases:
        return "high"  # indels are always high-risk per spec
    return classify_mismatches(hit.mm_positions, primer_len,
                               "probe" if role == "probe" else "primer")


def find_amplicon(fwd_hits: list[Hit],
                  rev_hits: list[Hit]) -> Optional[tuple[Hit, Hit, int, int]]:
    """
    Best fwd/rev pairing that would amplify: primers on opposite strands,
    facing each other. Target may lie on either strand of the sequence.
    Prefers fewest total edits, then shortest amplicon.

    Returns (fwd, rev, amplicon_start, amplicon_end) or None.
    """
    best = None
    best_key = None
    for f, r in itertools.product(fwd_hits, rev_hits):
        if f.strand == r.strand:
            continue
        left, right = (f, r) if f.strand == "+" else (r, f)
        if left.start > right.start or left.end > right.end:
            continue
        size = right.end - left.start + 1
        key = (f.edits + r.edits, size)
        if best_key is None or key < best_key:
            best, best_key = (f, r, left.start, right.end), key
    return best


def evaluate_pair(pair: dict[str, str],
                  role_hits: dict[str, list[Hit]],
                  *,
                  max_amplicon: int) -> Optional[dict]:
    """
    Score one primer set against one sequence. Returns None if the fwd/rev
    primers do not form an amplicon on it. Amplicons longer than
    `max_amplicon` are high risk.
    """
    amplicon = find_amplicon(role_hits.get("fwd", []), role_hits.get("rev", []))
    if amplicon is None:
        return None
    fwd, rev, amp_start, amp_end = amplicon
    chosen: dict[str, Optional[Hit]] = {"fwd": fwd, "rev": rev}

    if "probe" in pair:
        inside = [h for h in role_hits.get("probe", [])
                  if h.start >= amp_start and h.end <= amp_end]
        chosen["probe"] = min(inside, key=lambda h: h.edits, default=None)

    size = amp_end - amp_start + 1
    result: dict = {
        "amplicon_start": amp_start,
        "amplicon_end": amp_end,
        "amplicon_strand": fwd.strand,  # strand of the sequence carrying the target
        "amplicon_size": size,
        "amplicon_too_large": size > max_amplicon,
    }
    risks = []
    substitutions = 0
    for role, hit in chosen.items():
        if hit is None:
            # Probe does not bind within the amplicon: the assay cannot detect it
            result[f"{role}_mismatches"] = None
            result[f"{role}_risk"] = "no_match"
            risks.append("high")
            continue
        risk = oligo_risk(hit, len(pair[role]), role)
        result[f"{role}_mismatches"] = hit.edits
        result[f"{role}_risk"] = risk
        risks.append(risk)
        substitutions += len(hit.mm_positions)

    if result["amplicon_too_large"] or "high" in risks:
        overall = "high"
    elif substitutions >= 3:
        # >=3 mismatches in aggregate across the assay's target regions (this
        # includes any single oligo that is moderate risk on its own)
        overall = "moderate"
    else:
        overall = "low"
    result["overall_risk"] = overall
    result["edits"] = sum(h.edits for h in chosen.values() if h is not None)
    result["ref_n"] = sum(h.ref_n for h in chosen.values() if h is not None)
    return result


def best_amplicons(
    hits: dict[tuple[str, str], dict[str, list[Hit]]],
    primers: dict[str, dict[str, str]],
    metadata: dict[str, dict],
    *,
    max_amplicon: int,
) -> dict[tuple[str, str], dict]:
    """
    (genome_id, pair_id) -> best amplicon result across the genome's sequences
    (e.g. the target segment of a segmented virus). Genomes with no amplicon
    for a pair are absent.
    """
    best: dict[tuple[str, str], dict] = {}
    for (acc, pair_id), role_hits in hits.items():
        if acc not in metadata:
            continue
        res = evaluate_pair(primers[pair_id], role_hits, max_amplicon=max_amplicon)
        if res is None:
            continue
        res["accession"] = acc
        key = (metadata[acc]["genome_id"], pair_id)
        cur = best.get(key)
        if cur is None or (RISK_RANK[res["overall_risk"]], res["edits"]) < \
                (RISK_RANK[cur["overall_risk"]], cur["edits"]):
            best[key] = res
    return best


def score_genomes(
    amplicons: dict[tuple[str, str], dict],
    primers: dict[str, dict[str, str]],
    metadata: dict[str, dict],
    locus_covered: Optional[set[tuple[str, str]]] = None,
) -> list[dict]:
    """
    One row per genome x primer pair.

    Genomes without an amplicon are no_match (the assay fails) if one of their
    sequences spans the target locus, otherwise not_assessable (the locus was
    not sequenced). Without `locus_covered`, all such genomes are no_match.
    """
    genomes: dict[str, list[str]] = {}
    for acc, meta in metadata.items():
        genomes.setdefault(meta["genome_id"], []).append(acc)

    rows: list[dict] = []
    for genome_id, accs in genomes.items():
        metas = [metadata[a] for a in accs]
        date = min((m["date"] for m in metas if m["date"]), default="")
        collection = min((m.get("collection_date", "") for m in metas
                          if m.get("collection_date")), default="")
        subtypes = collections.Counter(m.get("subtype") for m in metas if m.get("subtype"))
        for pair_id, pair in primers.items():
            row = {
                "pair_id": pair_id,
                "genome_id": genome_id,
                "accession": None,
                "subtype": subtypes.most_common(1)[0][0] if subtypes else "",
                "date": date,
                "collection_date": collection,
                "amplicon_start": None,
                "amplicon_end": None,
                "amplicon_strand": None,
                "amplicon_size": None,
                "amplicon_too_large": False,
            }
            for role in ("fwd", "rev", "probe"):
                row[f"{role}_mismatches"] = None
                row[f"{role}_risk"] = "no_match" if role in pair else "n/a"

            best = amplicons.get((genome_id, pair_id))
            if best is not None:
                row.update({k: v for k, v in best.items() if k not in ("edits", "ref_n")})
            elif locus_covered is None or \
                    any((acc, pair_id) in locus_covered for acc in accs):
                row["overall_risk"] = "no_match"
            else:
                row["overall_risk"] = NOT_ASSESSABLE
            row["covered"] = row["overall_risk"] == "low"
            rows.append(row)
    return rows
