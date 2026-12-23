"""Codon-aware nucleotide alignments from a protein alignment (2M).

Why this module exists, and why it derives rather than fetches.

A non-segmented run that clusters on protein builds every tree from amino
acids (``_use_protein_sequence``), so it produces no nucleotide tree at all —
the segmented side has per-segment NT trees (2K) and the non-segmented side
had nothing.  The obvious fix, aligning the representative genomes with MAFFT,
is the wrong one: nucleotide alignment scatters gaps out of frame and destroys
codon structure, and a genus-wide genome alignment also drags in the 5'UTR,
which has its own recombination history.

So 2M does not align nucleotides.  It back-translates the protein alignment
that ``--phylo`` has already built, one codon per aligned residue, so frame is
preserved by construction and gaps are always a multiple of three.  The payoff
is a controlled comparison: the AA and NT trees then share identical columns
and differ only in substitution signal, which is what makes "is the genome tree
congruent with the protein tree" answerable instead of confounded by two
different alignments.

**The CDS nucleotides are derived locally, not fetched.** The cached
``ncbi_proteins`` records store only ``protein_id``, ``product``, ``length``
and the amino-acid ``sequence`` (the GenBank ``/translation``) — there is no
CDS location and no CDS nucleotide sequence anywhere in the ~1.9M cached
entries.  Adding ``location`` to the fetch is the right durable fix, but it
would mean refetching every record, and a refetch wipes ``hmm_hits``.  So this
module locates the CDS on the representative's own genome by translating it in
each reading frame and matching the stored translation back onto it.  For an
unspliced, non-frameshifted single-ORF genome that is deterministic, offline,
and verifiable; a record that does not match is reported and excluded from the
codon tree, never silently patched.

``X`` on either side of the comparison is treated as unknown rather than as a
mismatch, so a single ambiguous codon does not cost a record, while a genuine
frame or offset error still fails.
"""
from __future__ import annotations

import logging
from dataclasses import dataclass
from typing import Optional

logger = logging.getLogger(__name__)

# Residues that mean "no information" on either side of the comparison.
_WILDCARD = frozenset("XBZJ")
# Gap characters accepted in an incoming alignment.
_GAPS = frozenset("-.~")

_SEED_LEN = 15
# Seed offsets as a fraction of the protein's length.  The N-terminus is tried
# first because an exact match there is the common case; the interior seeds
# exist so a record whose first residues disagree with the genome (an
# annotated translation exception, an ambiguous start codon) can still anchor.
_SEED_FRACTIONS = (0.0, 0.10, 0.25, 0.50, 0.75, 0.90)


@dataclass(frozen=True)
class CdsLocation:
    """Where a protein's coding sequence sits on its genome.

    ``start``/``end`` are 0-based, end-exclusive nucleotide offsets into the
    genome as given (into its reverse complement when ``reverse``).  ``end -
    start`` is always ``3 * len(protein)``: the terminating stop codon is NOT
    included, because the GenBank ``/translation`` does not include it.

    ``end`` MAY run past the deposited sequence, by at most
    ``max_overhang_residues`` codons — see :func:`derive_cds`.  Ask
    :func:`extract_cds` for the nucleotides rather than slicing yourself, so
    the shortfall is padded rather than silently truncated.
    """

    frame: int
    start: int
    end: int
    identity: float
    comparable: int
    ambiguous: int
    reverse: bool = False
    # Residues whose codon is not fully present in the deposited sequence.
    overhang: int = 0

    @property
    def length(self) -> int:
        return self.end - self.start


def reverse_complement(nt: str) -> str:
    """Reverse complement, preserving case and passing unknowns through."""
    table = str.maketrans("ACGTUacgtuRYKMSWBDHVNrykmswbdhvn",
                          "TGCAAtgcaaYRMKSWVHDBNyrmkswvhdbn")
    return nt.translate(table)[::-1]


def translate_frame(nt: str, frame: int) -> str:
    """Translate ``nt`` from ``frame`` (0, 1 or 2) with the standard code.

    Uses Biopython's table rather than a hand-written one so that partially
    ambiguous codons resolve correctly (``CTN`` is unambiguously Leu, only
    genuinely undetermined codons become ``X``).  Trailing 1-2 nucleotides are
    dropped so no partial codon is translated.
    """
    from Bio.Seq import Seq

    body = nt[frame:]
    body = body[: len(body) - (len(body) % 3)]
    if not body:
        return ""
    return str(Seq(body).translate())


def _candidate_offsets(aa_frame: str, protein: str) -> list[int]:
    """Residue offsets in ``aa_frame`` where ``protein`` might begin.

    An exact substring match short-circuits, which is the overwhelmingly
    common path.  Otherwise seeds taken along the protein each propose an
    offset, and the caller scores them.
    """
    exact = aa_frame.find(protein)
    if exact >= 0:
        return [exact]

    n = len(protein)
    if n == 0:
        return []
    if n < _SEED_LEN:
        # Too short to seed. Scan every offset instead of giving up: at this
        # length that is a handful of comparisons, and returning [] here would
        # mean an inexact match is silently impossible for a short CDS (a
        # picornavirus VP4, a small accessory peptide) whenever
        # min_aa_identity is below 1.0 — a cliff rather than a limit.
        return list(range(max(0, len(aa_frame) - n + 1)))
    cands: set[int] = set()
    for frac in _SEED_FRACTIONS:
        s = int(frac * (n - _SEED_LEN))
        seed = protein[s: s + _SEED_LEN]
        if any(c in _WILDCARD for c in seed):
            continue
        at = aa_frame.find(seed)
        while at >= 0:
            if at - s >= 0:
                cands.add(at - s)
            at = aa_frame.find(seed, at + 1)
    return sorted(cands)


def _score(aa_frame: str, protein: str, offset: int, max_overhang: int = 0):
    """Score ``protein`` against ``aa_frame`` at ``offset``.

    Returns ``(identity, comparable, ambiguous, overhang)``, or ``None`` when
    the protein would not fit.  Positions where either side is a wildcard are
    excluded from both numerator and denominator: an ambiguous codon is
    missing information, not evidence of a wrong frame.

    ``max_overhang`` permits the protein to run past the end of the
    translation by that many residues, counted as ``overhang`` and treated as
    non-comparable.  That is not a tolerance for sloppiness — it is how a
    3'-partial GenBank record legitimately looks.  Its final codon can hold
    only one or two of its nucleotides, and the ``/translation`` still lists
    the residue, so the translated frame is one codon shorter than the protein
    it encodes.  ``KF128998.1`` is exactly this: an exact match at frame 1
    offset 248 needing nt 745-7216 of a 7,215 nt record.
    """
    if offset < 0:
        return None
    overhang = (offset + len(protein)) - len(aa_frame)
    if overhang > max_overhang:
        return None
    overhang = max(overhang, 0)
    window = aa_frame[offset: offset + len(protein)]
    comparable = matches = ambiguous = 0
    for got, want in zip(window, protein):
        if got in _WILDCARD or want in _WILDCARD:
            ambiguous += 1
            continue
        comparable += 1
        if got == want:
            matches += 1
    if not comparable:
        return None
    return matches / comparable, comparable, ambiguous, overhang


def derive_cds(
    genome: str,
    protein: str,
    *,
    min_identity: float = 1.0,
    min_comparable_fraction: float = 0.5,
    allow_reverse_complement: bool = False,
    max_overhang_residues: int = 1,
) -> Optional[CdsLocation]:
    """Locate ``protein``'s coding sequence on ``genome``.

    Returns the best-scoring :class:`CdsLocation` meeting ``min_identity``, or
    ``None`` when no reading frame explains the translation.  ``None`` is a
    reportable outcome, not an error: the caller drops that representative
    from the codon tree and records it in the audit table.

    ``min_comparable_fraction`` guards against a window that "matches" only
    because almost all of it is ambiguous.
    """
    if not genome or not protein:
        return None

    genome = genome.upper().replace("U", "T")
    protein = protein.upper().rstrip("*")

    strands: list[tuple[str, bool]] = [(genome, False)]
    if allow_reverse_complement:
        strands.append((reverse_complement(genome), True))

    best: Optional[CdsLocation] = None
    for seq, is_rev in strands:
        for frame in (0, 1, 2):
            aa_frame = translate_frame(seq, frame)
            if not aa_frame:
                continue
            for offset in _candidate_offsets(aa_frame, protein):
                scored = _score(aa_frame, protein, offset,
                                max_overhang=max_overhang_residues)
                if scored is None:
                    continue
                identity, comparable, ambiguous, overhang = scored
                if comparable < min_comparable_fraction * len(protein):
                    continue
                if identity < min_identity:
                    continue
                start = frame + 3 * offset
                cand = CdsLocation(
                    frame=frame,
                    start=start,
                    end=start + 3 * len(protein),
                    identity=identity,
                    comparable=comparable,
                    ambiguous=ambiguous,
                    reverse=is_rev,
                    overhang=overhang,
                )
                # Prefer a higher identity, then a shorter overhang: a
                # candidate fully inside the deposited sequence beats one
                # that needs padding.
                if best is None or (cand.identity, -cand.overhang) > (
                    best.identity, -best.overhang
                ):
                    best = cand
                if (best.identity >= 1.0 and best.ambiguous == 0
                        and best.overhang == 0):
                    return best       # cannot be improved on
    return best


def extract_cds(genome: str, loc: CdsLocation) -> str:
    """The nucleotides ``loc`` points at, as a plain uppercase string.

    Always returns exactly ``loc.length`` characters.  When the span runs past
    the deposited sequence (a 3'-partial record, ``loc.overhang > 0``) the
    shortfall is padded with ``N``, so the row stays in frame and rectangular
    and the affected codon reads as missing data in the alignment — which is
    what it is.  Truncating instead would shift every later codon of that row.
    """
    seq = genome.upper().replace("U", "T")
    if loc.reverse:
        seq = reverse_complement(seq)
    cds = seq[loc.start: loc.end]
    if len(cds) < loc.length:
        cds = cds + "N" * (loc.length - len(cds))
    return cds


def backtranslate_alignment(aa_aligned: str, cds_nt: str) -> str:
    """Map one aligned protein sequence onto its codons.

    Each residue consumes the next three nucleotides; each gap emits ``---``.
    Frame is therefore preserved by construction and every gap is a multiple
    of three, which is the whole reason 2M back-translates instead of aligning
    nucleotides.

    Raises ``ValueError`` when the codons run out, which can only mean the
    alignment and the CDS came from different records — a wiring bug worth
    failing loudly on rather than padding over.
    """
    out: list[str] = []
    pos = 0
    for char in aa_aligned:
        if char in _GAPS:
            out.append("---")
            continue
        codon = cds_nt[pos: pos + 3]
        if len(codon) < 3:
            raise ValueError(
                "ran out of coding nucleotides while back-translating: the "
                "alignment row needs more codons than the CDS supplies "
                f"(consumed {pos} of {len(cds_nt)} nt)"
            )
        out.append(codon)
        pos += 3
    if pos != len(cds_nt):
        raise ValueError(
            f"back-translation consumed {pos} of {len(cds_nt)} coding "
            "nucleotides; the alignment row and the CDS disagree in length"
        )
    return "".join(out)


def codon_position_partitions(
    n_nt: int,
    models: Optional[dict[str, str]] = None,
    name: str = "codon",
) -> tuple[str, bool]:
    """A NEXUS ``sets`` block partitioning an alignment by codon position.

    Returns ``(nexus_text, pins_models)``, mirroring
    :func:`repseq.phylo.partition.write_partition_nexus` — the second element
    is what the caller passes as ``partition_has_models`` to
    :func:`repseq.phylo.iqtree.run_iqtree`.

    Three charsets, so IQ-TREE fits a model per codon position.  That is also
    the cheapest honest saturation diagnostic available: when the third
    position comes back with a far higher rate and a much longer subtree, the
    synonymous signal is saturated at this depth and the nucleotide tree
    should be read as a within-species instrument only.

    **Charsets only unless every position is pinned.** IQ-TREE's
    ``charpartition`` syntax is ``MODEL:charset`` and requires a concrete
    model for every partition; it rejects bare charset names, and a
    model-*selection strategy* like ``MFP`` there makes IQ-TREE try to open a
    file of that name and abort.  Per-position ModelFinder is therefore
    expressed as a charsets-only file run with ``-m MFP``, exactly as the
    supermatrix path does it.  ``models`` is keyed by position label
    (``pos1``, ``pos2``, ``pos3``); a partial pin is dropped with a warning,
    because a charpartition cannot mix pinned models with ModelFinder.
    """
    if n_nt < 3:
        raise ValueError(f"need at least one codon, got {n_nt} nt")

    labels = ("pos1", "pos2", "pos3")
    lines = ["#nexus", "begin sets;"]
    for offset, label in enumerate(labels, start=1):
        lines.append(f"    charset {name}_{label} = {offset}-{n_nt}\\3;")

    pinned = {label: (models or {}).get(label) for label in labels}
    n_pinned = sum(1 for v in pinned.values() if v)
    if n_pinned == len(labels):
        assignments = ", ".join(
            f"{pinned[label]}:{name}_{label}" for label in labels
        )
        lines.append(f"    charpartition {name} = {assignments};")
        lines.append("end;")
        return "\n".join(lines) + "\n", True

    if n_pinned:
        logger.warning(
            "[phylo] codon tree: %d/3 codon positions have a pinned model but "
            "the rest do not; IQ-TREE cannot mix pinned models with "
            "per-partition ModelFinder in one charpartition, so ALL three "
            "positions will use ModelFinder (-m MFP). Pin all three to "
            "honour the models map.",
            n_pinned,
        )
    lines.append("end;")
    return "\n".join(lines) + "\n", False
