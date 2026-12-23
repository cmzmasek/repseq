"""2M — the codon-aware nucleotide tree for a non-segmented run.

A non-segmented run that clusters on protein builds every tree from amino
acids, so until now it produced no nucleotide tree at all: the segmented side
has per-segment NT trees (2K), the non-segmented side had nothing.  This module
fills that gap WITHOUT aligning nucleotides, which would scatter gaps out of
frame and drag in the UTRs.  Instead it back-translates the protein alignment
``--phylo`` has already built, so the codon alignment shares that alignment's
columns and the two trees differ only in substitution signal.  See
:mod:`repseq.phylo.backtranslate` for why the CDS nucleotides are derived from
each representative's own genome rather than fetched.

Two ways to get there, and the difference is which columns survive:

* **trimAl ``-backtrans``** (used when ``phylo.trimal`` is on and trimAl is
  available): trimAl takes the UNTRIMMED protein alignment plus the unaligned
  CDSs and emits the codon alignment trimmed at the same PROTEIN columns.  The
  nucleotide tree is then column-for-column comparable with the protein tree —
  the controlled comparison this feature exists for.
* **Python back-translation** (fallback): the untrimmed protein alignment is
  mapped to codons directly.  Correct and dependency-free, but it keeps every
  column, so its tree is not column-matched to a trimmed protein tree.  The
  phyloXML description records which path ran.

Trimming is never applied to the codon alignment itself: removing individual
nucleotide columns would break frame.
"""
from __future__ import annotations

import copy
import logging
import re
import subprocess
import sys
from pathlib import Path
from typing import Any, Optional

from ..models import Sequence
from ..overrides import record_is_partial
from .backtranslate import (
    CdsLocation,
    backtranslate_alignment,
    codon_position_partitions,
    derive_cds,
    extract_cds,
)

logger = logging.getLogger(__name__)


def _say(message: str) -> None:
    """Print a user-facing progress line, like the rest of the phylo package.

    ``repseq`` installs no logging handler, so Python's last-resort handler
    shows WARNING and above and drops everything below it.  Routing these
    lines through :mod:`logging` therefore made the stage's *informative*
    output invisible while its warnings were the only thing a user ever saw —
    including the line naming which back-translation path ran, which is what
    says whether this tree is column-matched to the protein tree.  Every
    neighbouring module (``trimal``, ``pipeline``) prints progress straight to
    stderr; do the same here so the ordering is right and nothing is lost.
    """
    print(message, file=sys.stderr)


# trimAl's similarity matrix has no row for the IUPAC ambiguity symbols, so a
# single B/Z/J/X residue anywhere in the alignment makes it print
# "Error: the symbol 'Z' accesing the matrix is not defined in this object"
# (its own spelling) once per scoring pass — and then exit 0 having written a
# perfectly good alignment.  Recognising that text is what keeps a successful
# run from being reported as a failure.
_TRIMAL_AMBIG_NOISE = re.compile(
    r"the symbol '.' acces+ing the matrix is not defined",
    re.IGNORECASE,
)


def _describe_trimal_noise(stderr: str) -> str:
    """Explain stderr that accompanied a SUCCESSFUL trimAl run, or return "".

    Returns a plain-English line when every stderr line is the known benign
    ambiguity-symbol complaint, and "" when anything else is in there — an
    unrecognised message is still shown verbatim, since the point is to
    classify the noise we understand, never to filter what we don't.
    """
    lines = [ln for ln in (stderr or "").splitlines() if ln.strip()]
    if not lines or not all(_TRIMAL_AMBIG_NOISE.search(ln) for ln in lines):
        return ""
    return (
        f"trimal could not score this alignment's ambiguity symbols "
        f"(B/Z/J/X are not in its similarity matrix) and said so {len(lines)} "
        f"time(s), using the word \"Error\". It still wrote the codon "
        f"alignment, and nothing was dropped on that account; the width and "
        f"frame checks below are what decide whether it is usable."
    )


class CodonTreeError(Exception):
    """The codon tree could not be built. Always soft-failed by the caller."""


def _read_fasta(path: Path) -> dict[str, str]:
    """Read a FASTA keyed by its first header token, preserving order."""
    out: dict[str, str] = {}
    name: Optional[str] = None
    buf: list[str] = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(buf)
                parts = line[1:].split()
                name = parts[0] if parts else line[1:]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        out[name] = "".join(buf)
    return out


def _write_fasta(rows: dict[str, str], path: Path, width: int = 70) -> None:
    with open(path, "w") as fh:
        for name, seq in rows.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i: i + width] + "\n")


def derive_all_cds(
    representatives: list[Sequence],
    cfg: dict[str, Any],
) -> tuple[dict[str, CdsLocation], dict[str, str]]:
    """Locate every representative's marker CDS on its own genome.

    Returns ``(locations, failures)`` keyed by ``rep.id``: a representative
    appears in exactly one of them.  Failures are returned rather than raised
    so the caller can report them in the audit table and build the tree from
    the rest — a record whose translation does not match its genome is a data
    problem to surface, not a reason to lose the tree.
    """
    ct = ((cfg or {}).get("phylo", {}) or {}).get("codon_tree", {}) or {}
    min_identity = float(ct.get("min_aa_identity", 1.0))
    allow_rc = bool(ct.get("allow_reverse_complement", False))

    located: dict[str, CdsLocation] = {}
    failed: dict[str, str] = {}
    for rep in representatives:
        genome = rep.sequence or ""
        protein = rep.protein_sequence or ""
        if not protein:
            failed[rep.id] = "no marker protein on this representative"
            continue
        if not genome:
            failed[rep.id] = "no nucleotide sequence on this representative"
            continue
        loc = derive_cds(
            genome, protein,
            min_identity=min_identity,
            allow_reverse_complement=allow_rc,
        )
        if loc is None:
            reason = (
                f"no reading frame explains the {len(protein)} aa marker "
                f"translation on the {len(genome)} nt genome "
                f"(min_aa_identity={min_identity})"
            )
            # The usual cause on a DNA virus or an ambisense segment: the
            # gene is on the complementary strand, which is not searched
            # unless asked for. Probe it so the message can name the fix.
            if not allow_rc and derive_cds(
                genome, protein, min_identity=min_identity,
                allow_reverse_complement=True,
            ) is not None:
                reason = (
                    "the marker translation matches the COMPLEMENTARY "
                    "strand, which is not searched by default; set "
                    "phylo.codon_tree.allow_reverse_complement: true to "
                    "include this record"
                )
            failed[rep.id] = reason
            continue
        located[rep.id] = loc
    return located, failed


def write_cds_audit(
    path: Path,
    representatives: list[Sequence],
    located: dict[str, CdsLocation],
    failed: dict[str, str],
) -> None:
    """One row per representative: how its CDS was located, or why it wasn't.

    Mandatory, not optional.  The coding sequence is DERIVED here, and a
    derived quantity that feeds a published tree has to be reviewable rather
    than trusted.
    """
    with open(path, "w") as fh:
        fh.write("id\tstatus\tframe\tcds_start_nt\tcds_end_nt\tcds_length_nt\t"
                 "aa_identity\tcomparable_aa\tambiguous_aa\t"
                 "partial_final_codon\treverse_strand\tnote\n")
        for rep in representatives:
            loc = located.get(rep.id)
            if loc is None:
                fh.write(f"{rep.id}\texcluded\t\t\t\t\t\t\t\t\t\t"
                         f"{failed.get(rep.id, 'unknown')}\n")
                continue
            fh.write(
                f"{rep.id}\tok\t{loc.frame}\t{loc.start}\t{loc.end}\t"
                f"{loc.length}\t{loc.identity:.6f}\t{loc.comparable}\t"
                f"{loc.ambiguous}\t{'yes' if loc.overhang else 'no'}\t"
                f"{'yes' if loc.reverse else 'no'}\t\n"
            )


def _trimal_backtranslate(
    aa_msa: Path,
    cds_fasta: Path,
    out_path: Path,
    cfg: dict[str, Any],
    trimal_settings: dict[str, Any],
) -> bool:
    """``trimal -in <aa aln> -backtrans <cds> -<mode> -out <codon aln>``.

    Returns whether it produced a usable codon alignment.  Fails soft: every
    failure path returns ``False`` and the caller back-translates in Python.
    stderr is logged rather than swallowed — trimAl can exit 0 and still warn.
    """
    from . import trimal as trimal_mod

    # Reuse trimAl's own locator rather than assuming the name is on PATH, so
    # a configured `phylo.trimal.binary` override is honoured here too.
    try:
        binary = trimal_mod._check_trimal(trimal_settings.get("binary"))
    except trimal_mod.TrimalError as exc:
        _say(f"[codon] {exc}; back-translating in Python instead.")
        return False

    mode = str(trimal_settings.get("mode", "automated1") or "automated1")
    extra = list(trimal_settings.get("extra_args", []) or [])
    argv = [
        binary,
        "-in", str(aa_msa),
        "-backtrans", str(cds_fasta),
        f"-{mode}",
        "-out", str(out_path),
        # A CDS carrying its terminal stop would otherwise be rejected for
        # being one codon longer than the protein.
        "-ignorestopcodon",
        *extra,
    ]
    try:
        proc = subprocess.run(argv, capture_output=True, text=True)
    except (OSError, subprocess.SubprocessError) as exc:
        _say(f"[codon] trimal -backtrans unavailable ({exc}); "
             f"back-translating in Python instead.")
        return False
    # stderr is reported with the OUTCOME attached, never on its own: trimAl
    # calls a benign unscorable symbol an "Error", so a bare stderr dump makes
    # a successful back-translation read as a failed one.
    stderr = (proc.stderr or "").strip()
    tail = f"\n{stderr[:2000]}" if stderr else ""
    if proc.returncode != 0:
        _say(f"[codon] trimal -backtrans exited {proc.returncode} — "
             f"back-translating in Python instead.{tail}")
        return False
    if not out_path.exists() or out_path.stat().st_size == 0:
        _say("[codon] trimal -backtrans wrote no output — back-translating "
             f"in Python instead.{tail}")
        return False
    if stderr:
        benign = _describe_trimal_noise(stderr)
        if benign:
            _say(f"[codon] {benign}")
            logger.debug("[codon] trimal stderr: %s", stderr[:2000])
        else:
            _say("[codon] trimal -backtrans wrote the codon alignment, and "
                 f"also printed this:{tail}")
    return True


def build_codon_alignment(
    aa_msa_path: Path,
    representatives: list[Sequence],
    id_map: dict[str, str],
    located: dict[str, CdsLocation],
    out_dir: Path,
    file_prefix: str,
    cfg: dict[str, Any],
) -> tuple[Path, Optional[Path], bool, int, str, bool]:
    """Produce the codon alignment and its partition file.

    ``id_map`` maps the SHORT ids used in ``aa_msa_path`` to representative
    ids — the map ``--phylo`` wrote, not one rebuilt here — and the same
    short ids are reused so the codon alignment lines up with the protein one
    leaf for leaf.

    Returns ``(codon_msa, partition_file, partition_has_models, n_nt,
    method, columns_match)``. ``columns_match`` says whether the codon
    alignment provably rests on the protein tree's columns.
    """
    by_id = {rep.id: rep for rep in representatives}
    aa_rows = _read_fasta(aa_msa_path)
    if not aa_rows:
        raise CodonTreeError(f"protein alignment {aa_msa_path} is empty")

    # Keep only rows whose representative has a located CDS, in alignment
    # order. A dropped row is already explained in the audit table.
    usable = {
        short: row for short, row in aa_rows.items()
        if id_map.get(short) in located
    }
    # Rows of the protein alignment that are full-length members but have no
    # located CDS. trimAl chooses columns from the rows it is shown, so when
    # any are missing its choice can differ from the protein tree's.
    n_missing_rows = sum(
        1 for short in aa_rows
        if short not in usable and id_map.get(short) in by_id
    )
    if len(usable) < 3:
        hint = ""
        if any(id_map.get(s) in by_id for s in aa_rows) and not located:
            hint = "; see the note column of the back-translation table"
        raise CodonTreeError(
            f"only {len(usable)} representative(s) have a locatable CDS; "
            f"need at least 3 for a tree{hint}"
        )

    cds_fasta = out_dir / f"{file_prefix}_cds_nt.fasta"
    cds_rows: dict[str, str] = {}
    for short in usable:
        rep = by_id[id_map[short]]
        cds_rows[short] = extract_cds(rep.sequence or "", located[rep.id])
    _write_fasta(cds_rows, cds_fasta)

    # The protein-alignment rows actually back-translated: trimAl's input, and
    # the file to look at when a codon column looks wrong. Deliberately NOT
    # named "*_msa*", or the conservation sweep would score it and add a row
    # that near-duplicates the whole-genome protein alignment's.
    aa_for_trim = out_dir / f"{file_prefix}_codon_source_protein.fasta"
    _write_fasta(usable, aa_for_trim)

    codon_msa = out_dir / f"{file_prefix}_codon_msa.fasta"
    phylo_cfg = (cfg or {}).get("phylo", {}) or {}
    trimal_settings = phylo_cfg.get("trimal", {}) or {}

    # This string goes into the phyloXML description and `_summary.md`, where
    # a reader is deciding whether the NT and AA trees are comparable. It must
    # therefore distinguish the two fallbacks: with trimming off, BOTH trees
    # keep every column and still match; with trimming on but trimAl
    # unreachable, only the protein tree was trimmed and they do NOT.
    trim_on = bool(trimal_settings.get("enabled"))
    method = (
        "python back-translation (trimming off, so every column is kept in "
        "both trees and the columns still match)"
        if not trim_on else
        "python back-translation after trimAl could not be used (every codon "
        "column kept, so NOT column-matched to the trimmed protein tree)"
    )
    columns_match = not trim_on
    done = False
    if trim_on:
        done = _trimal_backtranslate(
            aa_for_trim, cds_fasta, codon_msa, cfg, trimal_settings,
        )
    if not done:
        rows = {}
        for short, aligned in usable.items():
            try:
                rows[short] = backtranslate_alignment(aligned, cds_rows[short])
            except ValueError as exc:
                raise CodonTreeError(
                    f"back-translating {id_map.get(short, short)} failed: {exc}"
                ) from exc
        _write_fasta(rows, codon_msa)

    widths = {len(v) for v in _read_fasta(codon_msa).values()}
    if len(widths) != 1:
        raise CodonTreeError(
            f"codon alignment is ragged (widths {sorted(widths)})"
        )
    n_nt = widths.pop()
    if n_nt % 3:
        raise CodonTreeError(
            f"codon alignment width {n_nt} is not a multiple of 3 — frame was "
            "lost, refusing to build a tree from it"
        )

    if done:
        # "Columns match" is a claim about THIS run, so check it. trimAl was
        # shown only the rows with a located CDS; the protein tree was
        # trimmed on all of them. The claim holds when no row was missing
        # and the widths agree (same input, same mode: same columns).
        mode = trimal_settings.get("mode", "automated1")
        aa_tree_msa = out_dir / f"{file_prefix}_msa.fasta"
        aa_width = 0
        if aa_tree_msa.exists() and aa_tree_msa != aa_msa_path:
            first = next(iter(_read_fasta(aa_tree_msa).values()), "")
            aa_width = len(first)
        if n_missing_rows == 0 and aa_width and n_nt == 3 * aa_width:
            columns_match = True
            method = (f"trimAl -backtrans -{mode} "
                      "(columns match the protein tree)")
        elif n_missing_rows:
            method = (
                f"trimAl -backtrans -{mode} on {len(usable)} of "
                f"{len(usable) + n_missing_rows} rows — columns were chosen "
                "without the rows that have no located CDS, so they are NOT "
                "guaranteed to be the protein tree's"
            )
        else:
            method = (
                f"trimAl -backtrans -{mode} ({n_nt // 3} codon columns; the "
                "trimmed protein tree's could not be confirmed to be the "
                "same)"
            )

    part_cfg = (phylo_cfg.get("codon_tree", {}) or {})
    partition_file: Optional[Path] = None
    has_models = False
    if str(part_cfg.get("partition", "codon_position")) == "codon_position":
        partition_file = out_dir / f"{file_prefix}_codon_partitions.nex"
        text, has_models = codon_position_partitions(
            n_nt, part_cfg.get("models") or None,
        )
        partition_file.write_text(text)

    return codon_msa, partition_file, has_models, n_nt, method, columns_match


def _phylo_id_map(out_dir: Path, prefix: str) -> dict[str, str]:
    """The short id → representative id map ``--phylo`` wrote, or {}."""
    path = out_dir / f"{prefix}_tree_id_map.tsv"
    out: dict[str, str] = {}
    try:
        with open(path) as fh:
            next(fh, None)
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if len(cols) >= 2 and cols[0]:
                    out[cols[0]] = cols[1]
    except OSError:
        return {}
    return out


def run_codon_phylogeny(
    representatives: list[Sequence],
    cfg: dict[str, Any],
    out_dir: Path,
    prefix: str,
) -> list[Path]:
    """Build the 2M codon tree. Returns the files written.

    Requires ``--phylo`` to have run first: this back-translates the protein
    alignment that step produced rather than making one of its own, which is
    what keeps the two trees comparable.  Raises :class:`CodonTreeError` when
    it cannot proceed — the caller reports and continues, like every other
    optional phylo step.
    """
    from .pipeline import (
        PhyloError, _build_id_map, _build_tree, _use_protein_sequence,
    )
    from .coloring import build_color_scheme

    # The rows of --phylo's alignment are numbered over the FULL
    # representative list, so the map must be taken before anything is
    # filtered out below (and from --phylo's own file when it is there).
    id_map = _phylo_id_map(out_dir, prefix) or _build_id_map(representatives)

    # Two situations in which --phylo's alignment is not one protein per
    # representative, so there is nothing to back-translate. Say so plainly
    # rather than fail inside the codon walk.
    if not _use_protein_sequence(representatives, cfg):
        raise CodonTreeError(
            "the codon tree back-translates a PROTEIN alignment, and this "
            "run's --phylo alignment is nucleotide. Cluster on protein "
            "(clustering.alphabet_for_clustering: protein) to get one"
        )
    if (out_dir / f"{prefix}_partition.nex").exists():
        raise CodonTreeError(
            "--phylo built a partitioned supermatrix of several marker "
            "proteins, so there is no single-protein alignment to "
            "back-translate. To get a codon tree, set "
            "phylo.partition.enabled: false, or declare one marker"
        )

    # Partial-gene records (overrides.partial_records) are left out, for the
    # reason 2M exists: a codon tree is only worth building when its columns
    # correspond to the protein tree's, and a fragment covers a fraction of
    # them. Filtering here also makes the leaf set the same whichever protein
    # alignment is read below — with trimAl off that file carries the fitted
    # fragment rows, with trimAl on the untrimmed companion does not.
    # Dropping the rep drops its row too: `usable` below keeps only rows whose
    # representative has a located CDS, and these never reach `located`.
    _n_all = len(representatives)
    representatives = [r for r in representatives if not record_is_partial(r)]
    if len(representatives) < _n_all:
        _say(
            f"leaving {_n_all - len(representatives)} partial-gene record(s) "
            f"out of the codon tree — a fragment covers only part of the "
            f"protein alignment's columns"
        )

    if len(representatives) < 3:
        raise CodonTreeError(
            f"need >= 3 representatives to build a tree, got "
            f"{len(representatives)}"
        )
    if (cfg.get("clustering", {}) or {}).get("concatenate_markers"):
        raise CodonTreeError(
            "concatenate_markers is on, so a representative's marker string "
            "spans several CDSs and has no single coding sequence to "
            "back-translate; the codon tree is skipped"
        )

    # The protein alignment --phylo wrote. The UNTRIMMED one is required: a
    # trimmed row's residues are a subset of its protein, so a linear codon
    # walk would not line up, and trimAl -backtrans wants the untrimmed input
    # anyway so that it can apply the trimming itself.
    untrimmed = out_dir / f"{prefix}_msa_untrimmed.fasta"
    trimmed = out_dir / f"{prefix}_msa.fasta"
    aa_msa = untrimmed if untrimmed.exists() else trimmed
    if not aa_msa.exists():
        raise CodonTreeError(
            f"no protein alignment at {trimmed} — the codon tree needs "
            "--phylo to have run first"
        )

    located, failed = derive_all_cds(representatives, cfg)
    audit = out_dir / f"{prefix}_codon_backtranslation.tsv"
    write_cds_audit(audit, representatives, located, failed)
    if failed:
        _say(
            f"[codon] {len(failed)} of {len(representatives)} "
            f"representative(s) had no locatable CDS and are absent from the "
            f"codon tree; see {audit.name}"
        )

    codon_msa, partition_file, has_models, n_nt, method, columns_match = (
        build_codon_alignment(
            aa_msa, representatives, id_map, located,
            out_dir, prefix, cfg,
        )
    )

    # Record which path actually ran, so `_summary.md` can state it instead of
    # inferring it from `phylo.trimal.enabled`. The two differ: when trimming
    # is configured but trimAl is unavailable, the Python fallback keeps every
    # column and the codon tree is NOT column-matched to the trimmed protein
    # tree — and a Methods paragraph claiming that controlled comparison when
    # it did not happen is a scientific-integrity bug, not a cosmetic one.
    # `_`-prefixed keys are pipeline state: skipped by the config audit, and a
    # plain string keeps the lockfile dump JSON-serialisable.
    runtime = cfg.setdefault("_codon_runtime", {})
    runtime["method"] = method
    runtime["columns_match"] = bool(columns_match)

    # A per-codon-position model needs IQ-TREE. Left alone, `phylo.tool: auto`
    # resolves to FastTree for ANY nucleotide tree, so the partition this
    # feature exists for would be written and then silently ignored.
    tree_cfg = cfg
    requested_tool = (cfg.get("phylo", {}) or {}).get("tool", "auto")
    if partition_file is not None and requested_tool != "iqtree":
        if requested_tool == "fasttree":
            # An explicit choice is the user's to keep; say what it costs.
            _say(
                "[codon] phylo.tool is 'fasttree', which cannot fit a model "
                "per codon position — building the codon tree without the "
                "partition. Set phylo.tool to iqtree or auto for the "
                "partitioned model (and the third-position saturation check)."
            )
            partition_file, has_models = None, False
            stale = out_dir / f"{prefix}_codon_partitions.nex"
            if stale.exists():
                stale.unlink()
        else:
            tree_cfg = copy.deepcopy(cfg)
            tree_cfg.setdefault("phylo", {})["tool"] = "iqtree"
            _say(
                "[codon] using IQ-TREE for this tree (phylo.tool=auto would "
                "pick FastTree for nucleotides, which cannot fit a model per "
                "codon position)"
            )

    # The partition that will actually be fitted, for `_summary.md`.
    runtime["partition"] = (
        "codon_position" if partition_file is not None else "none"
    )

    # Hand _build_tree exactly the representatives the alignment holds,
    # together with the short ids those rows already carry. Renumbering the
    # subset would label every leaf after a dropped row with its neighbour.
    kept_short = set(_read_fasta(codon_msa))
    by_id = {r.id: r for r in representatives}
    subset_map = {
        short: rid for short, rid in id_map.items()
        if short in kept_short and rid in by_id
    }
    subset = [by_id[rid] for rid in subset_map.values()]
    if len(subset) != len(kept_short):
        raise CodonTreeError(
            f"codon alignment holds {len(kept_short)} rows but "
            f"{len(subset)} representatives matched them"
        )

    _say(
        f"[codon] {len(subset)} leaves, {n_nt} nt ({n_nt // 3} codons), "
        f"{method}"
    )

    try:
        written = _build_tree(
            subset,
            bodies={},
            is_protein=False,
            cfg=tree_cfg,
            out_dir=out_dir,
            file_prefix=f"{prefix}_codon",
            xml_name_prefix=f"{prefix}_codon",
            color_scheme=build_color_scheme(representatives, cfg),
            pre_aligned_msa=codon_msa,
            id_map=subset_map,
            partition_file=partition_file,
            partition_has_models=has_models,
            basis_role="codon",
            basis_architecture=method,
        )
    except PhyloError as exc:
        raise CodonTreeError(str(exc)) from exc

    extras = [audit, codon_msa]
    if partition_file is not None:
        extras.append(partition_file)
    extras.append(out_dir / f"{prefix}_cds_nt.fasta")
    extras.append(out_dir / f"{prefix}_codon_source_protein.fasta")
    return written + [p for p in extras if p.exists() and p not in written]
