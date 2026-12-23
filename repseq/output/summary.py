"""Auto-generated Methods-section starter for each repseq run.

Writes ``{prefix}_summary.md`` describing what the pipeline did,
in scientific prose suitable as a starting point for a methods
section. Numbers come from the live ``QCReport`` and ``RunResult``;
tool versions are detected by invoking each external binary's
``--version`` (or equivalent) once at write time.
"""

from __future__ import annotations

import datetime as _dt
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any, Optional

from .. import __version__ as REPSEQ_VERSION
from ..clustering.marker import parse_length_bounds, require_met_start_from_cfg
from ..config import get_virus_config
from ..models import QCReport, RunResult
from ..modes.taxonomic1 import THRESHOLD_RESOLUTION


# ---------------------------------------------------------------------------
# Tool-version detection
# ---------------------------------------------------------------------------

# Tools we may invoke and how to coax a version string out of them. Each
# entry: (binary_name, argv_after_binary, regex_to_extract). The regex must
# have group(1) = version string, or None to use the first matching line.
_TOOL_PROBES: tuple[tuple[str, list[str], Optional[str]], ...] = (
    # cd-hit prints "CD-HIT version 4.8.1 (built on ...)" to stdout on -h.
    ("cd-hit",     ["-h"],          r"CD-HIT version\s+(\S+)"),
    ("cd-hit-est", ["-h"],          r"CD-HIT version\s+(\S+)"),
    # mmseqs version prints "16.747c6"-like single line to stdout.
    ("mmseqs",     ["version"],     r"^(\S+)$"),
    # mafft --version writes "v7.520 (2023/Mar/16)" to stderr.
    ("mafft",      ["--version"],   r"v?(\d[\d.]*)"),
    # trimal --version prints "trimAl v1.4.rev15 build[...]" to stdout.
    ("trimal",     ["--version"],   r"trimAl\s+v?(\S+)"),
    # FastTree with no args prints usage with "FastTree 2.1.11" on stderr.
    ("FastTree",   [],              r"FastTree\s+(?:Version\s+)?(\d[\d.]*)"),
    # iqtree2 --version: "IQ-TREE multicore version 2.2.5 ..."
    ("iqtree2",    ["--version"],   r"IQ-TREE.+version\s+(\S+)"),
    # hmmscan -h prints "# HMMER 3.3.2 (Nov 2020); http://hmmer.org/" on stdout.
    ("hmmscan",    ["-h"],          r"HMMER\s+(\S+)"),
)


def _probe_version(binary: str, args: list[str], pattern: Optional[str]) -> Optional[str]:
    """Best-effort: invoke the binary, grep its output for a version string.

    Returns None if the binary is not on PATH or invocation fails. Both
    stdout and stderr are scanned because different tools write to
    different streams (mafft → stderr, cd-hit → stdout, FastTree → stderr).
    """
    path = shutil.which(binary)
    if not path:
        return None
    try:
        # FastTree with no args exits non-zero (usage); accept that.
        proc = subprocess.run(
            [path, *args],
            capture_output=True,
            text=True,
            timeout=5,
            check=False,
        )
    except (subprocess.TimeoutExpired, OSError):
        return None
    haystack = (proc.stdout or "") + "\n" + (proc.stderr or "")
    if pattern is None:
        return haystack.splitlines()[0].strip() if haystack.strip() else None
    m = re.search(pattern, haystack, re.MULTILINE)
    return m.group(1) if m else None


_VERSION_CACHE: dict[str, Optional[str]] = {}


def detect_tool_versions() -> dict[str, Optional[str]]:
    """Detect installed versions of every external tool repseq may use.

    Results cached for the lifetime of the process so a single run
    pays for the probes only once. Missing binaries return None.
    """
    if _VERSION_CACHE:
        return dict(_VERSION_CACHE)
    for binary, args, pattern in _TOOL_PROBES:
        _VERSION_CACHE[binary] = _probe_version(binary, args, pattern)
    return dict(_VERSION_CACHE)


def _python_version() -> str:
    v = sys.version_info
    return f"{v.major}.{v.minor}.{v.micro}"


def _biopython_version() -> Optional[str]:
    try:
        import Bio
        return getattr(Bio, "__version__", None)
    except ImportError:
        return None


# ---------------------------------------------------------------------------
# Citations (hardcoded — these don't change)
# ---------------------------------------------------------------------------

_CITATIONS: dict[str, str] = {
    "repseq":      "https://github.com/cmzmasek/repseq",
    "python":      "https://www.python.org",
    "biopython":   "Cock et al. 2009, *Bioinformatics* 25(11):1422-1423",
    "cd-hit":      "Fu, Niu, Zhu, Wu & Li 2012, *Bioinformatics* 28(23):3150-3152",
    "cd-hit-est":  "Fu, Niu, Zhu, Wu & Li 2012, *Bioinformatics* 28(23):3150-3152",
    "mmseqs":      "Steinegger & Söding 2017, *Nat. Biotechnol.* 35(11):1026-1028",
    "mafft":       "Katoh & Standley 2013, *Mol. Biol. Evol.* 30(4):772-780",
    "trimal":      "Capella-Gutiérrez, Silla-Martínez & Gabaldón 2009, *Bioinformatics* 25(15):1972-1973",
    "FastTree":    "Price, Dehal & Arkin 2010, *PLoS ONE* 5(3):e9490",
    "iqtree2":     "Minh et al. 2020, *Mol. Biol. Evol.* 37(5):1530-1534",
    "ncbi":        "Sayers et al. 2022, *Nucleic Acids Res.* 50(D1):D20-D26",
    "uniprot":     "UniProt Consortium 2023, *Nucleic Acids Res.* 51(D1):D523-D531",
    "hmmer":       "Eddy 2011, *PLoS Comput. Biol.* 7(10):e1002195",
    "pfam":        "Mistry et al. 2021, *Nucleic Acids Res.* 49(D1):D412-D419",
    "capra_singh": "Capra & Singh 2007, *Bioinformatics* 23(15):1875-1882",
    "henikoff":    "Henikoff & Henikoff 1994, *J. Mol. Biol.* 243(4):574-578",
    "valdar":      "Valdar 2002, *Proteins* 48(2):227-241",
}


# ---------------------------------------------------------------------------
# Section renderers
# ---------------------------------------------------------------------------

def _fmt_int(n: Optional[int]) -> str:
    return f"{n:,}" if isinstance(n, int) else "—"


def _render_header(cfg: dict, command: str, mode: str) -> str:
    when = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    virus = cfg.get("segmented", {}).get("virus") or "input dataset"
    title = f"Methods — repseq {mode} selection ({virus})"
    cmd_block = f"\n*Run command:* `{command}`" if command else ""
    return (
        f"# {title}\n\n"
        f"*Generated by repseq v{REPSEQ_VERSION} on {when}.*"
        f"{cmd_block}\n"
    )


# Compact substrate labels for the at-a-glance table, keyed by the
# `substrate` code from repseq.phylo.basis.describe_tree_basis so the
# glance block, the phyloXML basis, and the detailed sections all agree.
_SUBSTRATE_SHORT: dict[str, str] = {
    "segment_marker_concat": "per-isolate marker-protein concatenation (amino-acid)",
    "segment_nt_concat": "per-isolate segment-NT concatenation (nucleotide)",
    "marker_protein_concat": "marker-protein concatenation (amino-acid)",
    "single_marker": "single marker protein (amino-acid)",
    "genome_nt": "whole-genome nucleotide sequence",
    "supermatrix": "partitioned supermatrix of per-marker alignments (amino-acid)",
}


def _clustering_substrate_short(cfg: dict) -> str:
    """Short phrase for what the clustering was actually performed on,
    matching the branch logic of :func:`_render_selection`."""
    cluster_cfg = cfg.get("clustering", {}) or {}
    alphabet = cluster_cfg.get("alphabet_for_clustering", "protein")
    segmented = bool(cfg.get("segmented", {}).get("enabled"))
    aa = alphabet == "protein"
    if segmented:
        return _SUBSTRATE_SHORT[
            "segment_marker_concat" if aa else "segment_nt_concat"
        ]
    if aa and cluster_cfg.get("concatenate_markers"):
        return _SUBSTRATE_SHORT["marker_protein_concat"]
    if aa:
        return _SUBSTRATE_SHORT["single_marker"]
    return _SUBSTRATE_SHORT["genome_nt"]


def _marker_specs_for_glance(cfg: dict) -> list[tuple[Optional[str], str, list[str]]]:
    """Cluster-driving markers as ``[(scope_or_None, name, hmm_tokens), …]``
    in declared / segment order.

    ``name`` is the spec's canonical ``name:`` (NOT its aliases / synonyms)
    — falling back to a single HMM token or the segment name when no
    ``name:`` was given. ``scope`` is the segment name (segmented) or
    ``None`` (non-segmented). Used to name the substrate in the
    'Analysis at a glance' table. Reads the same config surface the
    marker selector does so the names match what actually drove
    clustering."""
    segmented = bool(cfg.get("segmented", {}).get("enabled"))
    out: list[tuple[Optional[str], str, list[str]]] = []
    if segmented:
        seg_cfg = cfg.get("segmented", {}) or {}
        virus = (seg_cfg.get("viruses") or {}).get(seg_cfg.get("virus") or "", {})
        segment_markers = virus.get("segment_markers") or {}
        cluster_protein = virus.get("cluster_protein") or {}
        segments = list(virus.get("segments") or [])
        # Reuse the canonical segment-marker resolver (segment_markers wins
        # over legacy cluster_protein, with the split-config merge) so the
        # names here match selection exactly.
        from ..phylo.per_protein import _resolve_segment_marker_full
        for seg in segments:
            name, tokens, aliases = _resolve_segment_marker_full(
                seg, segment_markers, cluster_protein,
            )
            if not name and not tokens and not aliases:
                continue
            out.append((seg, name or seg, list(tokens)))
    else:
        for entry in (cfg.get("clustering", {}) or {}).get("cluster_protein", []) or []:
            if not isinstance(entry, dict):
                continue
            name = entry.get("name")
            tokens = list(entry.get("hmms") or [])
            aliases = list(entry.get("aliases") or [])
            if not name and not tokens and not aliases:
                continue
            disp = name or (tokens[0] if len(tokens) == 1 else "marker")
            out.append((None, disp, tokens))
    return out


def _marker_detail_parts(cfg: dict) -> list[str]:
    """Per-marker display strings ``"<scope: >name (HMM: arch OR arch)"``.

    The HMM domain architecture is shown only when the HMM tier actually
    ran this session (``cfg['_hmm_runtime'].active``) — "if hmm used".
    Alternative architectures within one marker are joined with ``OR``
    (matching the OR semantics of a spec's ``hmms:`` list)."""
    hmm_active = bool((cfg.get("_hmm_runtime", {}) or {}).get("active"))
    parts: list[str] = []
    for scope, name, tokens in _marker_specs_for_glance(cfg):
        arch = f" (HMM: {' OR '.join(tokens)})" if (tokens and hmm_active) else ""
        label = f"{scope}: {name}" if scope else name
        parts.append(f"{label}{arch}")
    return parts


def _combine_marker_parts(parts: list[str], mode: str) -> str:
    """Join per-marker parts. ``mode``: ``concat`` (A + B, the clustering
    string), ``list`` (A, B — independent partitions / per-segment), or
    ``priority`` (single-marker non-segmented: the first declared marker a
    record satisfies wins, so list them in that order)."""
    if len(parts) == 1:
        return parts[0]
    if mode == "concat":
        return " + ".join(parts)
    if mode == "priority":
        return "first satisfied of " + ", ".join(parts)
    return ", ".join(parts)


def _is_diversity_only(result: RunResult) -> bool:
    """True when representatives came from the alignment-free MaxMin
    diversity selection (``global -n`` / ``global:count``) rather than an
    identity-clustering run — so NO clustering binary (MMseqs2 / cd-hit)
    executed. Used so the summary never names or cites a clustering program
    that did not actually run (the diversity path uses
    ``clustering.diversity.select_diverse``, a k-mer containment MaxMin
    sampler on the same representation clustering uses — the marker protein
    for a protein-alphabet run, else the nucleotide genome).
    """
    return getattr(result, "mode", "") == "global:count"


def build_provenance_header(cfg: dict, result: RunResult, segmented: bool) -> str:
    """One-line, ``#``-commented provenance string for the top of a
    plain-text report, so an isolated ``*_taxonomic_report.txt`` is
    self-describing without the reader needing ``_summary.md``.

    Shape (single line):
    ``# repseq <ver> | <mode> selection | segmented (3 segments: L,M,S) |
    clustering: <substrate> via <tool> | <n> representatives from <m> inputs``
    """
    cluster_cfg = cfg.get("clustering", {}) or {}
    backend = cluster_cfg.get("backend", "mmseqs2")
    alphabet = cluster_cfg.get("alphabet_for_clustering", "protein")
    tool_name = (
        "MMseqs2" if backend != "cdhit"
        else ("cd-hit" if alphabet == "protein" else "cd-hit-est")
    )
    if segmented:
        seg_cfg = cfg.get("segmented", {}) or {}
        virus_cfg = (seg_cfg.get("viruses") or {}).get(seg_cfg.get("virus") or "", {})
        segs = virus_cfg.get("segments") or []
        seg_str = f": {','.join(segs)}" if segs else ""
        ds = f"segmented ({len(segs) or virus_cfg.get('expected_segments') or '?'} segments{seg_str})"
        rep_unit = "representative isolates"
    else:
        ds = "non-segmented"
        rep_unit = "representative sequences"
    n_reps = len(result.representatives)
    # The diversity path (global -n) runs no clustering binary — describe the
    # MaxMin sampler instead of naming MMseqs2/cd-hit.
    if _is_diversity_only(result):
        select_clause = (
            f"selection: {_clustering_substrate_short(cfg)} via MaxMin "
            f"diversity (alignment-free)"
        )
    else:
        select_clause = (
            f"clustering: {_clustering_substrate_short(cfg)} via {tool_name}"
        )
    return (
        f"# repseq {REPSEQ_VERSION} | {result.mode} selection | {ds} | "
        f"{select_clause} | "
        f"{n_reps} {rep_unit}"
    )


def _render_at_a_glance(
    cfg: dict, qc_report: QCReport, result: RunResult,
    phylo_ran: bool, per_protein_ran: bool, per_segment_ran: bool,
    codon_ran: bool = False,
) -> str:
    """A compact, run-specific "what was done" table at the top of the
    summary, so a reader unfamiliar with repseq sees the key decisions
    (dataset type, clustering substrate, tree substrate) immediately
    rather than having to infer them from the prose sections below.

    Every cell is derived from the live ``cfg`` / ``QCReport`` /
    ``RunResult`` for this run, so it cannot drift from what actually
    happened."""
    seg_cfg = cfg.get("segmented", {}) or {}
    segmented = bool(seg_cfg.get("enabled"))
    cluster_cfg = cfg.get("clustering", {}) or {}
    backend = cluster_cfg.get("backend", "mmseqs2")
    alphabet = cluster_cfg.get("alphabet_for_clustering", "protein")
    tool_name = (
        "MMseqs2" if backend != "cdhit"
        else ("cd-hit" if alphabet == "protein" else "cd-hit-est")
    )

    rows: list[tuple[str, str]] = []

    # Dataset type.
    if segmented:
        virus_cfg = (seg_cfg.get("viruses") or {}).get(seg_cfg.get("virus") or "", {})
        expected = virus_cfg.get("expected_segments")
        segs = virus_cfg.get("segments") or []
        seg_str = f" ({', '.join(segs)})" if segs else ""
        rows.append(("Dataset type", f"Segmented virus — {expected} segments{seg_str}"))
    else:
        rows.append(("Dataset type", "Non-segmented (one sequence per record)"))

    # Input → representatives.
    n_in = qc_report.total_input
    n_reps = len(result.representatives)
    rep_unit = "representative isolates" if segmented else "representative sequences"
    rows.append((
        "Input → representatives",
        f"{_fmt_int(n_in)} input sequences → {_fmt_int(n_reps)} {rep_unit}",
    ))

    # Clustering substrate + tool. For protein runs, name the actual
    # marker(s) and (when the HMM tier ran) their domain architecture.
    aa = alphabet == "protein"
    concat = bool(cluster_cfg.get("concatenate_markers"))
    substrate_cell = _clustering_substrate_short(cfg)
    if aa:
        parts = _marker_detail_parts(cfg)
        if parts:
            mode = "list" if segmented else ("concat" if concat else "priority")
            substrate_cell += f" — {_combine_marker_parts(parts, mode)}"
    rows.append(("Clustering substrate", substrate_cell))
    # global -n runs no clustering binary — say so rather than naming one.
    tool_cell = (
        "none — MaxMin diversity selection (alignment-free)"
        if _is_diversity_only(result) else tool_name
    )
    rows.append(("Clustering tool", tool_cell))
    if not _is_diversity_only(result):
        rows.append(("Clustering settings", _clustering_settings_phrase(cfg)))

    # Selection mode (one short phrase).
    rows.append(("Selection mode", f"`{result.mode}`"))

    # Whole-genome tree substrate (only when --phylo ran).
    if phylo_ran:
        from ..phylo.basis import describe_tree_basis
        phylo_cfg = cfg.get("phylo", {}) or {}
        tool_pref = phylo_cfg.get("tool", "auto")
        tree_aa = alphabet == "protein"
        if tool_pref == "auto":
            tree_tool = "IQ-TREE" if tree_aa else "FastTree"
        else:
            tree_tool = "IQ-TREE" if tool_pref == "iqtree" else "FastTree"
        part_cfg = phylo_cfg.get("partition", {}) or {}
        partitioned = (
            bool(part_cfg.get("enabled", True)) and tree_aa
            and tree_tool == "IQ-TREE"
        )
        role = "genome_partitioned" if partitioned else "genome"
        _, props = describe_tree_basis(
            role,
            alphabet="protein" if tree_aa else "nucleotide",
            segmented=segmented,
            concat_markers=bool(cluster_cfg.get("concatenate_markers")),
        )
        substrate_short = _SUBSTRATE_SHORT.get(
            props["substrate"], props["substrate"]
        )
        # Name the marker(s) + architecture the genome tree is built on,
        # same as the clustering substrate (a partitioned supermatrix lists
        # its per-marker partitions; the non-partitioned genome tree uses
        # the same concatenation/marker string the clustering did).
        if tree_aa:
            parts = _marker_detail_parts(cfg)
            if parts:
                mode = (
                    "list" if (partitioned or segmented)
                    else ("concat" if concat else "priority")
                )
                substrate_short += f" — {_combine_marker_parts(parts, mode)}"
        rows.append(("Whole-genome tree", f"{substrate_short}; {tree_tool}"))

    if per_protein_ran:
        rows.append((
            "Per-marker trees",
            "one tree per declared HMM marker "
            "(see `{prefix}_per_protein/`)",
        ))
    if per_segment_ran:
        rows.append((
            "Per-segment NT trees",
            "one nucleotide tree per segment (see `{prefix}_per_segment/`)",
        ))
    if codon_ran:
        rows.append((
            "Codon NT tree",
            "nucleotide tree back-translated from the protein alignment, "
            "partitioned by codon position "
            "(see `{prefix}_codon_tree.xml`)"
            if _codon_partition_used(cfg) == "codon_position"
            else "nucleotide tree back-translated from the protein alignment "
                 "(see `{prefix}_codon_tree.xml`)",
        ))

    tr_cfg = (cfg.get("phylo", {}) or {}).get("taxonomy_review", {}) or {}
    if phylo_ran and tr_cfg.get("enabled", False):
        rows.append(("Taxonomy review", "enabled (see `{prefix}_taxonomy_review.tsv`)"))

    body = "\n".join(f"| {k} | {v} |" for k, v in rows)
    return (
        "## Analysis at a glance\n\n"
        "| Aspect | This run |\n"
        "| --- | --- |\n"
        f"{body}\n"
    )


def _render_input(qc_report: QCReport, input_paths: list[str]) -> str:
    n = _fmt_int(qc_report.total_input)
    n_files = len(input_paths)
    file_phrase = (
        f"a single FASTA file" if n_files == 1 else f"{n_files} FASTA files"
    )
    return (
        f"## Input\n\n"
        f"A total of **{n}** sequences were read from {file_phrase} and "
        f"used as input. Taxonomy, GenBank source-feature qualifiers "
        f"(`/isolate`, `/strain`, `/segment`, `/host`, `/country`, "
        f"`/collection_date`), and CDS annotations were retrieved from "
        f"NCBI Entrez and UniProt REST where applicable and cached "
        f"locally in a SQLite database with TTL eviction "
        f"({_CITATIONS['ncbi']}; {_CITATIONS['uniprot']}).\n"
    )


def _keyword_list_phrase(qc_cfg: dict) -> str:
    """`` (`a`, `b`, ...)`` — the description keywords in force, in full."""
    keywords = (qc_cfg.get("annotation_filter", {}) or {}).get("keywords") or []
    if not keywords:
        return ""
    return " (" + ", ".join(f"`{k}`" for k in keywords) + ")"


def _length_bounds_phrase(glf: dict) -> str:
    """The configured whole-genome length window in words."""
    mn, mx = glf.get("min"), glf.get("max")
    if mn is not None and mx is not None:
        return f"{_fmt_int(mn)}–{_fmt_int(mx)} nt"
    if mn is not None:
        return f"at least {_fmt_int(mn)} nt"
    if mx is not None:
        return f"at most {_fmt_int(mx)} nt"
    return ""


def _clustering_settings_phrase(cfg: dict) -> str:
    """The backend settings that decide what counts as "one cluster".

    Identity alone does not define a clustering: on the Orthoherpesviridae
    run the SAME identity thresholds gave 1 representative for HSV-2 under
    MMseqs2 `easy-linclust` and 3 under `easy-cluster`, and the prose named
    neither. Returns a short clause for the Methods sentence.
    """
    cluster_cfg = cfg.get("clustering", {}) or {}
    if cluster_cfg.get("backend", "mmseqs2") == "cdhit":
        cd = cluster_cfg.get("cdhit", {}) or {}
        global_aln = bool(cd.get("global_alignment", True))
        bits = [
            "global sequence identity" if global_aln
            else (
                f"local sequence identity with the alignment covering "
                f"≥ {float(cd.get('coverage', 0.8)):.0%} of the shorter "
                f"sequence (`-G 0 -aS`)"
            ),
            "accurate mode (`-g 1`)" if cd.get("accurate")
            else "greedy incremental mode",
        ]
        extra = cd.get("extra_args") or []
    else:
        mode = cluster_cfg.get("mmseqs2_mode", "easy-cluster")
        cov = float(cluster_cfg.get("coverage", 0.8))
        cov_mode = cluster_cfg.get("coverage_mode", 0)
        of_what = {
            0: "of both sequences",
            1: "of the cluster representative (target)",
            2: "of the member sequence (query)",
        }.get(cov_mode, "")
        mode_gloss = {
            "easy-cluster": "cascaded sensitive clustering",
            "easy-linclust": "linear-time approximate clustering",
        }.get(mode, "")
        bits = [
            f"`{mode}` mode" + (f" — {mode_gloss}" if mode_gloss else ""),
            f"alignment covering ≥ {cov:.0%} {of_what}".rstrip()
            + f" (`-c {cov:g} --cov-mode {cov_mode}`)",
        ]
        extra = cluster_cfg.get("extra_args") or []
    if extra:
        bits.append(
            "additional options `" + " ".join(str(a) for a in extra) + "`"
        )
    return "; ".join(bits)


def _render_qc(qc_report: QCReport, cfg: dict) -> str:
    qc_cfg = cfg.get("qc", {}) or {}
    parts: list[str] = []
    if qc_report.removed_duplicates:
        parts.append(f"**{_fmt_int(qc_report.removed_duplicates)}** exact duplicates")
    # Describe the whole-genome length filter only when it actually ran
    # (non-segmented + enabled). In segmented mode it's skipped
    # (length_filter_skipped) and removed_length is overloaded by the
    # per-segment filter in segmented/completeness.py; that case is
    # described separately below.
    if qc_report.removed_length and not qc_report.length_filter_skipped:
        glf = qc_cfg.get("genome_length_filter", {}) or {}
        mn = glf.get("min")
        mx = glf.get("max")
        bound_bits: list[str] = []
        if mn is not None:
            bound_bits.append(f"shorter than {_fmt_int(mn)} nt")
        if mx is not None:
            bound_bits.append(f"longer than {_fmt_int(mx)} nt")
        length_note = f" ({' or '.join(bound_bits)})" if bound_bits else ""
        parts.append(
            f"**{_fmt_int(qc_report.removed_length)}** outside the configured "
            f"whole-genome length bounds{length_note}"
        )
    if qc_report.removed_ambiguous:
        thr = qc_cfg.get("ambiguous_threshold", 0.05)
        parts.append(
            f"**{_fmt_int(qc_report.removed_ambiguous)}** with > {thr:.0%} "
            f"ambiguous characters"
        )
    # Description keywords. This removal belongs to the same initial screen
    # as the three above and was simply missing from the sentence, so the
    # listed removals did not add up to the "passed" figure (72 unexplained
    # records on the Orthoherpesviridae run). The keyword list is printed in
    # full: a Methods section has to say what was screened out.
    if qc_report.removed_annotation:
        parts.append(
            f"**{_fmt_int(qc_report.removed_annotation)}** whose record "
            f"description contained an excluded keyword"
            f"{_keyword_list_phrase(qc_cfg)}"
        )
    # "sequence(s)" used to trail the list; with the keyword list in
    # brackets at the end that no longer reads as a sentence, so the unit
    # leads instead.
    basic = (
        f"Initial quality control removed "
        + (f"these sequences: {', '.join(parts)}" if parts else "no sequences")
        + f" (*{_fmt_int(qc_report.passed)}* passed this initial screen)."
    )
    # Filters that were ON but removed nothing still shaped the run — a
    # reader must be able to tell "applied, nothing failed" from "not
    # applied". Before this, a length window that removed no record, or a
    # keyword screen with no match, left no trace in the prose.
    applied_bits: list[str] = []
    glf = qc_cfg.get("genome_length_filter", {}) or {}
    if (
        glf.get("enabled")
        and not qc_report.length_filter_skipped
        and not qc_report.removed_length
    ):
        bounds = _length_bounds_phrase(glf)
        if bounds:
            applied_bits.append(
                f"the whole-genome length filter ({bounds})"
            )
    af = qc_cfg.get("annotation_filter", {}) or {}
    if (
        af.get("enabled", True)
        and (af.get("keywords") or [])
        and not qc_report.removed_annotation
    ):
        applied_bits.append(
            f"the description-keyword screen{_keyword_list_phrase(qc_cfg)}"
        )
    if applied_bits:
        basic += (
            f" Also applied, removing no sequence: "
            f"{' and '.join(applied_bits)}."
        )

    extra_lines: list[str] = []
    # Input blocklist (overrides.exclude) runs before any QC, so describe it
    # first. Reads the pre-QC exclusion audit stashed on the cfg.
    excl_audit = ((cfg.get("_excluded_runtime") or {}).get("audit")) or []
    n_excluded = sum(1 for e in excl_audit if e.get("action") == "excluded")
    if n_excluded:
        extra_lines.append(
            f"Before quality control, **{_fmt_int(n_excluded)}** sequence(s) "
            f"were removed by the user-supplied input blocklist "
            f"(`overrides.exclude`) — these were dropped on load, exactly as "
            f"if deleted from the input FASTA, and never reached metadata "
            f"resolution, QC, or clustering. The dropped records are listed "
            f"in `{{prefix}}_excluded.tsv`."
        )
    # Partial-gene records (overrides.partial_records). Reported whenever ids
    # were LISTED, even if none was placed: a reader must be able to tell a
    # run that relaxed gating from one that did not, and the relaxation
    # itself is a methods-relevant decision whether or not it bore fruit.
    partial_rt = cfg.get("_partial_runtime") or {}
    listed_partial = list(partial_rt.get("listed") or [])
    if listed_partial:
        matched_partial = list(partial_rt.get("matched_ids") or [])
        # Count LISTED records (a segmented leaf is an isolate; the listed
        # record is one of its segments).
        placed = sorted({
            rid
            for info in (partial_rt.get("trees") or {}).values()
            for rid in (info.get("record_ids")
                        or info.get("fragment_ids") or [])
        })
        cov = partial_rt.get("min_coverage", 0.15)
        arch = partial_rt.get("allow_partial_architecture", True)
        floor = partial_rt.get("min_peptides_hit", 1)
        extra_lines.append(
            f"**{_fmt_int(len(listed_partial))}** record(s) were declared as "
            f"partial-gene records (`overrides.partial_records`), of which "
            f"**{_fmt_int(len(matched_partial))}** were present in the input "
            f"and **{_fmt_int(len(placed))}** were placed in at least one "
            f"tree. For these records only, the HMM coverage requirement was "
            f"relaxed from `hmm.relative_length_cutoff` to **{cov:g}** of the "
            f"profile" + (
                ", a multidomain architecture was accepted when only part of "
                "it was present (N-to-C order still enforced on the domains "
                "found)" if arch else ""
            ) + (
                f", and the polyprotein parent-CDS floor was set to "
                f"**{floor}** satisfied peptide(s)" if floor else ""
            ) + ". The score requirement (gathering cutoff, else "
            "`hmm.default_evalue`) was applied unchanged, so only shortness "
            "was forgiven; the length filter, the annotation-keyword filter "
            "and both marker-quality checks were waived for them, as a "
            "partial record fails these by construction. Every other record "
            "was gated exactly as in a run without the block (the listed "
            "records did join the pool that was clustered). " + (
                # Only claim the fitting where it happened: with no tree, or
                # with no fragment among a tree's leaves, nothing was fitted.
                "In the trees that hold them, such records were aligned by "
                "fitting them onto the alignment of the full-length "
                "sequences with `mafft --addfragments --keeplength`, leaving "
                "those rows and the column count unchanged; tree inference "
                "was unconstrained. Their leaves carry a `[partial] ` name "
                "prefix and a `repseq:partial_match` property, and they are "
                "excluded from the per-column conservation and monophyly "
                "summaries, where a mostly-gap row or a leaf present in only "
                "one tree would be misleading. "
                if placed else
                "None was fitted onto a tree alignment in this run. "
            ) + "Per-record outcomes are in `{prefix}_partial_records.tsv`."
        )
    lookup_fails = (
        (cfg.get("_lookup_failures_runtime") or {}).get("failures")
    ) or []
    if lookup_fails:
        n_meta = sum(
            1 for f in lookup_fails if f.get("stage") in ("metadata", "taxonomy")
        )
        n_rec = sum(1 for f in lookup_fails if f.get("stage") == "genbank_record")
        parts = []
        if n_meta:
            parts.append(
                f"**{_fmt_int(n_meta)}** metadata / taxonomy lookup(s), "
                f"leaving those records without database taxonomy"
            )
        if n_rec:
            parts.append(
                f"**{_fmt_int(n_rec)}** GenBank record fetch(es), leaving "
                f"those records without their annotated proteins"
            )
        if parts:
            extra_lines.append(
                "**Incomplete database retrieval:** despite repeated "
                "attempts, the following lookups failed on this run (a "
                "network problem, or the database did not return the "
                f"record asked for): {'; and '.join(parts)}. The affected "
                "records were processed without that information, so the "
                "selection may differ from that of a complete run; they are "
                "listed in `{prefix}_lookup_failures.tsv`. A re-run fetches "
                "them again."
            )
    # The protein-annotation check is sequence-level QC but is segmented-aware:
    # in segmented mode it compares each record's GenBank CDS count against the
    # per-segment expected count (and so depends on seq.segment being populated
    # upstream by _populate_genbank_isolate_segment). It does NOT run during
    # the segmented-handling stage despite needing segment labels — surfacing
    # it as its own sentence here (rather than in the "Initial QC" list) keeps
    # the units honest: per NCBI segment record in segmented mode, per sequence
    # otherwise.
    if qc_report.removed_proteins:
        seg_cfg = cfg.get("segmented", {}) or {}
        virus_name = seg_cfg.get("virus") or ""
        virus_cfg = (seg_cfg.get("viruses") or {}).get(virus_name, {}) if virus_name else {}
        has_per_seg = bool(virus_cfg.get("expected_proteins_per_segment"))
        pa_cfg = (qc_cfg.get("protein_annotation") or {})
        min_proteins = pa_cfg.get("min_proteins") if pa_cfg.get("enabled") else None
        if seg_cfg.get("enabled") and has_per_seg:
            cfg_path = (
                f"segmented.viruses.{virus_name}.expected_proteins_per_segment"
                if virus_name
                else "segmented.viruses.*.expected_proteins_per_segment"
            )
            extra_lines.append(
                f"**{_fmt_int(qc_report.removed_proteins)}** segment record(s) "
                f"were dropped by the protein-annotation check — their GenBank "
                f"CDS count did not match `{cfg_path}` for their segment. "
                f"Failing records appear in `_qc_removed.tsv` with reason "
                f"`protein_count_mismatch:segment=<seg>:got=<n>:"
                f"expected_one_of=[...]`."
            )
        elif min_proteins is not None:
            extra_lines.append(
                f"**{_fmt_int(qc_report.removed_proteins)}** sequence(s) were "
                f"dropped by the protein-annotation check "
                f"(`qc.protein_annotation.min_proteins = {min_proteins}`). "
                f"Failing records appear in `_qc_removed.tsv` with reason "
                f"`protein_count_below_min:<n><{min_proteins}`."
            )
        else:
            extra_lines.append(
                f"**{_fmt_int(qc_report.removed_proteins)}** record(s) were "
                f"dropped by the protein-annotation check (see `_qc_removed.tsv` "
                f"for per-record reasons starting with `protein_count_`)."
            )
    if qc_report.removed_protein_quality:
        pq_cfg = (qc_cfg.get("protein_quality") or {})
        mbf = pq_cfg.get("max_bad_fraction", 0.05)
        unit = "isolates" if cfg.get("segmented", {}).get("enabled") else "sequences"
        extra_lines.append(
            f"**{_fmt_int(qc_report.removed_protein_quality)}** {unit} were "
            f"dropped by the protein-quality check — a CDS protein carried "
            f"more than **{mbf:.0%}** ambiguous residues (X/B/Z/J; the "
            f"amino-acid analogue of the nucleotide ambiguity filter), which "
            f"fails its segment and drops the whole "
            f"{'isolate' if unit == 'isolates' else 'sequence'}. Dropped "
            f"records appear in `_qc_removed.tsv` with reason "
            f"`protein_quality:...`."
        )
    if qc_report.removed_length_by_segment:
        per_seg = qc_report.removed_length_by_segment
        # The per-segment counter is in isolates (one bad segment drops the
        # whole isolate), so summing too_short + too_long gives the total
        # isolates lost — the actionable number for a bench scientist. The
        # raw qc_report.removed_length counter is in segments and would
        # mislead the reader, so we deliberately do not surface it here.
        total_isolates = sum(
            c.get("too_short", 0) + c.get("too_long", 0)
            for c in per_seg.values()
        )
        breakdown_bits: list[str] = []
        for seg_name in sorted(per_seg.keys()):
            counts = per_seg[seg_name]
            if counts.get("too_short"):
                breakdown_bits.append(f"{seg_name} too short: {counts['too_short']}")
            if counts.get("too_long"):
                breakdown_bits.append(f"{seg_name} too long: {counts['too_long']}")
        breakdown = "; ".join(breakdown_bits)
        extra_lines.append(
            f"**{_fmt_int(total_isolates)}** isolate(s) were dropped by the "
            f"per-segment length filter (configured bounds in "
            f"`segmented.viruses.*.segment_lengths`): {breakdown}."
        )
    if qc_report.removed_incomplete_isolates:
        extra_lines.append(
            f"**{_fmt_int(qc_report.removed_incomplete_isolates)}** isolates "
            f"were dropped during segmented-completeness filtering (missing "
            f"one or more expected segments, or missing a marker protein "
            f"required for amino-acid clustering)."
        )
    if qc_report.removed_taxonomy_mismatch:
        rank = (
            (cfg.get("segmented", {}) or {})
            .get("taxonomy_consistency", {})
            .get("rank", "species")
        )
        extra_lines.append(
            f"**{_fmt_int(qc_report.removed_taxonomy_mismatch)}** segments "
            f"(belonging to isolates whose segments resolved to different "
            f"taxa at the **{rank}** rank) were removed by the taxonomy-"
            f"consistency check — typically reassortants or `/isolate` "
            f"identifier collisions across distinct viruses."
        )
    if qc_report.removed_strain_collisions:
        extra_lines.append(
            f"**{_fmt_int(qc_report.removed_strain_collisions)}** records "
            f"were dropped by the strain-collision detector "
            f"(`/strain`-derived `isolate_id`s that collided across "
            f"different submitters)."
        )
    if qc_report.removed_extra_segments:
        extra_lines.append(
            f"**{_fmt_int(qc_report.removed_extra_segments)}** isolate(s) "
            f"were dropped by the extra-segments check "
            f"(`segmented.extra_segments_action: drop`) — their segment "
            f"set carried names outside the configured `segments` list, "
            f"and the entire isolate was removed (every segment recorded "
            f"in `_qc_removed.tsv` with reason `extra_segments:<extras>`)."
        )
    if qc_report.removed_hmm_failed:
        hmm_rt = cfg.get("_hmm_runtime", {}) or {}
        hmm_cfg = hmm_rt.get("hmm_cfg") or (cfg.get("hmm", {}) or {})
        breakdown_bits: list[str] = []
        for key, count in sorted(
            qc_report.removed_hmm_by_marker.items(),
            key=lambda kv: -kv[1],
        )[:5]:
            breakdown_bits.append(f"`{key}` ({_fmt_int(count)})")
        breakdown = ", ".join(breakdown_bits) if breakdown_bits else "—"
        unit = (
            "isolates" if cfg.get("segmented", {}).get("enabled") else "sequences"
        )
        rel = hmm_cfg.get("relative_length_cutoff", 0.5)
        ev = hmm_cfg.get("default_evalue", 1.0e-5)
        use_ga = hmm_cfg.get("use_ga_when_available", True)
        gate_phrase = (
            f"the Pfam gathering threshold (GA) where available "
            f"(otherwise E ≤ {ev:g})"
            if use_ga
            else f"E ≤ {ev:g}"
        )
        # Records with no annotated proteins fail this check without any
        # marker being at fault; say how many of the total they are, so the
        # figure is not read as that many missing or divergent markers.
        n_no_proteins = sum(
            count for key, count in qc_report.removed_hmm_by_marker.items()
            if str(key).split(":")[-1] == "no_annotated_proteins"
        )
        no_proteins_note = (
            f" Of these, **{_fmt_int(n_no_proteins)}** carried no annotated "
            f"proteins at all in their GenBank record(s) "
            f"(`no_annotated_proteins`), so no marker could be tested — "
            f"these are un-annotated records, not marker failures."
            if n_no_proteins else ""
        )
        n_not_retrieved = sum(
            count for key, count in qc_report.removed_hmm_by_marker.items()
            if str(key).split(":")[-1] == "record_not_retrieved"
        )
        if n_not_retrieved:
            no_proteins_note += (
                f" A further **{_fmt_int(n_not_retrieved)}** could not be "
                f"tested because their GenBank record could not be "
                f"retrieved on this run (`record_not_retrieved`: a network "
                f"failure, or NCBI did not return the record — see "
                f"`{{prefix}}_lookup_failures.tsv`); this says nothing "
                f"about the records' annotation, and a re-run asks for "
                f"them again."
            )
        extra_lines.append(
            f"**{_fmt_int(qc_report.removed_hmm_failed)}** {unit} were "
            f"dropped by the HMM-based identity QC (HMMER hmmscan; "
            f"{_CITATIONS['hmmer']}) — each marker's configured HMM(s) "
            f"had to hit a CDS with {gate_phrase} AND the alignment span "
            f"had to cover ≥ {rel:.0%} of the HMM model length. Top "
            f"reasons: {breakdown}.{no_proteins_note}"
        )
        hmm_complete = _complete_isolates_removed(
            qc_report, cfg, "hmm_complete_isolates",
            qc_report.removed_hmm_failed, "hmm_isolates_pre_assembly",
        )
        if hmm_complete:
            extra_lines.append(hmm_complete)

    length_bits = _marker_length_bound_bits(cfg)
    skipped = bool((getattr(qc_report, "display", None) or {}).get(
        "marker_length_skipped"
    ))
    if length_bits and skipped:
        extra_lines.append(
            f"Length ranges were configured for the marker proteins "
            f"({'; '.join(length_bits)}) but were **not applied** in this "
            f"run: the check needs the GenBank coding-sequence translations, "
            f"which were not fetched (`--no-resolve`)."
        )
    elif length_bits:
        segmented = bool(cfg.get("segmented", {}).get("enabled"))
        unit = "isolates" if segmented else "sequences"
        whole = "the whole isolate" if segmented else "the sequence"
        sentence = (
            f"Marker proteins were additionally required to fall within "
            f"configured length ranges (amino acids, inclusive): "
            f"{'; '.join(length_bits)}. A marker protein that was identified "
            f"but lay outside its range removed {whole}"
        )
        n_len = qc_report.removed_marker_length
        if n_len:
            by = ", ".join(
                f"`{k}` ({_fmt_int(v)})"
                for k, v in sorted(
                    qc_report.removed_marker_length_by_marker.items(),
                    key=lambda kv: (-kv[1], str(kv[0])),
                )
            )
            sentence += (
                f"; **{_fmt_int(n_len)}** {unit} were removed this way "
                f"(failing markers: {by}; a record outside the range on "
                f"several markers is listed under each)."
            )
            len_complete = _complete_isolates_removed(
                qc_report, cfg, "length_complete_isolates",
                n_len, "length_isolates_pre_assembly",
            )
            if len_complete:
                sentence += " " + len_complete
        else:
            sentence += f"; no {unit} were removed this way."
        alphabet = (cfg.get("clustering", {}) or {}).get(
            "alphabet_for_clustering", "protein"
        )
        if alphabet == "nucleotide":
            sentence += (
                " Clustering itself used nucleotide sequences; the same "
                "ranges decided which coding sequence represented each "
                "marker in the per-protein FASTA files and in the trees."
            )
        else:
            sentence += (
                " The same ranges decided which coding sequence represented "
                "each marker in clustering, in the per-protein FASTA files "
                "and in the trees."
            )
        extra_lines.append(sentence)

    # 5'-completeness of the marker proteins (qc.marker_completeness).
    # The CONFIGURED value, not `require_met_start_active`: when the stage
    # skipped the check this prose has to say so (next branch), which it
    # cannot do if the helper reports the requirement as absent.
    if require_met_start_from_cfg(cfg):
        display = getattr(qc_report, "display", None) or {}
        segmented = bool(cfg.get("segmented", {}).get("enabled"))
        unit = "isolates" if segmented else "sequences"
        whole = "the whole isolate" if segmented else "the sequence"
        if display.get("marker_completeness_skipped"):
            extra_lines.append(
                "Marker proteins were configured to be required 5'-complete "
                "but the check was **not applied** in this run: it needs the "
                "GenBank coding-sequence translations, which were not fetched "
                "(`--no-resolve`)."
            )
        else:
            sentence = (
                "Marker proteins were additionally required to be "
                "**5'-complete**: a complete coding sequence translates from "
                "an initial methionine, so a marker whose translation began "
                "elsewhere was treated as a 5'-partial record and removed "
                f"{whole} (`qc.marker_completeness.require_met_start`). This "
                "catches truncations a length range cannot, because a short "
                "N-terminal truncation still falls inside the range"
            )
            n_mc = qc_report.removed_marker_completeness
            also = display.get("marker_completeness_also_length", 0)
            if n_mc:
                by = ", ".join(
                    f"`{k}` ({_fmt_int(v)})"
                    for k, v in sorted(
                        qc_report.removed_marker_completeness_by_marker.items(),
                        key=lambda kv: (-kv[1], str(kv[0])),
                    )
                )
                sentence += (
                    f"; **{_fmt_int(n_mc)}** {unit} were removed this way "
                    f"(failing markers: {by})."
                )
                mc_complete = _complete_isolates_removed(
                    qc_report, cfg, "completeness_complete_isolates",
                    n_mc, "completeness_isolates_pre_assembly",
                )
                if mc_complete:
                    sentence += " " + mc_complete
                if also:
                    sentence += (
                        f" A further **{_fmt_int(also)}** {unit} carried a "
                        f"5'-partial marker but also fell outside a length "
                        f"range, and are counted under the ranges above."
                    )
            elif also:
                # Length takes precedence in the counters, so a run whose
                # truncated records all break a range too would otherwise
                # read as "this check removed nothing".
                sentence += (
                    f"; no {unit} were removed by this check alone — the "
                    f"**{_fmt_int(also)}** that carried a 5'-partial marker "
                    f"also fell outside a length range and are counted under "
                    f"the ranges above."
                )
            else:
                sentence += f"; no {unit} were removed this way."
            sentence += (
                " The same requirement decided which coding sequence "
                "represented each marker in clustering, in the per-protein "
                "FASTA files and in the trees."
            )
            extra_lines.append(sentence)

    # Credit the setting that actually kept each record: a listed partial
    # record is waived WITHOUT protect_qc, and the partial-records paragraph
    # covers it, so it must not be attributed to the force-keep list here.
    _forced = [p for p in qc_report.protected
               if p.get("via", "protect_qc") == "protect_qc"]
    _waived = [p for p in qc_report.protected
               if p.get("via", "protect_qc") != "protect_qc"]
    if _waived:
        n_ids = len({p["id"] for p in _waived})
        stages = sorted({p["stage"] for p in _waived})
        extra_lines.append(
            f"**{_fmt_int(n_ids)}** listed partial-gene record(s) "
            f"(`overrides.partial_records`) were **kept despite failing** "
            f"the {', '.join(f'`{s}`' for s in stages)} check(s), which "
            f"listing a partial record waives; see "
            f"`{{prefix}}_overrides.tsv` (`kept_by` = `partial_records`)."
        )
    if _forced:
        n_ids = len({p["id"] for p in _forced})
        stages = sorted({p["stage"] for p in _forced})
        extra_lines.append(
            f"**{_fmt_int(n_ids)}** sequence(s) of special importance were "
            f"**kept despite failing QC** via the force-keep override list "
            f"(`overrides.protect_qc`) — they would otherwise have been dropped "
            f"at the {', '.join(f'`{s}`' for s in stages)} stage(s). Every "
            f"rescued record (and the reason it would have been removed) is "
            f"listed in `{{prefix}}_overrides.tsv`."
        )

    extra_block = ("\n\n" + " ".join(extra_lines)) if extra_lines else ""
    return f"## Quality control\n\n{basic}{extra_block}\n"


def _codon_partition_used(cfg: dict) -> str:
    """The codon-tree partition that actually ran (``codon_position`` /
    ``none``): the driver's record when there is one, else the config."""
    ran = (cfg.get("_codon_runtime") or {}).get("partition")
    if ran:
        return str(ran)
    return str(
        ((cfg.get("phylo", {}) or {}).get("codon_tree") or {})
        .get("partition", "codon_position")
    )


def _complete_isolates_removed(
    qc_report: QCReport, cfg: dict, gate_key: str, total: int, pre_key: str,
) -> str:
    """Sentence saying how many isolates an isolate-level gate removed while
    they still had every expected segment ("" when not applicable).

    The gate runs before isolate assembly, so part of its total were already
    incomplete. Isolates removed later by the same rule at assembly (the
    backstop) are complete by construction and are added back in. Reads only
    ``qc_report.display`` (with defaults) so it never fails on a report that
    lacks the figures.
    """
    if not (cfg.get("segmented", {}) or {}).get("enabled") or not total:
        return ""
    d = getattr(qc_report, "display", None) or {}
    gate_complete = d.get(gate_key)
    if gate_complete is None:
        return ""
    gate_total = d.get(pre_key, total)
    complete = gate_complete + max(0, total - gate_total)
    virus = get_virus_config(cfg) or {}
    nseg = len(virus.get("segments") or [])
    seg_txt = f"all {nseg} expected segments" if nseg else "every expected segment"
    return (
        f"Of these {_fmt_int(total)} isolates, **{_fmt_int(complete)}** "
        f"carried {seg_txt}; the others were already missing a segment and "
        f"would have been removed at isolate assembly regardless."
    )




def _marker_length_bound_bits(cfg: dict) -> list[str]:
    """``["segment `5` 485–510 aa", ...]`` for every cluster marker that
    declares ``length_aa`` (segment_markers / clustering.cluster_protein).
    Parsed with the pickers' own ``parse_length_bounds``, so the prose can
    never describe a range the pipeline read differently."""
    def _range(raw) -> Optional[str]:
        bounds = parse_length_bounds(raw)
        if bounds is None:
            return None
        lo, hi = bounds
        if lo is not None and hi is not None:
            return f"{lo}–{hi} aa"
        if lo is not None:
            return f"≥ {lo} aa"
        return f"≤ {hi} aa"

    bits: list[str] = []
    if (cfg.get("segmented", {}) or {}).get("enabled"):
        virus = get_virus_config(cfg) or {}
        sm = virus.get("segment_markers") or {}
        segments = list(virus.get("segments") or [])
        for seg in segments + [s for s in sm if s not in segments]:
            r = _range((sm.get(seg) or {}).get("length_aa"))
            if r:
                bits.append(f"segment `{seg}` {r}")
    else:
        for entry in (cfg.get("clustering", {}) or {}).get("cluster_protein", []) or []:
            if not isinstance(entry, dict):
                continue
            r = _range(entry.get("length_aa"))
            if r:
                name = entry.get("name") or ",".join(entry.get("hmms") or entry.get("aliases") or [])
                bits.append(f"`{name}` {r}")
    return bits


def _render_segmented(cfg: dict, qc_report: QCReport,
                      complete_isolates: Optional[dict],
                      segment_names: Optional[list]) -> str:
    if not cfg.get("segmented", {}).get("enabled"):
        return ""
    virus_cfg = (cfg.get("segmented", {}).get("viruses") or {}).get(
        cfg.get("segmented", {}).get("virus") or "", {}
    )
    expected = virus_cfg.get("expected_segments")
    segs = segment_names or virus_cfg.get("segments") or []
    seg_str = ", ".join(segs) if segs else "the expected segments"
    n_complete = len(complete_isolates) if complete_isolates else None
    n_final = qc_report.final_survivors if qc_report.final_survivors is not None else None
    return (
        f"## Segmented-virus handling\n\n"
        f"Sequences were processed in segmented-virus mode with "
        f"**{expected}** expected segments per isolate ({seg_str}). "
        f"Records were grouped by isolate using the GenBank `/isolate` "
        f"qualifier as the primary key, with `/strain` as a fallback "
        f"(provenance is recorded in the `isolate_id_source` column of "
        f"the per-isolate output TSV). "
        f"**{_fmt_int(n_complete)}** complete isolates carrying all "
        f"**{expected}** expected segments survived completeness "
        f"filtering, of which **{_fmt_int(n_final)}** reached the "
        f"clustering step after all QC stages.\n"
    )


def _render_selection(cfg: dict, result: RunResult, qc_report: QCReport) -> str:
    cluster_cfg = cfg.get("clustering", {}) or {}
    backend = cluster_cfg.get("backend", "mmseqs2")
    alphabet = cluster_cfg.get("alphabet_for_clustering", "protein")
    segmented = bool(cfg.get("segmented", {}).get("enabled"))
    n_input_to_clust = qc_report.final_survivors if qc_report.final_survivors is not None else None
    n_reps = len(result.representatives)
    n_clusters = len(result.clusters)
    priority = ", ".join(cfg.get("representative", {}).get("priority", []))

    if backend == "cdhit":
        tool_name = "cd-hit" if alphabet == "protein" else "cd-hit-est"
        tool_cite = _CITATIONS["cd-hit"]
    else:
        tool_name = "MMseqs2"
        tool_cite = _CITATIONS["mmseqs"]

    bounded = bool(_marker_length_bound_bits(cfg))
    in_range = (
        ", restricted to the marker's configured length range" if bounded else ""
    )
    hmm_in_range = (
        " and lying inside the marker's configured length range" if bounded else ""
    )
    if alphabet == "protein" and segmented:
        input_desc = (
            f"**{_fmt_int(n_input_to_clust)} per-isolate concatenated "
            f"marker-protein sequences** (one marker per segment — longest "
            f"CDS by default, overridable via `cluster_protein` aliases"
            f"{in_range} — joined in canonical segment order)"
        )
    elif alphabet == "protein" and cluster_cfg.get("concatenate_markers"):
        input_desc = (
            f"**{_fmt_int(n_input_to_clust)} concatenated marker-protein "
            f"sequences** (the marker CDS from every `cluster_protein` "
            f"spec joined in declared order — `concatenate_markers: true`)"
        )
    elif alphabet == "protein":
        input_desc = (
            f"**{_fmt_int(n_input_to_clust)} marker-protein sequences** "
            f"(longest CDS per record by default, overridable via "
            f"`cluster_protein` aliases{in_range})"
        )
    elif segmented:
        input_desc = (
            f"**{_fmt_int(n_input_to_clust)} per-isolate concatenated "
            f"nucleotide sequences** (per-segment sequences joined "
            f"head-to-tail in canonical segment order)"
        )
    else:
        input_desc = (
            f"**{_fmt_int(n_input_to_clust)} input nucleotide sequences**"
        )

    mode_desc = _describe_mode(result.mode, cfg)
    mode_desc += _threshold_search_sentence(result)
    rep_unit = "representative isolates" if segmented else "representative sequences"

    diversity_cutoffs = cluster_cfg.get("diversity_curve_cutoffs") or []
    if diversity_cutoffs:
        cutoffs_str = ", ".join(f"{c:g}" for c in sorted(diversity_cutoffs, reverse=True))
        diversity_sentence = (
            f" For comparison and as a diagnostic of within-stratum "
            f"sequence diversity, the same clustering backend was also "
            f"run at fixed identity thresholds ({cutoffs_str}) for each "
            f"clustered stratum; the resulting cluster counts are "
            f"reported in `{{prefix}}_group_counts.tsv` and did not "
            f"influence representative selection."
        )
    else:
        diversity_sentence = ""

    force_select_sentence = ""
    if result.force_selected:
        from collections import Counter

        counts = Counter(e["action"] for e in result.force_selected)
        applied = sum(v for k, v in counts.items() if k != "unavailable")
        bits = []
        if counts.get("elected_representative"):
            bits.append(
                f"{counts['elected_representative']} won their cluster's "
                f"representative slot"
            )
        if counts.get("split_singleton"):
            bits.append(
                f"{counts['split_singleton']} were split into singleton "
                f"clusters (multiple pinned members in one cluster)"
            )
        if counts.get("added_representative"):
            bits.append(
                f"{counts['added_representative']} were added as singletons "
                f"(diversity-deselected)"
            )
        if counts.get("already_representative"):
            bits.append(
                f"{counts['already_representative']} were already "
                f"representatives"
            )
        detail = ("; ".join(bits) + ".") if bits else ""
        force_select_sentence = (
            f" **{_fmt_int(applied)}** sequence(s) of special importance were "
            f"**force-selected** as representatives via the override list "
            f"(`overrides.force_select`): {detail}"
        )
        if counts.get("unavailable"):
            force_select_sentence += (
                f" (**{counts['unavailable']}** pinned id(s) could not be "
                f"selected — they did not survive QC; pair with "
                f"`overrides.protect_qc` to keep them.)"
            )
        force_select_sentence += (
            " The per-sequence actions are listed in "
            "`{prefix}_force_selected.tsv`."
        )

    group_sentence = (
        _group_assignment_sentence(result, segmented)
        + _annotate_sentence(cfg, segmented)
        + _label_report_sentence(qc_report, segmented)
    )

    hmm_sentence = ""
    hmm_rt = cfg.get("_hmm_runtime", {}) or {}
    if hmm_rt.get("active"):
        hmm_cfg = cfg.get("hmm", {}) or {}
        user_db = hmm_cfg.get("database")
        db_desc = (
            "the bundled viral-core profile set (Pfam-A subset; "
            f"{_CITATIONS['pfam']})"
            if not user_db
            else f"a user-supplied HMM database (`{user_db}`)"
        )
        # The drop count is already detailed in the Quality control section's
        # HMM-QC bullet; here we just reference the upstream gate and note
        # how it shaped the input to clustering.
        hmm_sentence = (
            f" The clustering input was pre-filtered by an HMM-based "
            f"identity QC step "
            f"(HMMER hmmscan v{detect_tool_versions().get('hmmscan') or '?'}; "
            f"{_CITATIONS['hmmer']}) against {db_desc} — see the Quality "
            f"control section above for the per-marker drop breakdown. "
            f"When `alphabet_for_clustering=protein`, the marker CDS for "
            f"each surviving sequence/segment is then chosen as the "
            f"longest CDS satisfying any of the configured HMM tokens"
            f"{hmm_in_range}."
        )
        if cluster_cfg.get("concatenate_markers") and not segmented:
            hmm_sentence += (
                " With `concatenate_markers: true`, one such marker CDS is "
                "selected per `cluster_protein` spec and their amino-acid "
                "sequences are concatenated in declared spec order to form "
                "the clustering string; a sequence missing any required "
                "marker is dropped."
            )

    if _is_diversity_only(result):
        # global -n: alignment-free MaxMin sampling, no clustering binary,
        # no within-cluster rep election, no diversity-curve diagnostic.
        lead = (
            f"Representatives were selected from {input_desc} by "
            f"**alignment-free maximum-diversity sampling** (MaxMin on a "
            f"k-mer Jaccard distance — the `global --n-select` path), so no "
            f"sequence-identity clustering step (MMseqs2 / cd-hit) was run "
            f"and each of the **{_fmt_int(n_reps)} {rep_unit}** is its own "
            f"singleton.{hmm_sentence}{force_select_sentence} "
        )
    else:
        lead = (
            f"Clustering was performed on {input_desc} using **{tool_name}** "
            f"({tool_cite}; {_clustering_settings_phrase(cfg)}). {mode_desc}{group_sentence}{hmm_sentence} Within each cluster the "
            f"representative was chosen by the configured priority "
            f"(**{priority}**, with sequence length as the final tiebreaker). "
            f"The final set contains **{_fmt_int(n_reps)} {rep_unit}** "
            f"across **{_fmt_int(n_clusters)} cluster(s)**.{diversity_sentence}"
            f"{force_select_sentence} "
        )
    return (
        f"## Representative selection\n\n"
        f"{lead}"
        f"Taxonomic diversity at each rank across three pipeline stages "
        f"(pre-QC, pre-clustering, and representatives — so a whole genus or "
        f"family eliminated by a QC filter is visible rather than silent), "
        f"with per-taxon {rep_unit.split()[-1]} counts (the top 20 by member "
        f"count for high-diversity ranks), is reported in "
        f"`{{prefix}}_taxonomic_report.txt`; any genus-or-higher taxon present "
        f"in the input but with zero post-QC survivors is additionally flagged "
        f"in `{{prefix}}_flags.txt` and on the console. When polyprotein "
        f"slicing is configured, a clade whose peptides are almost entirely "
        f"uncovered by its best-matching spec (a peptide-coverage \"wall of "
        f"zeros\", i.e. mistuned or missing profiles for that clade) is flagged "
        f"the same way. A parallel "
        f"per-protein coverage and length-statistics report (one column "
        f"per declared marker / extra_protein, four sub-tables per rank "
        f"from subgenus to class, plus a trailing HMM-architecture "
        f"section) is written to `{{prefix}}_protein_taxonomic_report.txt`, "
        f"and a corresponding per-rank **NT length-statistics report** "
        f"(per-segment columns + a `total` column in segmented mode, a "
        f"single `genome` column otherwise) is written to "
        f"`{{prefix}}_nucleotide_taxonomic_report.txt`. "
        f"Each of these four `.txt` reports is accompanied by a "
        f"machine-readable **tidy long-format TSV** "
        f"(`{{prefix}}_*_taxonomic_report.tsv`) — one row per "
        f"(rank, pool, taxon, spec, metric) observation, with a "
        f"shared 8-column schema across all four files so downstream "
        f"analysis (Excel pivot tables, R/pandas) can read them as-is. "
        f"When the representatives span more than one viral subtype "
        f"(serotype, e.g. influenza H5N1), a subtype-distribution report "
        f"(`{{prefix}}_subtype_report.txt` and a tidy "
        f"`{{prefix}}_subtype_report.tsv` sharing the same 8-column schema) "
        f"is also written, giving each serotype's pre- and post-clustering "
        f"{rep_unit.split()[-1]} count. "
        f"For each declared marker spec "
        f"(`clustering.cluster_protein` in non-segmented mode, "
        f"`virus.segment_markers` / `virus.cluster_protein` in segmented "
        f"mode), the satisfying CDS from each representative was also "
        f"written, unaligned, to "
        f"`{{prefix}}_per_protein_fasta/{{prefix}}_<marker>.fasta` "
        f"(one file per marker, headers identical to the all-proteins "
        f"FASTA above) so the per-marker protein set can be re-aligned "
        f"or rebuilt into trees without re-extracting. "
        f"Any **accessory proteins** declared in `extra_protein:` "
        f"(proteins that are sparse across taxa and therefore unsuitable "
        f"for clustering — e.g. coronavirus ORF7) were extracted with "
        f"the same selection chain, with two safeguards against "
        f"mislabelled GenBank `/product` annotations: an accessory "
        f"protein matched by name (alias) never took a CDS that a "
        f"profile-HMM-defined protein in the same segment or sequence had "
        f"already been assigned, and an optional amino-acid length range "
        f"(`length_aa`) excluded out-of-range candidates. They were "
        f"written to "
        f"`{{prefix}}_extra_protein_fasta/{{prefix}}_<name>.fasta`; "
        f"under `--per-protein-phylo` a separate tree per entry is also "
        f"emitted into `{{prefix}}_extra_protein/`.\n"
    )


def _extra_keys_note(cfg: dict) -> str:
    """Prose for ``phylo.monophyly.extra_keys`` — the non-rank groupings.

    Worth its own sentence in Methods because it changes what the report
    MEANS: without it, a one-species dataset produces rows that are all
    trivially monophyletic, and an empty segment-status matrix that must not
    be read as "no reassortment".
    """
    keys = [
        str(k) for k in
        ((cfg.get("phylo", {}) or {}).get("monophyly", {}) or {}).get(
            "extra_keys"
        ) or [] if str(k).strip()
    ]
    if not keys:
        return ""
    names = ", ".join(f"`{k}`" for k in keys)
    return (
        f"Alongside the taxonomic ranks, the non-rank grouping(s) {names} "
        f"were assessed in the same way (`phylo.monophyly.extra_keys`), each "
        f"appearing in the report's `rank` column: for a virus whose "
        f"taxonomy is flat — a single species across the whole dataset — "
        f"these are the groupings in which reassortment is actually "
        f"visible, and the rank rows alone would be uninformative. "
    )


def _annotate_sentence(cfg: dict, segmented: bool) -> str:
    """Methods prose for ``annotate.table`` labels: which columns were
    attached, how many records they bound, and where they are emitted.

    Separate from :func:`_group_assignment_sentence` because annotation and
    stratification are different claims: one says what the records were
    labelled, the other says how they were chosen.
    """
    from ..annotate import ANNOTATE_RUNTIME, annotate_stats

    stats = annotate_stats(cfg)
    if not stats:
        return ""
    runtime = (cfg.get(ANNOTATE_RUNTIME) or {})
    name = Path(str(runtime.get("table", ""))).name
    unit = "isolates" if segmented else "sequences"
    out = ""
    for field, c in stats.items():
        out += (
            f" External labels for `{field}` were attached from a "
            f"user-supplied metadata table (`{name}`): "
            f"**{_fmt_int(c['bound'])} of {_fmt_int(c['n'])}** {unit} matched "
            f"a table row (by accession, id, isolate name or strain, ignoring "
            f"case and accession version"
            + ("; an isolate is matched through any of its segments' "
               "accessions" if segmented else "")
            + ")."
        )
        if c.get("unknown"):
            out += (
                f" {_fmt_int(c['unknown'])} matched no row and were labelled "
                f"`Unknown`."
            )
        if c.get("conflict"):
            out += (
                f" {_fmt_int(c['conflict'])} whose rows disagreed were "
                f"labelled `Conflict`."
            )
    out += (
        " These labels did not affect which sequences were selected; they "
        "are emitted as `[<field>=<value>]` tags in the protein FASTA "
        "headers and as `repseq:<field>` properties on every tree leaf."
    )
    return out


def _label_report_sentence(qc_report: QCReport, segmented: bool) -> str:
    """Methods prose for the label reports (``{prefix}_<label>_report.*``):
    which were written, whether the pre-QC column could be given, and how
    many values QC removed in full."""
    status = (getattr(qc_report, "display", None) or {}).get("label_reports")
    if not status:
        return ""
    unit = "isolates" if segmented else "sequences"
    files = ", ".join(f"`{s['file']}`" for s in status.values())
    names = ", ".join(f"`{k}`" for k in status)
    out = (
        f" The distribution of each label's values ({names}) across the "
        f"post-QC pool and the representatives is reported in {files}, each "
        f"with a tidy `.tsv` companion sharing the 8-column schema of the "
        f"taxonomic-report TSVs; counts are {unit}."
    )
    with_pre = [k for k, s in status.items() if s.get("pre_qc")]
    without = [k for k, s in status.items() if not s.get("pre_qc")]
    if with_pre:
        out += (
            f" For {', '.join(f'`{k}`' for k in with_pre)}, a leading pre-QC "
            f"column counts the rows of the label's metadata table matched by "
            f"the input records before any QC removal, so a value removed in "
            f"full by QC is visible rather than silent; any such value is "
            f"also flagged in `{{prefix}}_flags.txt` and on the console."
        )
    if without:
        out += (
            f" No pre-QC column is given for "
            f"{', '.join(f'`{k}`' for k in without)}, because those values do "
            f"not come from a table that could be matched to the input "
            f"records before QC (input records are matched by accession or "
            f"id at that point; isolate names are read later)."
        )
    elim = getattr(qc_report, "eliminated_labels", None) or []
    if elim:
        per: dict[str, int] = {}
        for e in elim:
            per[e["label"]] = per.get(e["label"], 0) + 1
        out += " " + "; ".join(
            f"**{n}** `{k}` value(s) present in the input had no post-QC member"
            for k, n in per.items()
        ) + "."
    return out


def _group_assignment_sentence(result: RunResult, segmented: bool) -> str:
    """Methods prose for the custom / hybrid group labels: where they came
    from (metadata table coverage) and where they are listed."""
    if not result.group_assignments:
        return ""
    unit = "isolates" if segmented else "sequences"
    snapshot = result.config_snapshot or {}
    table = snapshot.get("metadata_table")
    coverage = snapshot.get("table_coverage") or {}
    out = ""
    if table and coverage:
        name = Path(table).name
        fallback_groups: set[str] = set()
        for field, c in coverage.items():
            out += (
                f" Group labels for `{field}` were read from a user-supplied "
                f"metadata table (`{name}`): **{_fmt_int(c['table'])} of "
                f"{_fmt_int(c['n'])}** {unit} matched a table row (by "
                f"accession, id, isolate name or strain, ignoring case and "
                f"accession version"
                + ("; an isolate is matched through any of its segments' "
                   "accessions" if segmented else "")
                + ")."
            )
            if c.get("other"):
                out += (
                    f" {_fmt_int(c['other'])} took their label from a "
                    f"sequence attribute, taxonomy rank or header pattern "
                    f"instead."
                )
            if c.get("unknown"):
                fallback_groups.add("Unknown")
                out += (
                    f" {_fmt_int(c['unknown'])} without a label formed an "
                    f"`Unknown` group."
                )
            if c.get("conflict"):
                fallback_groups.add("Conflict")
                out += (
                    f" {_fmt_int(c['conflict'])} whose table rows disagreed "
                    f"formed a `Conflict` group."
                )
        if fallback_groups:
            names = " and ".join(f"`{g}`" for g in sorted(fallback_groups, reverse=True))
            out += (
                f" The {names} group{'s were' if len(fallback_groups) > 1 else ' was'} "
                f"sampled like any other group."
            )
    out += (
        f" The label of every {unit[:-1]}, and how it was assigned, is "
        f"listed in `{{prefix}}_group_assignments.tsv`."
    )
    return out


def _threshold_search_sentence(result: RunResult) -> str:
    """How the per-group threshold search resolved a target it could not hit
    exactly — a Methods claim, because it decides how many representatives
    each stratum actually contributed.

    Keyed on ``overflow`` being present in the mode's config snapshot, which
    is true of exactly the seven modes that bisect per group. ``clustered``
    cannot carry that: ``global`` sets it for its single fixed-threshold
    pass, so gating on it described a bracketed search, a resolution and an
    ``--overflow`` setting to every ``global -T`` run, none of which exist
    there.
    """
    snapshot = result.config_snapshot or {}
    if "overflow" not in snapshot:
        return ""
    if not (result.group_stats and any(g.clustered for g in result.group_stats)):
        return ""
    overflow = snapshot.get("overflow", "keep")
    if overflow == "trim":
        rule = (
            "the smallest count above it was taken and pared to exactly the "
            "target by the same maximum-diversity sampler used elsewhere "
            "(`--overflow trim`)"
        )
    else:
        rule = (
            "whichever of the two was closer to the target was kept, ties "
            "resolved upward (`--overflow keep`)"
        )
    return (
        " Because cluster count is a step function of the identity "
        "threshold, an exact target is not always attainable: the search "
        f"bisected to a resolution of {THRESHOLD_RESOLUTION:g} identity "
        "units and bracketed the target between the nearest attainable "
        "counts below and above it, and where no threshold yielded the "
        f"target exactly, {rule}. Where only one side was attainable it was "
        "taken whatever its distance from the target, so a stratum whose "
        "cluster count never reaches the target (a clonal clade that does "
        "not split at any identity) contributed fewer representatives than "
        "requested, and one whose count never falls to it contributed more. "
        "Every stratum's achieved count, and the identity it was clustered "
        "at, is recorded in `{prefix}_group_counts.tsv`."
    )


def _describe_mode(mode: str, cfg: dict) -> str:
    """One-sentence prose description of the selection mode."""
    descriptions = {
        "global":      "A single global clustering pass was applied.",
        "taxonomic1":  "Sequences were stratified by taxonomic rank and a "
                       "binary search over the identity threshold selected a "
                       "target number of representatives per group.",
        "taxonomic2":  "Sequences were stratified hierarchically across "
                       "multiple taxonomic ranks; representatives were "
                       "selected at each nested level.",
        "host":        "Sequences were stratified by host organism and a "
                       "binary search over the identity threshold selected a "
                       "target number of representatives per host.",
        "temporal":    "Sequences were stratified by collection time window "
                       "and a binary search over the identity threshold "
                       "selected a target number of representatives per "
                       "window.",
        "geographic":  "Sequences were stratified by country of origin and a "
                       "binary search over the identity threshold selected a "
                       "target number of representatives per country.",
        "custom":      "Sequences were stratified by a user-defined metadata "
                       "field and a binary search over the identity threshold "
                       "selected a target number of representatives per "
                       "group.",
        "hybrid":      "Sequences were stratified across multiple metadata "
                       "dimensions simultaneously; representatives were "
                       "selected per multi-dimensional group.",
    }
    return descriptions.get(mode, f"Selection mode: `{mode}`.")


def _read_iqtree_model_file(cfg: dict) -> dict[str, str]:
    """Load ``{prefix}_iqtree_model.txt`` into ``{label: model}``.

    The file is written by the phylo pipeline after parsing the actual
    ModelFinder picks out of IQ-TREE's ``.iqtree`` report. Returns ``{}``
    when the file is absent (FastTree run, IQ-TREE soft-failed, or the
    parser couldn't locate the picks) — the renderer falls back to the
    generic "ModelFinder for substitution-model selection" prose.
    """
    try:
        out_dir = Path(cfg["output"]["dir"])
        prefix = cfg["output"].get("prefix", "repseq")
    except (KeyError, TypeError):
        return {}
    path = out_dir / f"{prefix}_iqtree_model.txt"
    if not path.exists():
        return {}
    chosen: dict[str, str] = {}
    try:
        for line in path.read_text().splitlines():
            line = line.strip()
            if not line or ":" not in line:
                continue
            label, model = line.split(":", 1)
            label = label.strip()
            model = model.strip()
            if label and model:
                chosen[label] = model
    except OSError:
        return {}
    return chosen


def _render_phylo(cfg: dict, result: RunResult, phylo_ran: bool,
                  versions: dict, per_protein_ran: bool = False,
                  per_segment_ran: bool = False,
                  codon_ran: bool = False,
                  pre_cluster_ran: bool = False) -> str:
    if (not phylo_ran and not per_protein_ran
            and not per_segment_ran and not codon_ran
            and not pre_cluster_ran):
        return ""
    n_reps = len(result.representatives)
    alphabet = cfg.get("clustering", {}).get("alphabet_for_clustering", "protein")
    phylo_cfg = cfg.get("phylo", {}) or {}
    # Newick retention (phylo.newick, default false) governs whether the
    # plain-text *_tree.nwk survives the run; the phyloXML and id-map always
    # do. Keep the output-naming prose honest about which files exist.
    keep_newick = bool(phylo_cfg.get("newick", False))
    newick_and = "the Newick and " if keep_newick else ""
    newick_file_and = "the underlying Newick file and " if keep_newick else ""
    # Graphical PDF + PNG rendering (phylo.pdf, default true) — a sibling
    # *_tree.pdf / *_tree.png per phyloXML tree.
    render_pdf = bool(phylo_cfg.get("pdf", True))
    # Per-taxon monophyly: species rank is opt-in (annotation-noisy by
    # default). Keep the prose honest about whether species rows are present.
    mono_species = bool(
        (phylo_cfg.get("monophyly", {}) or {}).get("include_species", False)
    )
    if mono_species:
        species_note = (
            "Species-rank rows are included "
            "(`phylo.monophyly.include_species: true`): species is the "
            "resolution at which a taxon clean on the whole-genome tree but "
            "broken on a single marker tree pinpoints a reassortant. "
        )
    else:
        species_note = (
            "Species rank is excluded by default (viral species labels are "
            "annotation-noisy); enable `phylo.monophyly.include_species` to "
            "surface species-level reassortment / misannotation. "
        )
    tool_pref = phylo_cfg.get("tool", "auto")
    # Match the runtime auto-pick: protein → IQ-TREE, NT → FastTree.
    if tool_pref == "auto":
        chosen = "iqtree2" if alphabet == "protein" else "FastTree"
    else:
        chosen = "iqtree2" if tool_pref == "iqtree" else "FastTree"
    chosen_models = _read_iqtree_model_file(cfg) if phylo_ran else {}
    if chosen == "iqtree2":
        # Append the actual ModelFinder pick when we have it — buried in
        # the .iqtree report otherwise. For non-partitioned the file has
        # a single GENOME entry; for partitioned the per-partition picks
        # land in the partitioned paragraph below instead.
        model_pick_clause = ""
        if chosen_models and len(chosen_models) == 1 and "GENOME" in chosen_models:
            model_pick_clause = (
                f" ModelFinder selected **{chosen_models['GENOME']}** "
                f"as the best-fit substitution model."
            )
        tree_sentence = (
            f"A maximum-likelihood tree was inferred with **IQ-TREE** "
            f"v{versions.get('iqtree2') or '?'} ({_CITATIONS['iqtree2']}) "
            f"using ModelFinder for substitution-model selection and "
            f"ultrafast bootstrap approximation (UFBoot).{model_pick_clause}"
        )
    else:
        flag_note = "`-nt -gtr`" if alphabet != "protein" else "default protein model"
        tree_sentence = (
            f"An approximate-maximum-likelihood tree was inferred with "
            f"**FastTree** v{versions.get('FastTree') or '?'} "
            f"({_CITATIONS['FastTree']}, {flag_note})."
        )
    rooting_cfg = (phylo_cfg.get("rooting", {}) or {})
    rooting = rooting_cfg.get("method", "auto")
    # Describe the rooting fallback chain honestly per method — the old
    # phrasing claimed "MAD and midpoint as fallbacks" for every method,
    # which lies for `outgroup` (falls back to midpoint), `none` (no
    # fallback at all), and `midpoint` (no fallback either).
    if rooting == "outgroup":
        og = rooting_cfg.get("outgroup")
        ogr = rooting_cfg.get("outgroup_rank")
        og_bits: list[str] = []
        if og:
            og_str = og if isinstance(og, str) else ", ".join(og)
            og_bits.append(f"accession(s) `{og_str}`")
        if ogr:
            og_bits.append(
                "rank "
                + ", ".join(f"{r}=`{t}`" for r, t in ogr.items())
            )
        target = " and ".join(og_bits) if og_bits else "user-specified outgroup"
        rooting_clause = (
            f"on the {target} (a multi-leaf spec roots at the MRCA), "
            f"with midpoint as a fallback if the spec matches no rep"
        )
    elif rooting == "midpoint":
        rooting_clause = "using midpoint rooting"
    elif rooting == "none":
        rooting_clause = (
            "left as parsed (no rooting applied — the input is assumed "
            "to be rooted already)"
        )
    else:
        rooting_clause = (
            f"using the **{rooting}** strategy (with minimum ancestor "
            f"deviation and midpoint as fallbacks where applicable)"
        )
    # Partitioned supermatrix is the default for protein + IQ-TREE runs; it
    # only applies when the HMM tier resolves >= 2 marker families, else the
    # pipeline falls back to concat-then-align (described in the else branch).
    part_cfg = phylo_cfg.get("partition", {}) or {}
    partition_active = (
        bool(part_cfg.get("enabled", True))
        and alphabet == "protein"
        and chosen == "iqtree2"
    )
    # Describe the actual MAFFT command rather than hardcoding `--auto`,
    # so `--fast` (`--retree 1`, no `--auto`) and any user override get
    # an honest write-up.
    mafft_cfg = phylo_cfg.get("mafft", {}) or {}
    mafft_use_auto = bool(mafft_cfg.get("use_auto", True))
    mafft_extra = list(mafft_cfg.get("extra_args", []) or [])
    if mafft_use_auto:
        genome_mafft_phrase = "`--auto`"
        if mafft_extra:
            genome_mafft_phrase = f"`--auto {' '.join(mafft_extra)}`"
    else:
        if mafft_extra == ["--retree", "1"]:
            genome_mafft_phrase = (
                "`--retree 1` (single-pass FFT-NS-1; the `--fast` "
                "preliminary-run setting — switch this off for the "
                "publication run)"
            )
        elif mafft_extra:
            genome_mafft_phrase = f"`{' '.join(mafft_extra)}`"
        else:
            genome_mafft_phrase = "(no `--auto`)"
    # Optional trimAl trimming, described where it sits (between MAFFT and
    # the tree). Whole-genome (phylo.trimal) and per-protein
    # (phylo.per_protein.trimal) have independent switches.
    _gt = phylo_cfg.get("trimal", {}) or {}
    if _gt.get("enabled"):
        _gm = _gt.get("mode", "automated1")
        genome_trim_clause = (
            f"The alignment was then trimmed with **trimAl** "
            f"({_CITATIONS.get('trimal', 'Capella-Gutiérrez et al. 2009')}, "
            f"`-{_gm}`) to drop poorly-aligned / gap-rich columns before tree "
            f"inference, with the untrimmed MAFFT alignment retained as "
            f"`{{prefix}}_msa_untrimmed.fasta`. "
        )
        genome_trim_partition_clause = (
            f"Each per-family alignment was trimmed with **trimAl** "
            f"({_CITATIONS.get('trimal', 'Capella-Gutiérrez et al. 2009')}, "
            f"`-{_gm}`) before concatenation, so the partition column ranges "
            f"reflect the trimmed widths (untrimmed alignments retained). "
        )
    else:
        genome_trim_clause = ""
        genome_trim_partition_clause = ""
    paragraphs = ["## Phylogenetic inference\n"]
    if phylo_ran and partition_active:
        linkage = part_cfg.get("linkage", "proportional")
        linkage_flag = {
            "proportional": "-p", "equal": "-q", "unlinked": "-Q",
        }.get(linkage, "-p")
        # Surface the per-partition ModelFinder picks if available. We
        # exclude any spurious "GENOME" key (only emitted for the
        # non-partitioned single-MFP path) so a stale sidecar from a
        # prior run can't poison this paragraph.
        partition_picks = {
            k: v for k, v in chosen_models.items() if k != "GENOME"
        }
        if partition_picks:
            picks_str = ", ".join(
                f"{k}=`{v}`" for k, v in partition_picks.items()
            )
            partition_picks_clause = (
                f" ModelFinder selected: {picks_str} (also written to "
                f"`{{prefix}}_iqtree_model.txt`)."
            )
        else:
            partition_picks_clause = ""
        paragraphs.append(
            f"The whole-genome tree of the **{_fmt_int(n_reps)}** "
            f"representatives was built as a **partitioned supermatrix**. "
            f"Each declared marker family (the `hmms:` domain-architecture "
            f"tokens used for QC) was aligned **separately** with **MAFFT** "
            f"v{versions.get('mafft') or '?'} ({_CITATIONS['mafft']}, "
            f"{genome_mafft_phrase}). {genome_trim_partition_clause}The per-family "
            f"alignments were concatenated "
            f"column-wise into one supermatrix. A maximum-likelihood tree was "
            f"then inferred with **IQ-TREE** v{versions.get('iqtree2') or '?'} "
            f"({_CITATIONS['iqtree2']}) fitting a substitution model **per "
            f"partition** (ModelFinder) under **{linkage}**-linkage branch "
            f"lengths (`{linkage_flag}`) with ultrafast bootstrap (UFBoot)."
            f"{partition_picks_clause} "
            f"This avoids aligning unrelated proteins across segment seams and "
            f"forcing a single model across distinct protein families. The "
            f"tree was rooted {rooting_clause} and internal nodes "
            f"annotated with the last common ancestor (LCA) of their "
            f"descendants. Outputs include the supermatrix alignment "
            f"(`{{prefix}}_msa.fasta`), the per-family alignments "
            f"(`{{prefix}}_msa_<family>.fasta`), a NEXUS partition file "
            f"(`{{prefix}}_partition.nex`), {newick_and}the PhyloXML. When "
            f"fewer than two marker families are resolvable, the pipeline "
            f"falls back to a single concatenated-marker alignment under one "
            f"model.\n"
        )
    elif phylo_ran:
        paragraphs.append(
            f"A multiple sequence alignment of the **{_fmt_int(n_reps)}** "
            f"representative sequences was built with **MAFFT** "
            f"v{versions.get('mafft') or '?'} ({_CITATIONS['mafft']}, "
            f"{genome_mafft_phrase}). {genome_trim_clause}{tree_sentence} The tree was rooted "
            f"{rooting_clause} and internal nodes "
            f"were annotated with the last common ancestor (LCA) of their "
            f"descendants. The final tree was emitted as PhyloXML alongside "
            f"{newick_file_and}FASTA alignment.\n"
        )
    if per_protein_ran:
        pp_cfg = phylo_cfg.get("per_protein", {}) or {}
        min_taxa = max(3, int(pp_cfg.get("min_taxa", 3) or 3))
        pp_mafft = list((pp_cfg.get("mafft", {}) or {}).get("extra_args", []) or [])
        pp_trim = pp_cfg.get("trimal", {}) or {}
        pp_trim_clause = (
            f" (then trimmed with **trimAl** `-{pp_trim.get('mode', 'automated1')}`)"
            if pp_trim.get("enabled") else ""
        )
        # Recognise specific common strategies so the prose stays honest:
        # `--retree 1` is the `--fast` preliminary-run setting, and
        # `--maxiterate ... --localpair` is L-INS-i. Anything else is
        # described as "user-supplied flags" — describing arbitrary args as
        # L-INS-i would be a lie. (L-INS-i strictly requires --localpair;
        # --maxiterate alone is iterative-refinement on FFT-NS, not L-INS-i.)
        if pp_mafft == ["--retree", "1"]:
            align_sentence = (
                f"aligned with MAFFT (`--retree 1`; single-pass FFT-NS-1, "
                f"the `--fast` preliminary-run setting — switch this off for "
                f"the publication run){pp_trim_clause} and inferred with "
                f"{chosen}"
            )
        elif pp_mafft and "--localpair" in pp_mafft and "--maxiterate" in pp_mafft:
            align_sentence = (
                f"aligned with MAFFT (`{' '.join(pp_mafft)}`; high-accuracy "
                f"L-INS-i for these single-gene sets){pp_trim_clause} and "
                f"inferred with {chosen}"
            )
        elif pp_mafft:
            align_sentence = (
                f"aligned with MAFFT (`{' '.join(pp_mafft)}`; user-supplied "
                f"per-protein MAFFT flags){pp_trim_clause} and inferred with "
                f"{chosen}"
            )
        else:
            align_sentence = (
                f"aligned{pp_trim_clause} and inferred with the same "
                f"MAFFT/{chosen} pipeline"
            )
        paragraphs.append(
            f"In addition, a **separate tree was built for each HMM "
            f"marker** declared for quality control (one tree per `hmms:` "
            f"spec). A marker's `hmms:` list holds **alternative domain "
            f"architectures** (e.g. coronavirus Spike as "
            f"`CoV_S1--CoV_S2` *or* `bCoV_S1_N--bCoV_S1_RBD--CoV_S2`); a CDS "
            f"satisfying **any** of them counts, so divergent forms of the "
            f"same protein land in one tree. For every marker, the "
            f"satisfying CDS translation was taken from each representative "
            f"that carries the architecture and {align_sentence}, with the "
            f"same rooting and "
            f"LCA annotation as above. Markers carried by fewer than "
            f"**{min_taxa}** representatives were skipped. Each tree was "
            f"emitted as PhyloXML with its alignment"
            f"{', Newick,' if keep_newick else ''} and id-map "
            f"into the `{{prefix}}_per_protein/` subdirectory (named after "
            f"the marker's `name:`, or its domain-architecture token when "
            f"unnamed)."
            + (
                " Each leaf's protein carries its HMM **domain "
                "architecture** (a phyloXML `<domain_architecture>` of every "
                "domain hit with its E-value), which viewers such as "
                "Archaeopteryx render as domain boxes."
                if pp_cfg.get("domain_architecture", True) else ""
            )
            + f" Incongruence "
            f"between these single-marker trees (e.g. an L-segment "
            f"polymerase tree disagreeing with an M-segment glycoprotein "
            f"tree) is the expected signature of reassortment.\n"
        )
        if (phylo_cfg.get("per_protein", {}) or {}).get("incongruence", True):
            paragraphs.append(
                f"That incongruence was quantified with pairwise **unrooted "
                f"Robinson-Foulds (RF) distances** between the marker trees "
                f"(and the whole-genome tree, when `--phylo` also ran), "
                f"scored on each pair's shared taxa and written to "
                f"`{{prefix}}_per_protein/{{prefix}}_incongruence.tsv` "
                f"(RF = 0 for identical unrooted topologies, higher for "
                f"more topological disagreement; normalised by the maximum "
                f"RF for the shared-taxon count).\n"
            )
    if per_segment_ran:
        paragraphs.append(
            f"A separate **nucleotide tree was also built per segment** "
            f"(one tree per declared segment, over the raw per-segment NT "
            f"of each representative isolate) into the "
            f"`{{prefix}}_per_segment/` subdirectory. This complements the "
            f"per-marker (per-protein) trees above: reassortment may not "
            f"surface in any single marker (one CDS per segment) but shows "
            f"up as topological incongruence between the per-segment trees "
            f"themselves. Each segment needed at least "
            f"**{max(3, int((phylo_cfg.get('per_protein', {}) or {}).get('min_taxa', 3) or 3))}** "
            f"carriers to be built. Same MAFFT / tree-builder / rooting / "
            f"LCA / colour palette as the whole-genome and per-marker "
            f"trees.\n"
        )
    if codon_ran:
        ct_cfg = (phylo_cfg.get("codon_tree", {}) or {})
        # What RAN: FastTree cannot take a partition, so a pinned
        # `phylo.tool: fasttree` drops it whatever the config asked for.
        part_mode = _codon_partition_used(cfg)
        part_asked = str(ct_cfg.get("partition", "codon_position"))
        min_id = float(ct_cfg.get("min_aa_identity", 1.0))
        trimal_on = bool((phylo_cfg.get("trimal", {}) or {}).get("enabled"))
        if part_mode == "codon_position":
            part_sentence = (
                "The alignment was partitioned by **codon position** (three "
                "charsets, 1st / 2nd / 3rd), with a substitution model fitted "
                "to each. A third position returning a markedly higher rate "
                "and a longer subtree than the first two indicates that "
                "synonymous sites are saturated at this depth, in which case "
                "the nucleotide tree should be read as a within-species "
                "instrument only. "
            )
        elif part_asked == "codon_position":
            part_sentence = (
                "A codon-position partition was configured but **not "
                "applied**: the tree was built with FastTree "
                "(`phylo.tool: fasttree`), which fits one model to the whole "
                "alignment. "
            )
        else:
            part_sentence = (
                "A single substitution model was fitted across all codon "
                "positions (`phylo.codon_tree.partition: none`). "
            )
        # Report the path that ACTUALLY ran, never the configured intent.
        # `phylo.trimal.enabled` says trimming was asked for; it does not say
        # trimAl was reachable. When it was not, the Python fallback keeps
        # every column, so the two trees do NOT share columns — and claiming
        # the controlled comparison anyway would put a false statement in a
        # Methods section. `_codon_runtime` is set by the codon driver.
        codon_method = str(
            ((cfg.get("_codon_runtime", {}) or {}).get("method") or "")
        )
        # Match the tool AND the flag, not bare "trimal": the fallback's own
        # text names trimAl ("... after trimAl could not be used").
        trimal_backtrans_ran = "trimal -backtrans" in codon_method.lower()
        # ...and whether the driver CONFIRMED the columns are the protein
        # tree's. trimAl chooses columns from the rows it is given, so when
        # a representative had no locatable CDS it chose them from fewer
        # rows than the protein tree's alignment had.
        columns_confirmed = (
            (cfg.get("_codon_runtime", {}) or {}).get("columns_match")
        )
        if trimal_backtrans_ran and columns_confirmed is False:
            column_sentence = (
                "trimAl was applied to the protein alignment and its columns "
                "carried through to the codons (`trimal -backtrans`), but "
                "the columns could **not** be confirmed to be those of the "
                "trimmed amino-acid tree (they are chosen from the rows "
                "supplied, and representatives without a located coding "
                "sequence were not among them); the two trees should be "
                "compared with that in mind"
            )
        elif trimal_backtrans_ran:
            column_sentence = (
                "trimAl was applied to the protein alignment and the same "
                "columns carried through to the codons (`trimal -backtrans`), "
                "so the nucleotide and amino-acid trees rest on exactly the "
                "same alignment columns"
            )
        elif trimal_on:
            column_sentence = (
                "trimming was configured, but trimAl could not be used for "
                "the back-translation, so the codons were back-translated "
                "directly and every aligned column was retained; the "
                "nucleotide tree therefore does **not** rest on the same "
                "columns as the trimmed amino-acid tree, and the two should "
                "be compared with that in mind"
            )
        else:
            column_sentence = (
                "no trimming was applied, so every aligned column was "
                "retained"
            )
        paragraphs.append(
            f"A **codon-aware nucleotide tree** of the representatives was "
            f"also built (`{{prefix}}_codon_tree.xml`). Rather than aligning "
            f"the genomes as nucleotides — which would place gaps out of "
            f"reading frame and draw in the untranslated regions, whose "
            f"history differs from the coding sequence — the amino-acid "
            f"alignment above was **back-translated**, one codon per aligned "
            f"residue. The nucleotide tree therefore rests on the protein "
            f"alignment rather than on a second, independent one, which is "
            f"what makes disagreement between the two trees interpretable "
            f"rather than an artefact of two separate alignments. "
            f"{part_sentence}"
            f"Here {column_sentence}.\n"
            f"\nEach representative's coding sequence was located on its own "
            f"genome by translating in each reading frame and matching the "
            f"deposited GenBank translation back onto it, requiring "
            f"**{min_id:.0%}** amino-acid identity over all unambiguous "
            f"positions; GenBank records store the translation but not the "
            f"CDS coordinates. Every representative's outcome — frame, "
            f"coordinates, identity and ambiguous-codon count — is listed in "
            f"`{{prefix}}_codon_backtranslation.tsv`, and any record that no "
            f"reading frame explained was reported there and excluded from "
            f"the tree rather than adjusted.\n"
        )
    coloring_cfg = (phylo_cfg.get("coloring", {}) or {})
    if coloring_cfg.get("enabled", True):
        cranks = list(coloring_cfg.get("ranks") or ["genus"])
        if len(cranks) >= 2:
            rank_sentence = (
                f"by **{cranks[0]}** (a distinct hue per {cranks[0]}), with "
                f"**{cranks[1]}** shaded within its parent {cranks[0]}'s hue"
            )
        else:
            rank_sentence = f"by **{cranks[0]}** (a distinct hue per {cranks[0]})"
        paragraphs.append(
            f"Tree leaves were coloured {rank_sentence}; unresolved taxa "
            f"were left a neutral grey. The same colour palette was applied "
            f"across every tree, and is stored in the PhyloXML as a node "
            f"font-colour property readable by tree viewers such as "
            f"Archaeopteryx.\n"
        )
    if pre_cluster_ran:
        paragraphs.append(
            "A **pre-cluster overview tree** of every post-QC sequence "
            "(one leaf per CONCAT isolate in segmented mode) was "
            "inferred with a single-pass pipeline — **MAFFT** "
            f"v{versions.get('mafft') or '?'} ({_CITATIONS['mafft']}) "
            "with `--retree 1` (FFT-NS-1, no `--auto`; very large pools "
            "switch to `--parttree` to avoid running out of memory), "
            "followed by "
            f"**FastTree** v{versions.get('FastTree') or '?'} "
            f"({_CITATIONS['FastTree']}), midpoint-rooted, with no "
            "LCA annotation, trimAl, or bootstrap. The phyloXML "
            "`<name>` of each representative leaf is prefixed with "
            "`[repr] ` so the elected representatives can be picked "
            "out at a glance against the broader diversity of the "
            "input pool; every leaf additionally carries a "
            "`repseq:is_representative` boolean `<property>` "
            "(`true`/`false`) so a viewer (Archaeopteryx) can filter "
            "or colour by it. To keep the tree buildable and legible, "
            "the leaf set is capped at `phylo.pre_cluster_tree.max_leaves` "
            "(default 5000): above the cap all representatives are kept "
            "and the non-representative background is randomly subsampled "
            "to fill the budget (`0` disables the cap). Outputs: "
            + ("`{prefix}_pre_cluster_tree.nwk`, " if keep_newick else "")
            + "`{prefix}_pre_cluster_tree.xml`, and "
            "`{prefix}_pre_cluster_tree_id_map.tsv` (with an "
            "`is_rep` column for grep-without-XML use).\n"
        )
    tr_cfg = (phylo_cfg.get("taxonomy_review", {}) or {})
    if phylo_ran and tr_cfg.get("enabled", False):
        tr_ranks = ", ".join(tr_cfg.get("ranks", ["family", "genus", "subgenus"]))
        paragraphs.append(
            f"**Phylogeny-based taxonomy review.** Each representative was "
            f"checked against the smallest well-supported, taxonomically "
            f"pure clade enclosing it on the whole-genome tree (ranks: "
            f"{tr_ranks}; minimum branch support "
            f"{tr_cfg.get('min_support', 90)}, minimum clade purity "
            f"{tr_cfg.get('min_purity', 0.9)}, at least "
            f"{tr_cfg.get('min_agreeing', 3)} agreeing neighbours"
            f"{', a RefSeq/reviewed anchor required' if tr_cfg.get('require_refseq_anchor', True) else ''}"
            f"). A **blank** rank was imputed from the clade's majority "
            f"value; a **populated** rank that disagreed was flagged as a "
            f"suggestion only (never auto-changed). Imputations are kept "
            f"hierarchy-consistent (a finer rank only filled from "
            f"neighbours agreeing on the coarser ones). All findings are "
            f"written to `{{prefix}}_taxonomy_review.tsv`"
            + (
                "; high-confidence imputed blanks are additionally filled "
                "into `{prefix}_representative_*_corrected.tsv` and the "
                "corresponding corrected protein FASTA (originals kept). "
                if tr_cfg.get("write_corrected", True) else ". "
            )
            + "The tree topology, colouring, and LCA labels are NOT "
            "modified by this step.\n"
        )
    cons_cfg = (phylo_cfg.get("conservation", {}) or {})
    msa_ran = (phylo_ran or per_protein_ran or per_segment_ran
               or codon_ran or pre_cluster_ran)
    if msa_ran and cons_cfg.get("enabled", True):
        paragraphs.append(
            "**MSA conservation scoring.** Every alignment written this "
            "run — the whole-genome tree, the partition per-family "
            "alignments and supermatrix, the per-protein marker trees, "
            "and any extra-protein, polyprotein-peptide, or per-segment "
            "trees — was scored for overall sequence conservation and "
            "the results collected into `{prefix}_msa_conservation.tsv` "
            "(one row per MSA). The metric is the **mean per-column "
            "Jensen-Shannon divergence to a residue background** "
            f"({_CITATIONS['capra_singh']}), with **position-based "
            f"sequence weighting** ({_CITATIONS['henikoff']}; so "
            "redundant near-identical sequences don't inflate the "
            "score) and a **(1 − gap-fraction) gap penalty**. Each "
            "column score is bounded [0, 1]; the table reports the "
            "all-column mean (`mean_conservation`) and the mean over "
            "well-occupied (≥ 50% non-gap) columns "
            "(`mean_conservation_core`). The score is comparable only "
            "*within* an alphabet: ~0 means a column looks like "
            "background (unrelated sequences), while a perfectly "
            "conserved column tops out near ~0.85–0.95 for protein and "
            "~0.55 for nucleotide — because the score measures "
            "divergence *from a background*, an invariant column is a "
            "finite (residue-frequency-dependent) divergence, not 1, so "
            "the JSD-to-background ceiling never reaches 1 and scores "
            "are comparable only within an alphabet (the `alphabet` "
            "column flags which is which). For the chemistry-aware "
            "(substitution-matrix-weighted) alternative repseq does "
            f"*not* use, see {_CITATIONS['valdar']}.\n"
        )
    if msa_ran:
        paragraphs.append(
            "**Per-taxon monophyly.** Every annotated tree this run was swept "
            "into `{prefix}_monophyly.tsv`, classifying each taxon (per rank, "
            "per tree) as **monophyletic**, **paraphyletic** (non-monophyletic "
            "with the foreign leaves inside its span forming a single excluded "
            "clade), or **polyphyletic** (foreign leaves in two or more "
            "separate clades). Each rank is judged only among leaves "
            "classified at that rank, so an annotation gap is never read as "
            "non-monophyly. A taxon monophyletic on the whole-genome tree but "
            "not on a marker tree is the per-marker reassortment / "
            "recombination signal — the taxon-resolved companion to the "
            "incongruence table. That cross-tree comparison is pivoted into "
            "`{prefix}_segment_status_matrix.tsv`, whose `single_marker_break` "
            "column names the one marker tree each taxon breaks on while staying "
            "clean on the whole-genome tree — the localised reassortment "
            "candidate list. The para/poly split is a topology-only "
            "heuristic (keyed on `intruder_clusters`); the supporting counts "
            "(`n_clusters`, `n_intruders`, `intruder_clusters`) are reported "
            "alongside so the call can be checked by hand. The assessment is "
            "support-aware by default (`phylo.monophyly.min_support`, default "
            "70): branches below that support are collapsed before judging, so "
            "a taxon broken only by weakly-supported branches is not flagged. "
            f"{species_note}{_extra_keys_note(cfg)}"
            "These conflict "
            "signals (with the incongruence table and any taxonomy review) are "
            "distilled into a plain-English `{prefix}_flags.txt`, and the whole "
            "run is bundled into a shareable single-file `{prefix}_report.html` "
            "(flags + tree-figure gallery + output index).\n"
        )
    if msa_ran:
        if keep_newick:
            paragraphs.append(
                "**Tree file formats.** Each tree was written both as "
                "annotated **phyloXML** (`*_tree.xml`; taxonomy, metadata "
                "properties, leaf colours, internal-node LCA labels) and as "
                "plain-text **Newick** (`*_tree.nwk`; topology + support "
                "only), with `phylo.newick: true` keeping the latter "
                "(`--no-newick` drops it). The `*_tree_id_map.tsv` decodes "
                "the short leaf ids used in the Newick and the retained "
                "`*_msa.fasta`.\n"
            )
        else:
            paragraphs.append(
                "**Tree file formats.** Each tree was written as annotated "
                "**phyloXML** (`*_tree.xml`; taxonomy, metadata properties, "
                "leaf colours, internal-node LCA labels). The plain-text "
                "Newick (`*_tree.nwk`) was **not retained** (`phylo.newick: "
                "false`, the default) — phyloXML is a topological superset; "
                "pass `--newick` (or set `phylo.newick: true`) to also keep "
                "the `.nwk` files. The `*_tree_id_map.tsv` (kept regardless) "
                "decodes the short leaf ids used in the retained "
                "`*_msa.fasta`.\n"
            )
    if msa_ran:
        if render_pdf:
            paragraphs.append(
                "**Tree figures.** Each phyloXML tree was also rendered as a "
                "graphical **PDF** (`*_tree.pdf`) and **PNG** (`*_tree.png`, "
                "150 dpi) — a ladderized rectangular phylogram (matplotlib + "
                "Bio.Phylo) with taxonomy-coloured leaf labels, a "
                "genus/subfamily colour legend, internal-node labels for the "
                "genus–family ranks, and branch-support labels for nodes with "
                "support ≥ 50. Rendered from the phyloXML itself, so the "
                "figure colours match the tree annotation exactly "
                "(`phylo.pdf: true`, the default; `--no-pdf` disables it). "
                "Rendering needs matplotlib (the `[viz]` extra) and soft-fails "
                "with a note if it is missing.\n"
            )
        else:
            paragraphs.append(
                "**Tree figures.** Graphical tree rendering was disabled "
                "(`phylo.pdf: false` / `--no-pdf`), so no `*_tree.pdf` / "
                "`*_tree.png` figures were written; the annotated phyloXML "
                "(`*_tree.xml`) is retained and can be rendered later "
                "(e.g. in Archaeopteryx).\n"
            )
    return "\n".join(paragraphs)


def _collect_polyprotein_specs_for_summary(cfg: dict) -> list[dict]:
    """Lightweight enumeration of polyprotein specs for the summary prose.

    Returns one dict per declared spec with the fields the renderer
    needs: ``name``, ``segment`` (or ``None``), ``cut_strategy``,
    ``peptides`` (list of peptide-name strings). Lives here rather than
    pulling :func:`repseq.polyprotein.collect_polyprotein_specs` so this
    module stays free of the cycle (summary is consumed by cli; the
    polyprotein package eventually imports config which eventually
    imports summary in some entry points). The shape is enough for
    prose; the writer module does the real heavy lifting.
    """
    out: list[dict] = []
    segmented = bool((cfg.get("segmented", {}) or {}).get("enabled"))
    if segmented:
        seg = cfg.get("segmented", {}) or {}
        virus_name = seg.get("virus")
        viruses = seg.get("viruses", {}) or {}
        virus = viruses.get(virus_name) or {}
        per_seg = virus.get("polyprotein") or {}
        seg_order = list(virus.get("segments") or [])
        for extra in per_seg.keys():
            if extra not in seg_order:
                seg_order.append(extra)
        for seg_name in seg_order:
            for entry in per_seg.get(seg_name, []) or []:
                if not isinstance(entry, dict):
                    continue
                name = (entry.get("name") or "").strip()
                if not name:
                    continue
                peptides = [
                    (p.get("name") or "").strip()
                    for p in (entry.get("peptides") or [])
                    if isinstance(p, dict) and (p.get("name") or "").strip()
                ]
                if len(peptides) < 2:
                    continue
                has_motif = any(
                    isinstance(p, dict) and (p.get("cleavage_motif") or "")
                    for p in (entry.get("peptides") or [])
                )
                default_strat = "motif" if has_motif else "bisect"
                out.append({
                    "name": name,
                    "segment": seg_name,
                    "cut_strategy": entry.get("cut_strategy") or default_strat,
                    "peptides": peptides,
                })
    else:
        for entry in (cfg.get("clustering", {}) or {}).get("polyprotein", []) or []:
            if not isinstance(entry, dict):
                continue
            name = (entry.get("name") or "").strip()
            if not name:
                continue
            peptides = [
                (p.get("name") or "").strip()
                for p in (entry.get("peptides") or [])
                if isinstance(p, dict) and (p.get("name") or "").strip()
            ]
            if len(peptides) < 2:
                continue
            has_motif = any(
                isinstance(p, dict) and (p.get("cleavage_motif") or "")
                for p in (entry.get("peptides") or [])
            )
            default_strat = "motif" if has_motif else "bisect"
            out.append({
                "name": name,
                "segment": None,
                "cut_strategy": entry.get("cut_strategy") or default_strat,
                "peptides": peptides,
            })
    return out


def _render_polyprotein(cfg: dict, per_protein_ran: bool = False) -> str:
    """Polyprotein cutting section.

    Fires when at least one ``clustering.polyprotein`` /
    ``virus.polyprotein`` spec is declared AND the HMM tier was active
    this session (otherwise :func:`write_polyprotein_outputs` soft-fails
    with a stderr line and emits no FASTAs, so the summary should match).

    When ``per_protein_ran`` is True the section also describes the
    per-peptide phylogenetic trees (one per spec × peptide) that
    ``--per-protein-phylo`` produced alongside the peptide FASTAs.
    """
    specs = _collect_polyprotein_specs_for_summary(cfg)
    if not specs:
        return ""
    hmm_active = bool((cfg.get("_hmm_runtime", {}) or {}).get("active"))
    if not hmm_active:
        return ""

    phylo_cfg = cfg.get("phylo", {}) or {}
    pp_cfg = phylo_cfg.get("per_protein", {}) or {}
    keep_newick = bool(phylo_cfg.get("newick", False))
    whole_poly_tree = bool(pp_cfg.get("whole_polyprotein_tree", False))

    strategies_used = sorted({s["cut_strategy"] for s in specs})
    strat_phrases = {
        "boundary": (
            "**boundary** (each peptide spans its HMM hit's "
            "`ali_from`..`ali_to` verbatim; deterministic but lossy "
            "at the seams)"
        ),
        "bisect": (
            "**bisect** (cuts placed at the midpoint between adjacent "
            "located peptides; no residues dropped between two adjacent "
            "hits, but cut sites are geometric rather than biological. "
            "When a peptide is missing, the flanking peptides keep their "
            "HMM-hit boundary on the missing side — the gap is left "
            "unassigned rather than absorbed by either neighbour)"
        ),
        "motif": (
            "**motif** (cuts snap to the user-declared cleavage motif "
            "— e.g. `LQ` for coronavirus 3CL, `Q` for picornavirus 3C "
            "— within ±`motif_window_aa` of the bisect point, falling "
            "back to bisect when no motif lies in the window)"
        ),
    }
    strat_clause = "; ".join(
        strat_phrases.get(s, s) for s in strategies_used
    )
    bullet_lines = []
    for s in specs:
        scope = f" (segment {s['segment']})" if s["segment"] else ""
        pep_list = ", ".join(s["peptides"])
        bullet_lines.append(
            f"* **{s['name']}**{scope} — {len(s['peptides'])} peptides "
            f"in N→C order: {pep_list}; cut strategy `{s['cut_strategy']}`."
        )
    bullets = "\n".join(bullet_lines)

    peptide_trees_clause = ""
    if per_protein_ran:
        peptide_trees_clause = (
            "\n\nWith `--per-protein-phylo` active, **one phylogenetic "
            "tree was also built per peptide** (one tree per declared "
            "spec × peptide combination) using the same MAFFT / "
            "IQ-TREE-or-FastTree / rooting / LCA / colour palette as "
            "the per-marker trees (`phylo.per_protein` settings apply "
            "verbatim). Peptide trees land alongside the FASTAs under "
            "`{prefix}_polyprotein/` with `{prefix}_<spec>_<peptide>_msa.fasta`, "
            + ("`_tree.nwk`, " if keep_newick else "")
            + "`_tree.xml`, `_tree_id_map.tsv` basenames. "
            "Sparse peptides (fewer than "
            f"`phylo.per_protein.min_taxa` `ok`-status slices) are "
            "skipped. Peptide trees are intentionally **kept out** of "
            "`{prefix}_per_protein/{prefix}_incongruence.tsv` (which "
            "compares whole-genome markers) — peptide-vs-peptide "
            "comparison within a polyprotein answers a different "
            "scientific question."
        )
        if whole_poly_tree:
            peptide_trees_clause += (
                " A **whole-polyprotein tree** was also built per spec "
                "(`phylo.per_protein.whole_polyprotein_tree`) on the entire "
                "polyprotein CDS — `{prefix}_<spec>_polyprotein_tree.xml` "
                "(+ PDF/PNG). Its phyloXML `<domain_architecture>` shows "
                "every HMM domain across the whole polyprotein end-to-end, so "
                "a viewer (Archaeopteryx) draws the full nsp/peptide layout on "
                "each leaf — the complement to the single-peptide boxes on the "
                "peptide trees."
            )
    return (
        "## Polyprotein cutting\n\n"
        f"For each declared polyprotein spec, the elected representatives' "
        f"polyprotein CDS was sliced into its mature peptides using one "
        f"HMM per peptide. The parent CDS was identified by counting "
        f"peptide-HMM hits (with a configurable minimum number of distinct "
        f"matches), and the protein was cut according to the configured "
        f"strategy: {strat_clause}.\n\n"
        f"Declared specs:\n\n"
        f"{bullets}\n\n"
        f"Outputs are written under `{{prefix}}_polyprotein/` — one FASTA "
        f"per peptide of each spec, an unaligned **whole-polyprotein FASTA** "
        f"(`{{prefix}}_<spec>_polyprotein.fasta`, the entire parent CDS per "
        f"representative), plus a `{{prefix}}_<spec>_peptides.tsv` "
        f"audit table recording every (representative × peptide) attempt "
        f"with status (`ok`, `missing`, `out_of_order`, `overlap`, "
        f"`no_parent_cds`) so the bench scientist can see which cuts are "
        f"clean and which carry caveats. Polyprotein cutting is purely "
        f"additive — the polyprotein itself still drives clustering and "
        f"the whole-genome tree. A per-rank **peptide coverage and "
        f"length-statistics report** (one column per declared peptide of "
        f"each spec, four sub-tables per rank from subgenus to class — "
        f"the sliced-peptide analogue of "
        f"`{{prefix}}_protein_taxonomic_report.txt`) is written to "
        f"`{{prefix}}_polyprotein_taxonomic_report.txt`, accompanied by "
        f"its tidy long-format TSV companion "
        f"`{{prefix}}_polyprotein_taxonomic_report.tsv` for downstream "
        f"analysis (Excel pivot tables, R/pandas)."
        f"{peptide_trees_clause}\n"
    )


def _render_software(cfg: dict, versions: dict, phylo_ran: bool,
                     diversity_only: bool = False) -> str:
    backend = cfg.get("clustering", {}).get("backend", "mmseqs2")
    alphabet = cfg.get("clustering", {}).get("alphabet_for_clustering", "protein")
    cdhit_binary = "cd-hit" if alphabet == "protein" else "cd-hit-est"
    hmm_active = bool((cfg.get("_hmm_runtime", {}) or {}).get("active"))

    def _row(name: str, version: Optional[str], role: str, cite: str) -> str:
        v = version if version else "—"
        return f"| {name} | {v} | {role} | {cite} |"

    rows = [
        _row("repseq",  REPSEQ_VERSION,            "Pipeline orchestration",  _CITATIONS["repseq"]),
        _row("Python",  _python_version(),         "Runtime",                 _CITATIONS["python"]),
        _row("BioPython", _biopython_version(),    "FASTA / GenBank parsing", _CITATIONS["biopython"]),
    ]
    if diversity_only:
        # global -n: neither clustering binary ran — MaxMin diversity sampling
        # (clustering.diversity.select_diverse) selected the representatives.
        role = "Sequence clustering (not used — MaxMin diversity selection)"
        rows.append(_row("MMseqs2",     versions.get("mmseqs"),         role, _CITATIONS["mmseqs"]))
        rows.append(_row(cdhit_binary,  versions.get(cdhit_binary),     role, _CITATIONS["cd-hit"]))
    elif backend == "mmseqs2":
        rows.append(_row("MMseqs2", versions.get("mmseqs"), "Sequence clustering (used)",      _CITATIONS["mmseqs"]))
        rows.append(_row("cd-hit",  versions.get("cd-hit"), "Sequence clustering (not used)",  _CITATIONS["cd-hit"]))
    else:
        rows.append(_row(cdhit_binary, versions.get(cdhit_binary), "Sequence clustering (used)", _CITATIONS["cd-hit"]))
        rows.append(_row("MMseqs2",    versions.get("mmseqs"),     "Sequence clustering (not used)", _CITATIONS["mmseqs"]))
    if hmm_active:
        rows.append(_row("HMMER hmmscan", versions.get("hmmscan"), "HMM-based marker selection (used)", _CITATIONS["hmmer"]))
        rows.append(_row("Pfam-A", "—", "HMM profile source (bundled subset)", _CITATIONS["pfam"]))
    if phylo_ran:
        rows.append(_row("MAFFT",    versions.get("mafft"),    "Multiple sequence alignment", _CITATIONS["mafft"]))
        _phylo_cfg = cfg.get("phylo", {}) or {}
        _trim_on = (
            (_phylo_cfg.get("trimal", {}) or {}).get("enabled")
            or ((_phylo_cfg.get("per_protein", {}) or {}).get("trimal", {}) or {}).get("enabled")
        )
        if _trim_on:
            rows.append(_row("trimAl", versions.get("trimal"), "Alignment trimming (when enabled)", _CITATIONS["trimal"]))
        rows.append(_row("IQ-TREE",  versions.get("iqtree2"),  "Maximum-likelihood tree (when chosen)", _CITATIONS["iqtree2"]))
        rows.append(_row("FastTree", versions.get("FastTree"), "Approximate-ML tree (when chosen)",     _CITATIONS["FastTree"]))
    rows.append(_row("NCBI E-utilities", "—", "Taxonomy / CDS retrieval", _CITATIONS["ncbi"]))
    rows.append(_row("UniProt REST API", "—", "Reviewed-entry metadata",  _CITATIONS["uniprot"]))

    body = "\n".join(rows)
    return (
        "## Software and references\n\n"
        "| Tool | Version | Role | Reference |\n"
        "| --- | --- | --- | --- |\n"
        f"{body}\n"
    )


def _render_footer() -> str:
    return (
        "---\n\n"
        "*Auto-generated. The numbers above reflect what the pipeline "
        "actually did on this run. Treat this as a Methods-section "
        "starting point — edit for prose flow before submission, and "
        "verify the citations against the journal's preferred format.*\n"
    )


# ---------------------------------------------------------------------------
# Public entry points
# ---------------------------------------------------------------------------

def render_summary(
    cfg: dict[str, Any],
    qc_report: QCReport,
    result: RunResult,
    input_paths: list[str],
    complete_isolates: Optional[dict] = None,
    segment_names: Optional[list[str]] = None,
    phylo_ran: bool = False,
    per_protein_ran: bool = False,
    per_segment_ran: bool = False,
    codon_ran: bool = False,
    pre_cluster_ran: bool = False,
    command: str = "",
) -> str:
    """Build the full Markdown summary as a single string."""
    versions = detect_tool_versions()
    any_phylo = (
        phylo_ran or per_protein_ran or per_segment_ran or codon_ran
        or pre_cluster_ran
    )
    sections = [
        _render_header(cfg, command, result.mode),
        _render_at_a_glance(
            cfg, qc_report, result,
            phylo_ran, per_protein_ran, per_segment_ran, codon_ran,
        ),
        _render_input(qc_report, input_paths),
        _render_qc(qc_report, cfg),
        _render_segmented(cfg, qc_report, complete_isolates, segment_names),
        _render_selection(cfg, result, qc_report),
        _render_phylo(
            cfg, result, phylo_ran, versions,
            per_protein_ran, per_segment_ran,
            codon_ran=codon_ran,
            pre_cluster_ran=pre_cluster_ran,
        ),
        _render_polyprotein(cfg, per_protein_ran=per_protein_ran),
        _render_software(cfg, versions, any_phylo,
                         diversity_only=_is_diversity_only(result)),
        _render_footer(),
    ]
    # Drop empty sections (segmented + phylo are conditional).
    return "\n".join(s for s in sections if s.strip())


def write_summary(
    cfg: dict[str, Any],
    qc_report: QCReport,
    result: RunResult,
    input_paths: list[str],
    complete_isolates: Optional[dict] = None,
    segment_names: Optional[list[str]] = None,
    phylo_ran: bool = False,
    per_protein_ran: bool = False,
    per_segment_ran: bool = False,
    codon_ran: bool = False,
    pre_cluster_ran: bool = False,
    command: str = "",
) -> Path:
    """Render the summary and write it to ``{prefix}_summary.md``.

    Returns the path on success. Caller is responsible for soft-fail
    wrapping if a render error must not kill the parent run.
    """
    out_dir = Path(cfg["output"]["dir"])
    prefix = cfg["output"].get("prefix", "repseq")
    path = out_dir / f"{prefix}_summary.md"
    md = render_summary(
        cfg, qc_report, result, input_paths,
        complete_isolates=complete_isolates,
        segment_names=segment_names,
        phylo_ran=phylo_ran,
        per_protein_ran=per_protein_ran,
        per_segment_ran=per_segment_ran,
        codon_ran=codon_ran,
        pre_cluster_ran=pre_cluster_ran,
        command=command,
    )
    path.write_text(md)
    return path
