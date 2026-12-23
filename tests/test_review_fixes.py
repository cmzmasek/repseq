"""Regression tests for the 2026-12-22 review findings that have no natural
home in another file. Each test names the behaviour it defends."""
from __future__ import annotations

import copy
import re
from unittest.mock import patch

import pytest

from repseq.config import DEFAULTS, _deep_merge
from repseq.hmm.runner import cds_satisfies_token, partial_token_subset
from repseq.models import QCReport

from tests.test_partial_records import _hit, _seq


# --------------------------------------------------------------------------
# HMM hits are per CDS, not shared between identical translations
# --------------------------------------------------------------------------

def test_hmm_flags_are_not_shared_between_identical_cds(monkeypatch):
    """An uncached scan returns ONE hit list for two CDSs with the same
    translation. The pass / partial flags are per record, so each CDS must
    get its own copy: shared, the last record processed decided for both
    (and a cached re-run, which deserialises separate lists, disagreed)."""
    from repseq import cli
    from repseq import hmm as hmm_pkg

    full = _seq("FULL.1")
    frag = _seq("FRAG.1", partial=True)
    for s in (full, frag):
        s.proteins = [{"sequence": "MKV", "protein_id": s.id + "_p"}]
    # Coverage 60/300 = 0.2: fails the normal 0.5, passes the partial 0.15.
    shared = [_hit("RdRP_1", hmm_from=1, hmm_to=60)]
    cfg = copy.deepcopy(DEFAULTS)
    cfg["clustering"]["cluster_protein"] = [{"name": "RdRP", "hmms": ["RdRP_1"]}]
    cfg["overrides"]["partial_records"]["ids"] = ["FRAG.1"]

    monkeypatch.setattr(hmm_pkg, "is_available", lambda: True)
    monkeypatch.setattr(
        hmm_pkg, "scan_proteins",
        lambda prots, cfg, cache=None: {sid: shared for sid in prots},
    )
    monkeypatch.setattr(hmm_pkg, "get_ga_cutoffs", lambda cfg: {"RdRP_1": 25.0})

    for order in ([full, frag], [frag, full]):
        for s in order:
            s.proteins[0].pop("hmm_hits", None)
        cli._run_hmm_scan(order, cfg, None)
        assert full.proteins[0]["hmm_hits"][0]["passing"] is False
        assert "partial_ok" not in full.proteins[0]["hmm_hits"][0]
        assert frag.proteins[0]["hmm_hits"][0]["passing"] is True
        assert frag.proteins[0]["hmm_hits"][0]["partial_ok"] is True
    assert "passing" not in shared[0]      # the scan's own result is untouched


# --------------------------------------------------------------------------
# a token that names one profile twice
# --------------------------------------------------------------------------

def _passing(target, a, b, partial=True):
    h = _hit(target, ali_from=a, ali_to=b)
    h["passing"] = True
    if partial:
        h["partial_ok"] = True
    return h


def test_fragment_with_one_copy_satisfies_a_twice_named_profile():
    """`Rhv--Rhv` on a fragment reaching one Rhv domain: absence is forgiven
    per OCCURRENCE. Filtering by name kept both and asked for two hits."""
    hits = [_passing("Rhv", 10, 150)]
    assert partial_token_subset(["Rhv", "Rhv"], {"Rhv": hits}) == ["Rhv"]
    assert cds_satisfies_token(hits, ["Rhv", "Rhv"]) is not None
    # A full-length record is still asked for both.
    assert cds_satisfies_token(
        [_passing("Rhv", 10, 150, partial=False)], ["Rhv", "Rhv"]) is None


def test_scrambled_domains_are_still_rejected_on_a_fragment():
    hits = [_passing("B", 10, 100), _passing("A", 200, 300)]
    assert cds_satisfies_token(hits, ["A", "B"]) is None


def test_slicer_mirrors_agree_on_a_twice_named_profile():
    from repseq.polyprotein import slicer

    hits = [_passing("Rhv", 10, 150)]
    assert slicer._satisfying_span_for_token(hits, "Rhv--Rhv") == (10, 150)
    assert slicer._token_worst_evalue(hits, "Rhv--Rhv", 0) is not None


# --------------------------------------------------------------------------
# accessory proteins of a listed fragment
# --------------------------------------------------------------------------

def test_extra_protein_restrictions_are_lifted_for_a_listed_fragment():
    from repseq.phylo.per_protein import ExtraPickContext, pick_extra_cds

    cds = {"sequence": "KVLLA", "product": "nucleocapsid protein",
           "protein_id": "p1"}                 # short, and no Met start
    ctx = ExtraPickContext(
        hmm_active=False, overlap_tolerance=0,
        bounds={("N", None): (300, 500)}, claimants={},
        require_met_start=True,
    )
    args = ([cds], "N", [], ["nucleocapsid"], None, ctx)
    assert pick_extra_cds(*args)[0] is None
    assert pick_extra_cds(*args, waive_restrictions=True)[0] is cds


def test_partial_status_is_per_segment_for_a_segmented_isolate():
    """An isolate whose S segment is a fragment has a full-length L. It is a
    fragment in the S trees only."""
    from repseq.phylo.per_protein import partial_in_scope, partial_owner_ids

    seg_l, seg_s = _seq("L.1"), _seq("S.1", partial=True)
    seg_l.segment, seg_s.segment = "L", "S"
    l_cds = {"sequence": "M" * 50, "protein_id": "pl"}
    s_cds = {"sequence": "M" * 9, "protein_id": "ps"}
    seg_l.proteins, seg_s.proteins = [l_cds], [s_cds]
    iso = _seq("CONCAT|iso1")
    iso.accession = None
    iso.concat_segments = [seg_l, seg_s]

    assert partial_in_scope(iso, "S") and not partial_in_scope(iso, "L")
    assert partial_owner_ids(iso, s_cds) == ["S.1"]
    assert partial_owner_ids(iso, l_cds) == []


def test_partial_split_honours_the_per_tree_fragment_set():
    from repseq.phylo.pipeline import partial_split

    reps = [_seq("a"), _seq("b"), _seq("c", partial=True)]
    # Any-segment default: c is held back.
    assert [r.id for r in partial_split(reps, {})[1]] == ["c"]
    # This tree's segment of c is full length: nothing is held back.
    assert partial_split(reps, {}, set()) == (reps, [])


def test_a_failed_tree_is_not_reported_as_holding_the_fragment(tmp_path):
    from repseq.phylo import pipeline as pl

    msa = tmp_path / "X_msa.fasta"
    cfg = {"_partial_runtime": {
        "trees": {"X": {"fragment_ids": ["c"]}, "Y": {"fragment_ids": ["c"]}},
        "msa_fragment_rows": {str(msa.resolve()): ["S0003"]},
    }}
    with patch.object(pl, "_build_tree_impl", side_effect=pl.PhyloError("boom")):
        with pytest.raises(pl.PhyloError):
            pl._build_tree([], {}, is_protein=True, cfg=cfg, out_dir=tmp_path,
                           file_prefix="X", xml_name_prefix="X")
    assert set(cfg["_partial_runtime"]["trees"]) == {"Y"}
    assert cfg["_partial_runtime"]["msa_fragment_rows"] == {}


# --------------------------------------------------------------------------
# QC: which setting kept a record
# --------------------------------------------------------------------------

def test_a_waived_fragment_is_not_credited_to_the_force_keep_list():
    from repseq.overrides import ProtectionPolicy, protected_keep

    cfg = copy.deepcopy(DEFAULTS)
    cfg["overrides"]["partial_records"]["ids"] = ["FRAG.1"]
    policy = ProtectionPolicy.from_cfg(cfg)
    report = QCReport()
    frag = _seq("FRAG.1", partial=True)
    assert protected_keep(frag, "annotation", "annotation_keyword:partial",
                          policy, report)
    assert report.protected[0]["via"] == "partial_records"


def test_segment_length_filter_spares_a_listed_partial_segment():
    from repseq.segmented.completeness import segment_length_filter

    seg_l = _seq("L.1")
    short = _seq("S.1", partial=True)
    other = [_seq("L.2"), _seq("S.2")]
    report = QCReport()
    kept = segment_length_filter(
        {"iso1": [seg_l, short], "iso2": other}, ["L", "S"],
        {"S": {"min": 1000}}, report,
    )
    assert list(kept) == ["iso1"]             # iso2's S is simply too short
    assert report.protected[0]["id"] == "S.1"
    assert report.protected[0]["via"] == "partial_records"


# --------------------------------------------------------------------------
# config: a block with every key commented out
# --------------------------------------------------------------------------

def test_a_bare_config_block_keeps_the_defaults():
    merged = _deep_merge(DEFAULTS, {
        "phylo": {"codon_tree": None},
        "overrides": {"partial_records": None},
    })
    assert merged["phylo"]["codon_tree"] == DEFAULTS["phylo"]["codon_tree"]
    assert (merged["overrides"]["partial_records"]
            == DEFAULTS["overrides"]["partial_records"])
    # A scalar can still be set to null.
    assert _deep_merge({"a": 1}, {"a": None}) == {"a": None}


# --------------------------------------------------------------------------
# the codon tree is not a marker tree
# --------------------------------------------------------------------------

_MONO = ["tree", "rank", "taxon", "n_leaves", "status", "n_clusters",
         "n_intruders", "intruder_clusters", "intruder_taxa"]


def _mono_tsv(tmp_path, rows):
    (tmp_path / "x_monophyly.tsv").write_text(
        "\n".join("\t".join(r) for r in [_MONO, *rows]) + "\n")


def test_a_break_on_the_codon_tree_alone_is_not_a_reassortment_call(tmp_path):
    from repseq.output.flags import collect_flags
    from repseq.output.segment_status import write_segment_status_matrix

    _mono_tsv(tmp_path, [
        ["x_tree.xml", "genus", "G", "9", "monophyletic", "1", "0", "0", ""],
        ["x_codon_tree.xml", "genus", "G", "9", "polyphyletic", "3", "4", "2", "H"],
    ])
    assert not [f for f in collect_flags(tmp_path, "x")
                if f.category == "reassortment"]
    lines = write_segment_status_matrix(tmp_path, "x").read_text().splitlines()
    row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert row["single_marker_break"] == "" and row["n_nonmono"] == "0"


def test_the_codon_tree_does_not_hide_a_real_single_marker_break(tmp_path):
    from repseq.output.segment_status import write_segment_status_matrix

    _mono_tsv(tmp_path, [
        ["x_tree.xml", "genus", "G", "9", "monophyletic", "1", "0", "0", ""],
        ["x_codon_tree.xml", "genus", "G", "9", "polyphyletic", "3", "4", "2", "H"],
        ["x_per_protein/Spike_tree.xml", "genus", "G", "9", "polyphyletic",
         "2", "1", "1", "H"],
    ])
    lines = write_segment_status_matrix(tmp_path, "x").read_text().splitlines()
    row = dict(zip(lines[0].split("\t"), lines[1].split("\t")))
    assert row["single_marker_break"] == "Spike"


def test_codon_alignment_has_its_own_conservation_role(tmp_path):
    from repseq.phylo.conservation import write_msa_conservation_report

    aln = ">a\nATGAAAGTT\n>b\nATGAAAGTT\n>c\nATGAAGGTT\n"
    (tmp_path / "run_msa.fasta").write_text(">a\nMKV\n>b\nMKV\n>c\nMKV\n")
    (tmp_path / "run_codon_msa.fasta").write_text(aln)

    def roles(cfg):
        lines = write_msa_conservation_report(tmp_path, "run", cfg=cfg) \
            .read_text().splitlines()
        hdr = lines[0].split("\t")
        return {r.split("\t")[hdr.index("role")]: r.split("\t")[hdr.index("trimmed")]
                for r in lines[1:]}

    got = roles({"_codon_runtime": {"method": "python back-translation"}})
    assert got == {"genome": "FALSE", "codon": "FALSE"}
    got = roles({"_codon_runtime": {
        "method": "trimAl -backtrans -automated1 (columns match the protein tree)"}})
    assert got["codon"] == "TRUE"


# --------------------------------------------------------------------------
# the pre-cluster tree marks listed fragments like every other tree
# --------------------------------------------------------------------------

def test_pre_cluster_tree_marks_partial_records(tmp_path, make_seq):
    pytest.importorskip("Bio")
    from repseq.phylo.pre_cluster import run_pre_cluster_phylogeny
    from tests.test_pre_cluster_tree import _stub_fasttree, _stub_mafft

    seqs = [make_seq(f"s{i}", "ACGTACGT", organism="Virus A") for i in range(4)]
    seqs[0].partial_record = True          # a representative AND a fragment
    seqs[1].partial_record = True
    cfg = {
        "clustering": {"alphabet_for_clustering": "nucleotide"},
        "segmented": {"enabled": False},
        "output": {"dir": str(tmp_path), "prefix": "t"},
        "temp_dir": str(tmp_path / "tmp"),
    }
    with patch("repseq.phylo.pre_cluster.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.pre_cluster.run_fasttree", side_effect=_stub_fasttree):
        run_pre_cluster_phylogeny(seqs, [seqs[0]], cfg, tmp_path, "t")
    xml = (tmp_path / "t_pre_cluster_tree.xml").read_text()
    assert "[repr] [partial] " in xml
    assert xml.count("[partial] ") == 2
    assert len(re.findall(r'ref="repseq:partial_match"', xml)) == 2
