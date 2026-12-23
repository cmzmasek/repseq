"""Partial-gene records (``overrides.partial_records``).

A partial-GENE record — an N-gene amplicon, an nsp12 fragment — carries an
unambiguous HMM match over a short stretch of the model. The HMM tier rejects
it not on the score, which is typically far above the GA cutoff, but on
``hmm.relative_length_cutoff`` (the fraction of the model a hit spans) and, for
a multidomain token, on the domains the fragment never reaches. This block
relaxes exactly those, **for the listed records only**.

The central guarantee these tests defend is the one the designer asked for:
*everything else gates byte-identically to a run without the block.* Several
tests below therefore assert on the records that were NOT listed.
"""

import copy

import pytest

from repseq.config import DEFAULTS, validate_config
from repseq.hmm.runner import cds_satisfies_token, passes_cutoffs
from repseq.models import (
    RESERVED_LABEL_KEYS, Sequence, SequenceSource, SequenceType,
)
from repseq.overrides import (
    PARTIAL_IMPLIED_STAGES,
    PartialRecordPolicy,
    ProtectionPolicy,
    record_is_partial,
)


# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

def _cfg(**partial):
    cfg = copy.deepcopy(DEFAULTS)
    cfg["overrides"]["partial_records"].update(partial)
    return cfg


def _seq(sid, *, accession=None, partial=False):
    return Sequence(
        id=sid,
        sequence="ACGT" * 10,
        seq_type=SequenceType.NUCLEOTIDE,
        source=SequenceSource.NCBI,
        accession=accession if accession is not None else sid,
        description="",
        header=sid,
        partial_record=partial,
    )


def _hit(target, *, hmm_len=300, hmm_from=1, hmm_to=280,
         dom_score=200.0, dom_evalue=1e-50, ali_from=1, ali_to=280):
    """A domtbl-shaped hit. Coverage is the HMM MODEL span, so the hmm_*
    coordinates — not the ali_* ones — drive the coverage gate."""
    return {
        "target": target,
        "dom_score": dom_score,
        "dom_evalue": dom_evalue,
        "hmm_len": hmm_len,
        "hmm_from": hmm_from,
        "hmm_to": hmm_to,
        "ali_from": ali_from,
        "ali_to": ali_to,
        "ali_span": ali_to - ali_from + 1,
    }


# --------------------------------------------------------------------------
# config surface
# --------------------------------------------------------------------------

def test_defaults_carry_the_block_with_an_empty_list():
    pr = DEFAULTS["overrides"]["partial_records"]
    assert pr["ids"] == []
    assert pr["min_coverage"] == 0.15
    assert pr["allow_partial_architecture"] is True
    assert pr["min_peptides_hit"] == 1


def test_shipped_default_config_still_validates():
    assert validate_config(copy.deepcopy(DEFAULTS)) == []


@pytest.mark.parametrize("bad", [0, -0.1, 1.5, "0.2", True])
def test_min_coverage_must_be_a_fraction(bad):
    errs = validate_config(_cfg(min_coverage=bad))
    assert any("min_coverage" in e for e in errs)


@pytest.mark.parametrize("bad", [0, -1, 1.5, "2", True])
def test_min_peptides_hit_must_be_a_positive_int(bad):
    errs = validate_config(_cfg(min_peptides_hit=bad))
    assert any("min_peptides_hit" in e for e in errs)


def test_listing_an_id_both_excluded_and_partial_is_an_error():
    cfg = _cfg(ids=["QB437777.1"])
    cfg["overrides"]["exclude"].update({"enabled": True, "ids": ["qb437777"]})
    errs = validate_config(cfg)
    assert any("partial_records" in e and "exclude" in e for e in errs)


def test_a_clean_block_validates():
    assert validate_config(_cfg(ids=["QB437777.1"], min_coverage=0.2)) == []


# --------------------------------------------------------------------------
# policy
# --------------------------------------------------------------------------

def test_policy_matches_ignoring_version_and_case():
    p = PartialRecordPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    assert p.matches(_seq("qb437777"))
    assert p.matches(_seq("QB437777.2"))
    assert not p.matches(_seq("QB437778.1"))


def test_policy_is_disabled_without_ids():
    p = PartialRecordPolicy.from_cfg(_cfg())
    assert not p.enabled
    assert not p.matches(_seq("QB437777.1"))
    # A disabled policy must not relax anything.
    assert p.coverage_for(_seq("QB437777.1"), 0.5) == 0.5


def test_coverage_and_floor_apply_only_to_listed_records():
    p = PartialRecordPolicy.from_cfg(
        _cfg(ids=["QB437777.1"], min_coverage=0.15, min_peptides_hit=1)
    )
    assert p.coverage_for(_stamped("QB437777.1"), 0.5) == 0.15
    assert p.coverage_for(_seq("NC_019843.3"), 0.5) == 0.5
    assert p.min_peptides_hit_for(_stamped("QB437777.1"), 3) == 1
    assert p.min_peptides_hit_for(_seq("NC_019843.3"), 3) == 3


def _stamped(acc):
    """A record as the pipeline sees it after ``_mark_partial_records``:
    every later stage reads this flag, never the id list."""
    seq = _seq(acc)
    seq.partial_record = True
    return seq


# --------------------------------------------------------------------------
# implied QC waivers
# --------------------------------------------------------------------------

def test_listing_implies_the_length_and_marker_quality_waivers():
    """Listing a record waives the genome-length filter, the annotation
    keyword filter and BOTH marker-quality checks without protect_qc — a
    partial record fails them by construction (its GenBank title says
    "partial cds"), so a second knob would only be a way to get it wrong."""
    prot = ProtectionPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    seq = _stamped("QB437777.1")
    for stage in PARTIAL_IMPLIED_STAGES:
        assert prot.protects(seq, stage), stage
    assert {"length", "annotation", "marker_quality"} == set(
        PARTIAL_IMPLIED_STAGES)


def test_the_waiver_reads_the_stamped_flag_not_the_id_list():
    """An id that matches the list but was never stamped (an isolate name
    filled in after stamping, say) gets NO waiver: gating and marking must
    agree, and marking reads the flag."""
    prot = ProtectionPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    assert not prot.protects(_seq("QB437777.1"), "length")
    p = PartialRecordPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    assert p.coverage_for(_seq("QB437777.1"), 0.5) == 0.5


def test_the_implied_waiver_does_not_widen_to_other_stages():
    prot = ProtectionPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    seq = _stamped("QB437777.1")
    for stage in ("duplicates", "ambiguous", "hmm",
                  "protein_count", "taxonomy_consistency", "protein_quality"):
        assert not prot.protects(seq, stage), stage


def test_the_implied_waiver_does_not_reach_other_records():
    prot = ProtectionPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    assert not prot.protects(_seq("NC_019843.3"), "length")
    assert not prot.protects(_seq("NC_019843.3"), "marker_quality")


def test_protects_any_covers_an_isolate_through_one_partial_segment():
    prot = ProtectionPolicy.from_cfg(_cfg(ids=["QB437777.1"]))
    segs = [_seq("OTHER.1"), _stamped("QB437777.1")]
    assert prot.protects_any(segs, "length")
    assert not prot.protects_any([_seq("OTHER.1")], "length")


def test_no_partial_ids_leaves_protection_exactly_as_before():
    """The empty-list case must behave like a config with no block at all."""
    cfg = _cfg()
    cfg["overrides"].update({"protect_qc": True, "ids": ["AB1.1"]})
    prot = ProtectionPolicy.from_cfg(cfg)
    assert prot.protects(_seq("AB1.1"), "length")
    assert not prot.protects(_seq("ZZ9.9"), "length")


# --------------------------------------------------------------------------
# coverage gating
# --------------------------------------------------------------------------

def test_a_short_but_high_scoring_hit_fails_the_normal_coverage_gate():
    """The premise of the whole feature: an N-gene fragment scores far above
    GA yet covers under half the model, and coverage is what rejects it."""
    hit = _hit("CoV_nucleocap", hmm_len=300, hmm_from=1, hmm_to=145)
    assert not passes_cutoffs(hit, {"CoV_nucleocap": 30.0}, 1e-5, 0.5, True)
    # Same hit, same score gate, relaxed coverage → accepted.
    assert passes_cutoffs(hit, {"CoV_nucleocap": 30.0}, 1e-5, 0.15, True)


def test_relaxed_coverage_still_enforces_the_score_gate():
    """Only shortness is forgiven. A weak match stays rejected, which is what
    keeps the relaxation from admitting noise."""
    weak = _hit("CoV_nucleocap", hmm_len=300, hmm_from=1, hmm_to=145,
                dom_score=12.0, dom_evalue=1.0)
    assert not passes_cutoffs(weak, {"CoV_nucleocap": 30.0}, 1e-5, 0.15, True)


# --------------------------------------------------------------------------
# partial architecture
# --------------------------------------------------------------------------

def test_a_multidomain_token_normally_needs_every_domain():
    hits = [_hit("RdRP_1", ali_from=400, ali_to=700)]
    for h in hits:
        h["passing"] = True
    assert cds_satisfies_token(hits, ["CoV_RPol_N", "RdRP_1"]) is None


def test_partial_ok_admits_a_subset_of_a_multidomain_token():
    """An nsp12 fragment carries RdRP_1 but not the upstream CoV_RPol_N."""
    hits = [_hit("RdRP_1", ali_from=400, ali_to=700)]
    for h in hits:
        h["passing"] = True
        h["partial_ok"] = True
    assert cds_satisfies_token(hits, ["CoV_RPol_N", "RdRP_1"]) is not None


def test_partial_ok_still_enforces_the_order_of_the_domains_present():
    """Absence is forgiven; a scrambled architecture is not."""
    hits = [
        _hit("B", ali_from=10, ali_to=100),
        _hit("A", ali_from=200, ali_to=300),
    ]
    for h in hits:
        h["passing"] = True
        h["partial_ok"] = True
    # Declared N->C order is A--B, but B lies upstream of A here.
    assert cds_satisfies_token(hits, ["A", "B"]) is None


def test_partial_ok_needs_at_least_one_named_domain():
    hits = [_hit("Unrelated", ali_from=1, ali_to=100)]
    for h in hits:
        h["passing"] = True
        h["partial_ok"] = True
    assert cds_satisfies_token(hits, ["A", "B"]) is None


def test_one_unflagged_hit_disables_the_relaxation():
    """The flag must be unanimous: a complete record that merely shares a CDS
    list with a fragment must not inherit the relaxation."""
    hits = [
        _hit("RdRP_1", ali_from=400, ali_to=700),
        _hit("Other", ali_from=800, ali_to=900),
    ]
    hits[0].update({"passing": True, "partial_ok": True})
    hits[1].update({"passing": True})          # not flagged
    assert cds_satisfies_token(hits, ["CoV_RPol_N", "RdRP_1"]) is None


def test_the_slicer_mirrors_the_subset_rule():
    """hmm.runner and polyprotein.slicer must agree, or a token one calls
    satisfiable and the other does not would silently lose every
    OR-alternative tiebreak."""
    from repseq.polyprotein.slicer import (
        _satisfying_span_for_token, _token_worst_evalue,
    )

    hits = [_hit("RdRP_1", ali_from=400, ali_to=700)]
    for h in hits:
        h["passing"] = True
        h["partial_ok"] = True
    span = _satisfying_span_for_token(hits, "CoV_RPol_N--RdRP_1")
    assert span is not None
    # In lockstep: a satisfied token must also be scorable.
    assert _token_worst_evalue(hits, "CoV_RPol_N--RdRP_1", 0) is not None


def test_the_slicer_subset_rule_is_off_without_the_flag():
    from repseq.polyprotein.slicer import _satisfying_span_for_token

    hits = [_hit("RdRP_1", ali_from=400, ali_to=700)]
    for h in hits:
        h["passing"] = True
    assert _satisfying_span_for_token(hits, "CoV_RPol_N--RdRP_1") is None


# --------------------------------------------------------------------------
# marking
# --------------------------------------------------------------------------

def test_record_is_partial_reads_the_stamped_flag():
    assert record_is_partial(_seq("A", partial=True))
    assert not record_is_partial(_seq("A"))


def test_a_concat_is_partial_when_any_segment_is():
    concat = _seq("CONCAT|iso1")
    concat.concat_segments = [_seq("S1"), _seq("S2", partial=True)]
    assert record_is_partial(concat)


def test_partial_match_is_a_reserved_label_key():
    """It is emitted as a FASTA tag and a leaf property, so a custom
    --field of that name must not be able to shadow it."""
    assert "partial_match" in RESERVED_LABEL_KEYS


def test_the_fasta_tag_appears_only_for_partial_records():
    from repseq.output.report import _identity_tag_specs

    plain = dict(_identity_tag_specs(_seq("A"), "iso1"))
    assert "partial_match" not in plain
    tagged = dict(_identity_tag_specs(_seq("A", partial=True), "iso1"))
    assert tagged["partial_match"] == "true"


def test_the_phyloxml_property_is_emitted_only_for_listed_leaves(tmp_path):
    """repseq:partial_match goes on the partial leaves ONLY — unlike
    is_representative, which is emitted on every leaf. A tree with no partial
    records must stay byte-identical to pre-feature output."""
    import xml.etree.ElementTree as ET

    from repseq.phylo.phyloxml_writer import write_phyloxml

    reps = [_seq("A"), _seq("B", partial=True), _seq("C")]
    nwk = tmp_path / "t.nwk"
    nwk.write_text("((S0001:0.1,S0002:0.1):0.1,S0003:0.1);\n")
    out = tmp_path / "t.xml"
    write_phyloxml(
        newick_path=nwk,
        phyloxml_path=out,
        representatives=reps,
        id_map={"S0001": "A", "S0002": "B", "S0003": "C"},
        cfg={},
        prefix="x",
        alphabet="nucleotide",
        msa_tool="mafft",
        msa_version=None,
        tree_tool="fasttree",
        tree_version=None,
        model=None,
        ufboot=None,
        partial_ids={"B"},
    )
    refs = [
        el.get("ref") for el in ET.parse(out).getroot().iter()
        if el.tag.endswith("property")
    ]
    assert refs.count("repseq:partial_match") == 1


# --------------------------------------------------------------------------
# alignment: the fixed backbone
# --------------------------------------------------------------------------

def test_partial_split_holds_the_fragments_back():
    from repseq.phylo.pipeline import partial_split

    reps = [_seq("A"), _seq("B"), _seq("F", partial=True)]
    backbone, frags = partial_split(reps, {})
    assert [r.id for r in backbone] == ["A", "B"]
    assert [r.id for r in frags] == ["F"]


def test_partial_split_is_a_no_op_without_partial_records():
    from repseq.phylo.pipeline import partial_split

    reps = [_seq("A"), _seq("B")]
    backbone, frags = partial_split(reps, {})
    assert [r.id for r in backbone] == ["A", "B"]
    assert frags == []


def test_partial_split_needs_two_full_length_members_for_a_backbone():
    """MAFFT cannot align a one-sequence backbone; fall back to one joint
    run rather than fail."""
    from repseq.phylo.pipeline import partial_split

    reps = [_seq("A"), _seq("F", partial=True)]
    backbone, frags = partial_split(reps, {})
    assert [r.id for r in backbone] == ["A", "F"]
    assert frags == []


def test_add_fragments_command_is_built_as_documented(monkeypatch, tmp_path):
    """`mafft --addfragments FRAGS --keeplength BACKBONE` — --keeplength is
    what guarantees the backbone's column count survives."""
    from repseq.phylo import mafft as mafft_mod

    seen = {}

    def _fake_run_streaming(cmd, **kw):
        seen["cmd"] = cmd
        Path = type(tmp_path)
        out = kw.get("stdout_file")
        if out is not None:
            Path(out).write_text(">S0001\nACGT\n")

    monkeypatch.setattr(mafft_mod, "_check_mafft", lambda: "mafft")
    monkeypatch.setattr(mafft_mod, "run_streaming", _fake_run_streaming)
    mafft_mod.run_mafft_add_fragments(
        tmp_path / "bb.fasta", tmp_path / "fr.fasta", tmp_path / "out.fasta",
        {"threads": 2},
    )
    cmd = seen["cmd"]
    assert cmd[0] == "mafft"
    assert "--addfragments" in cmd
    assert cmd[cmd.index("--addfragments") + 1].endswith("fr.fasta")
    assert "--keeplength" in cmd
    # The backbone ALIGNMENT is the positional input, not the fragments.
    assert cmd[-1].endswith("bb.fasta")


# --------------------------------------------------------------------------
# sweeps that must leave partial leaves out
# --------------------------------------------------------------------------

def test_conservation_can_drop_fragment_rows_by_id(tmp_path):
    """A mostly-gap row would drag every column it does not cover towards
    'variable'. With --keeplength the columns are unchanged, so dropping the
    rows must reproduce the scores of a run that never listed them."""
    from repseq.phylo.conservation import _read_msa_rows

    msa = tmp_path / "x_msa.fasta"
    msa.write_text(
        ">S0001 label one\nACGTACGT\n"
        ">S0002 label two\nACGTACGT\n"
        ">S0003 frag\n----ACGT\n"
    )
    assert len(_read_msa_rows(msa)) == 3
    kept = _read_msa_rows(msa, exclude_ids={"S0003"})
    assert kept == ["ACGTACGT", "ACGTACGT"]


def test_monophyly_ignores_a_partial_leaf(tmp_path):
    """A fragment is in only the one or two trees its gene covers. Left in, it
    is a labelled leaf the other marker trees lack — which is exactly the
    shape that reads as a single_marker_break. Its labels are dropped, and an
    unlabelled leaf is already treated as absent rather than foreign."""
    from repseq.phylo.monophyly import _parse_tree

    xml = tmp_path / "t.xml"
    xml.write_text(
        '<?xml version="1.0"?>\n'
        '<phyloxml xmlns="http://www.phyloxml.org">\n'
        ' <phylogeny rooted="true">\n'
        '  <clade>\n'
        '   <clade><name>a</name>\n'
        '    <property ref="repseq:genus" datatype="xsd:string" '
        'applies_to="clade">Betacoronavirus</property>\n'
        '   </clade>\n'
        '   <clade><name>b</name>\n'
        '    <property ref="repseq:genus" datatype="xsd:string" '
        'applies_to="clade">Betacoronavirus</property>\n'
        '    <property ref="repseq:partial_match" datatype="xsd:boolean" '
        'applies_to="clade">true</property>\n'
        '   </clade>\n'
        '  </clade>\n'
        ' </phylogeny>\n'
        '</phyloxml>\n'
    )
    parsed = _parse_tree(xml)
    assert parsed is not None
    _root, leaf_taxa = parsed
    assert leaf_taxa[0] == {"genus": "Betacoronavirus"}
    assert leaf_taxa[1] == {}      # partial leaf contributes to no group


# --------------------------------------------------------------------------
# audit table
# --------------------------------------------------------------------------

def test_audit_tsv_is_absent_when_nothing_is_listed(tmp_path):
    from repseq.output.report import write_partial_records_tsv

    path = tmp_path / "x_partial_records.tsv"
    assert write_partial_records_tsv({}, [], path) is False
    assert not path.exists()


def test_audit_tsv_reports_every_listed_id_with_its_status(tmp_path):
    """Including the ones that never reached a tree — relaxed gating admits a
    record, it does not promise a placement."""
    from repseq.output.report import write_partial_records_tsv

    rep_placed = _seq("QB437777.1", partial=True)
    rep_unplaced = _seq("QB437778.1", partial=True)
    cfg = {
        "_partial_runtime": {
            "listed": ["QB437777.1", "QB437778.1", "QB999999.1", "PZ019078.1"],
            "matched_ids": ["QB437777.1", "QB437778.1", "PZ019078.1"],
            "min_coverage": 0.15,
            "allow_partial_architecture": True,
            "trees": {
                "x_RdRP": {"fragment_ids": ["QB437777.1"], "n_fragments": 1},
            },
        }
    }
    path = tmp_path / "x_partial_records.tsv"
    assert write_partial_records_tsv(cfg, [rep_placed, rep_unplaced], path)
    rows = [l.split("\t") for l in path.read_text().splitlines()]
    header, body = rows[0], {r[0]: r for r in rows[1:]}
    assert header[0] == "id" and header[-1] == "status"
    assert len(body) == 4
    assert body["QB437777.1"][header.index("status")] == "placed"
    assert body["QB437777.1"][header.index("trees")] == "x_RdRP"
    assert body["QB437778.1"][header.index("status")] == "no_tree"
    assert body["QB999999.1"][header.index("status")] == "not_in_input"
    # In the input and admitted, but it won no representative slot.
    assert body["PZ019078.1"][header.index("status")] == "not_representative"


def _audit(tmp_path, cfg, reps, **kw):
    from repseq.output.report import write_partial_records_tsv

    path = tmp_path / "x_partial_records.tsv"
    assert write_partial_records_tsv(cfg, reps, path, **kw)
    rows = [l.split("\t") for l in path.read_text().splitlines()]
    return rows[0], {r[0]: r for r in rows[1:]}


def test_audit_separates_qc_removal_from_losing_the_rep_slot(tmp_path, capsys):
    """A pin cannot bring back a record QC removed, so it must not be
    reported as `not_representative` with advice to pin it."""
    from repseq.models import QCReport

    qc = QCReport()
    qc.add_removed("QB1.1", "ambiguous_fraction:0.400>0.05")
    survivor = _seq("QB2.1", partial=True)
    cfg = {"_partial_runtime": {
        "listed": ["QB1.1", "QB2.1", "QB3.1"],
        "matched_ids": ["QB1.1", "QB2.1", "QB3.1"],
    }}
    header, body = _audit(tmp_path, cfg, [], qc_report=qc, pool=[survivor])
    st, why = header.index("status"), header.index("qc_reason")
    assert body["QB1.1"][st] == "removed_by_qc"
    assert body["QB1.1"][why] == "ambiguous_fraction:0.400>0.05"
    assert body["QB2.1"][st] == "not_representative"
    assert body["QB3.1"][st] == "not_in_pool"
    err = capsys.readouterr().err
    pin_line = next(l for l in err.splitlines() if "--pin-ids" in l)
    assert "QB2.1" in pin_line and "QB1.1" not in pin_line
    assert "--protect-ids" in err


def test_audit_says_when_no_tree_was_built(tmp_path):
    rep = _seq("QB2.1", partial=True)
    cfg = {"_partial_runtime": {"listed": ["QB2.1"], "matched_ids": ["QB2.1"]}}
    header, body = _audit(tmp_path, cfg, [rep], trees_built=False)
    assert body["QB2.1"][header.index("status")] == "no_tree_built"


def test_audit_finds_a_segmented_fragment_through_its_isolate(tmp_path):
    """Trees of a segmented run hold one CONCAT leaf per isolate, an id no
    user ever listed. The listed accession is one of its segments'."""
    seg_s = _seq("QB7.1", partial=True)
    seg_l = _seq("QB8.1")
    iso = _seq("CONCAT|iso1")
    iso.accession = None
    iso.concat_segments = [seg_l, seg_s]
    cfg = {"_partial_runtime": {
        "listed": ["QB7.1"], "matched_ids": ["QB7.1"],
        "trees": {"x_S": {"fragment_ids": ["CONCAT|iso1"],
                          "record_ids": ["QB7.1"], "n_fragments": 1}},
    }}
    header, body = _audit(tmp_path, cfg, [iso])
    assert body["QB7.1"][header.index("status")] == "placed"
    assert body["QB7.1"][header.index("selected_as_representative")] == "TRUE"


def test_fragment_rows_are_keyed_by_absolute_path(tmp_path, monkeypatch):
    """The conservation sweep walks from the run's TOP-LEVEL output dir, while
    the per-protein builders pass their own subdirectory as out_dir. A relative
    key therefore names the same alignment two different ways and the sweep
    silently matches only the genome tree — observed on real data as a
    Nucleocapsid row still counting its 3 fragment rows. Both sides key on the
    resolved absolute path."""
    from repseq.phylo import pipeline as pl

    sub = tmp_path / "run_extra_protein"
    sub.mkdir()
    msa = sub / "Nucleocapsid_msa.fasta"
    msa.write_text(">S0001 a\nACGT\n>S0002 b\nACGT\n")

    monkeypatch.setattr(pl, "run_mafft_add_fragments",
                        lambda *a, **k: None)
    cfg: dict = {}
    frag = _seq("F", partial=True)
    pl.fit_fragments_onto(
        msa, [frag], {"S0001": "A", "S0002": "B", "S0003": "F"},
        cfg=cfg, out_dir=sub, file_prefix="Nucleocapsid",
        label="Nucleocapsid", bodies={"F": "ACGT"}, labels={},
    )
    keys = list(cfg["_partial_runtime"]["msa_fragment_rows"])
    assert keys == [str(msa.resolve())]
    # The short id, not the real id — MSA rows carry short ids.
    assert cfg["_partial_runtime"]["msa_fragment_rows"][keys[0]] == ["S0003"]
