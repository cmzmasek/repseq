"""Partitioned-supermatrix tree (2E): per-family alignment, column-wise
concatenation, NEXUS charsets, IQ-TREE partition dispatch, and the
soft-fallback contract.

MAFFT / IQ-TREE subprocesses are mocked on ``repseq.phylo.partition`` (where
``build_partitioned_phylogeny`` calls them) so the supermatrix assembly,
partition-file generation, and run_phylogeny dispatch can be locked without
real binaries.
"""
from __future__ import annotations

from pathlib import Path
from unittest.mock import patch

from repseq.models import Sequence, SequenceType
from repseq.phylo.partition import (
    _nexus_safe,
    build_partitioned_phylogeny,
    build_supermatrix,
    read_msa,
    write_partition_nexus,
)
from repseq.phylo.pipeline import run_phylogeny


# ---------------------------------------------------------------------------
# Builders (mirror tests/test_per_protein.py)
# ---------------------------------------------------------------------------

def _hit(target, e=1e-20, ali_from=1, ali_to=100, passing=True):
    return {
        "target": target, "dom_evalue": e,
        "ali_from": ali_from, "ali_to": ali_to, "passing": passing,
    }


def _prot(pid, product, seq, hits):
    return {
        "protein_id": pid, "product": product,
        "length": len(seq), "sequence": seq, "hmm_hits": hits,
    }


def _segseq(segment, proteins, accession):
    return Sequence(
        id=accession, header=accession, sequence="ACGT" * 30,
        seq_type=SequenceType.NUCLEOTIDE, accession=accession,
        segment=segment, proteins=proteins,
    )


def _concat_rep(iso, seg_to_proteins):
    segs = [_segseq(s, ps, f"{iso}_{s}") for s, ps in seg_to_proteins.items()]
    rep = Sequence(
        id=f"CONCAT|{iso}", header=iso, sequence="ACGT" * 90,
        seq_type=SequenceType.NUCLEOTIDE, isolate_id=iso, concat_segments=segs,
    )
    # alphabet=protein gate needs a populated protein_sequence on every rep.
    rep.protein_sequence = "M" * 120
    return rep


def _S_prot(n):
    return [_prot("S_N", "nucleoprotein", "M" * n, [_hit("Bunya_nucleocap")])]


def _M_prot(n):
    return [_prot(
        "M_GP", "glycoprotein", "K" * n,
        [_hit("Bunya_G2", ali_from=10, ali_to=100),
         _hit("Bunya_G1", ali_from=150, ali_to=250)],
    )]


def _cfg(segment_markers, *, tool="iqtree", enabled=True, linkage="proportional"):
    return {
        "clustering": {"alphabet_for_clustering": "protein"},
        "phylo": {
            "tool": tool,
            "partition": {"enabled": enabled, "linkage": linkage, "models": {}},
        },
        "segmented": {
            "enabled": True, "virus": "Bunya",
            "viruses": {"Bunya": {
                "segments": ["M", "S"],
                "segment_markers": segment_markers,
            }},
        },
        "_hmm_runtime": {"active": True},
    }


_TWO_FAMILIES = {
    "S": {"hmms": ["Bunya_nucleocap"]},
    "M": {"hmms": ["Bunya_G2--Bunya_G1"]},
}


def _three_reps():
    return [
        _concat_rep(f"iso{i}", {"S": _S_prot(200 + i), "M": _M_prot(400 + i)})
        for i in range(3)
    ]


# ---------------------------------------------------------------------------
# Pure helpers
# ---------------------------------------------------------------------------

def test_nexus_safe_collapses_multidomain_separator_and_specials():
    assert _nexus_safe("M_Bunya_G2--Bunya_G1") == "M_Bunya_G2_Bunya_G1"
    assert _nexus_safe("PF00937.24") == "PF00937_24"
    assert _nexus_safe("") == "part"


def test_build_supermatrix_concatenates_in_order_with_column_offsets():
    fam = [
        ("FamA", "FamA", {"S0001": "AAA", "S0002": "A-A"}),
        ("FamB", "FamB", {"S0001": "CCCC", "S0002": "CC--"}),
    ]
    sup, blocks = build_supermatrix(fam, ["S0001", "S0002"])
    assert sup["S0001"] == "AAACCCC"
    assert sup["S0002"] == "A-ACC--"
    # 1-based inclusive ranges, contiguous.
    assert blocks == [("FamA", "FamA", 1, 3), ("FamB", "FamB", 4, 7)]


def test_build_supermatrix_gap_fills_missing_family():
    """A row absent from a family gets that block filled with '-' × width."""
    fam = [
        ("FamA", "FamA", {"S0001": "MMM", "S0002": "MM-"}),
        ("FamB", "FamB", {"S0001": "KKKK"}),  # S0002 lacks FamB
    ]
    sup, blocks = build_supermatrix(fam, ["S0001", "S0002"])
    assert sup["S0001"] == "MMMKKKK"
    assert sup["S0002"] == "MM-" + "----"   # 4-wide gap block
    assert blocks[1] == ("FamB", "FamB", 4, 7)


def test_write_partition_nexus_modelfinder_by_default(tmp_path):
    """No pinned models → charsets-only file, NO charpartition (per-partition
    ModelFinder runs via -m MFP on the CLI). MFP must NEVER appear in a
    charpartition — IQ-TREE reads it as a model-file path and aborts
    "File not found MFP"."""
    p = tmp_path / "part.nex"
    has_models = write_partition_nexus(
        [("L_RdRP_4", "L_RdRP_4", 1, 741), ("S_Nuc", "S_Nuc", 742, 941)],
        {}, p,
    )
    text = p.read_text()
    assert "charset L_RdRP_4 = 1-741;" in text
    assert "charset S_Nuc = 742-941;" in text
    assert "charpartition" not in text
    assert "MFP" not in text
    assert has_models is False


def test_write_partition_nexus_pins_models_when_all_pinned(tmp_path):
    """Every family pinned → a charpartition with concrete models; returns
    True so the caller runs IQ-TREE without -m (the file's models win)."""
    p = tmp_path / "part.nex"
    has_models = write_partition_nexus(
        [("L_RdRP_4", "L_RdRP_4", 1, 741), ("S_Nuc", "S_Nuc", 742, 941)],
        {"L_RdRP_4": "LG+G4", "S_Nuc": "WAG"}, p,
    )
    text = p.read_text()
    assert "charpartition repseq = LG+G4:L_RdRP_4, WAG:S_Nuc;" in text
    assert "MFP" not in text
    assert has_models is True


def test_write_partition_nexus_partial_pins_fall_back_to_modelfinder(tmp_path, caplog):
    """Some-but-not-all pinned → can't mix concrete models with per-partition
    ModelFinder in a charpartition, so the partial pins are dropped (charsets
    only, -m MFP) with a warning; returns False."""
    import logging
    p = tmp_path / "part.nex"
    with caplog.at_level(logging.WARNING):
        has_models = write_partition_nexus(
            [("L_RdRP_4", "L_RdRP_4", 1, 741), ("S_Nuc", "S_Nuc", 742, 941)],
            {"L_RdRP_4": "LG+G4"}, p,
        )
    text = p.read_text()
    assert "charpartition" not in text
    assert "LG+G4" not in text
    assert has_models is False
    assert any("ModelFinder" in r.message for r in caplog.records)


def test_read_msa_keys_on_short_id_first_token(tmp_path):
    p = tmp_path / "msa.fasta"
    p.write_text(">S0001 Foo virus|host\nMK\nLP\n>S0002 Bar\nMKLP\n")
    assert read_msa(p) == {"S0001": "MKLP", "S0002": "MKLP"}


# ---------------------------------------------------------------------------
# Mocks for the integration tests
# ---------------------------------------------------------------------------

def _stub_mafft(input_fasta: Path, output_fasta: Path, cfg, **kwargs):
    # Stand-in alignment: right-pad every record with '-' to the longest
    # body so the family MSA has equal-width rows, like real MAFFT.
    records: list[tuple[str, str]] = []
    header, buf = None, []
    for line in input_fasta.read_text().splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(buf)))
            header, buf = line, []
        else:
            buf.append(line.strip())
    if header is not None:
        records.append((header, "".join(buf)))
    width = max((len(b) for _, b in records), default=0)
    output_fasta.parent.mkdir(parents=True, exist_ok=True)
    with open(output_fasta, "w") as fh:
        for hdr, body in records:
            fh.write(hdr + "\n" + body + ("-" * (width - len(body))) + "\n")


def _stub_iqtree(msa_fasta, output_newick, cfg, is_protein,
                 summary_path=None, partition_file=None,
                 partition_linkage="proportional", partition_has_models=False):
    short_ids = [
        line[1:].split()[0]
        for line in msa_fasta.read_text().splitlines()
        if line.startswith(">")
    ]
    body = short_ids[0]
    for sid in short_ids[1:]:
        body = f"({body}:0.1,{sid}:0.1)"
    output_newick.parent.mkdir(parents=True, exist_ok=True)
    output_newick.write_text(body + ";\n")
    if summary_path is not None:
        summary_path.write_text("partitioned run\n")


# ---------------------------------------------------------------------------
# build_partitioned_phylogeny
# ---------------------------------------------------------------------------

def test_build_partitioned_happy_path_writes_supermatrix_and_nexus(tmp_path):
    reps = _three_reps()
    captured: dict = {}

    def _iq(*a, **kw):
        captured.update(kw)
        _stub_iqtree(*a, **kw)

    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_iq):
        files = build_partitioned_phylogeny(reps, _cfg(_TWO_FAMILIES), tmp_path, "test")

    assert files is not None
    names = {f.name for f in files}
    # Canonical outputs + the partition extras.
    assert {"test_msa.fasta", "test_tree.nwk", "test_tree.xml",
            "test_tree_id_map.tsv", "test_partition.nex"} <= names
    # One per-family MSA per family (label carries the segment prefix).
    assert "test_msa_M_Bunya_G2--Bunya_G1.fasta" in names
    assert "test_msa_S_Bunya_nucleocap.fasta" in names

    # IQ-TREE was invoked in partition mode with the requested linkage.
    assert captured["partition_file"].name == "test_partition.nex"
    assert captured["partition_linkage"] == "proportional"
    # No models pinned → charsets-only file, so run_iqtree is told there are
    # no in-file models (it then passes -m MFP for per-partition ModelFinder).
    assert captured["partition_has_models"] is False

    # NEXUS declares two charsets and NO charpartition (per-partition
    # ModelFinder happens via -m MFP on the CLI). MFP must never appear in
    # the file — IQ-TREE would read it as a model-file path and abort.
    nex = (tmp_path / "test_partition.nex").read_text()
    assert nex.count("charset ") == 2
    assert "charpartition" not in nex
    assert "MFP" not in nex

    # Supermatrix width = sum of the two family widths; every rep is a row.
    sup = read_msa(tmp_path / "test_msa.fasta")
    assert len(sup) == 3
    assert len({len(v) for v in sup.values()}) == 1  # all rows equal length

    # Temp per-family inputs are cleaned up.
    assert not list(tmp_path.glob("test_partin_*.fasta"))


def test_build_partitioned_returns_none_without_hmm_tokens(tmp_path):
    reps = _three_reps()
    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree):
        out = build_partitioned_phylogeny(reps, _cfg({}), tmp_path, "test")
    assert out is None


def test_build_partitioned_returns_none_with_single_family(tmp_path):
    reps = _three_reps()
    cfg = _cfg({"S": {"hmms": ["Bunya_nucleocap"]}})  # only one family
    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree):
        out = build_partitioned_phylogeny(reps, cfg, tmp_path, "test")
    assert out is None


def test_build_partitioned_returns_none_when_hmm_tier_inactive(tmp_path):
    # Families configured, but no hmm_hits anywhere and runtime inactive.
    reps = [
        _concat_rep(f"iso{i}", {
            "S": [_prot("S_N", "nuc", "M" * 100, [])],
            "M": [_prot("M_GP", "gp", "K" * 100, [])],
        })
        for i in range(3)
    ]
    cfg = _cfg(_TWO_FAMILIES)
    cfg["_hmm_runtime"] = {"active": False}
    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree):
        out = build_partitioned_phylogeny(reps, cfg, tmp_path, "test")
    assert out is None


# ---------------------------------------------------------------------------
# run_phylogeny dispatch
# ---------------------------------------------------------------------------

def test_run_phylogeny_dispatches_to_partition_for_protein_iqtree(tmp_path):
    reps = _three_reps()
    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree):
        files = run_phylogeny(reps, _cfg(_TWO_FAMILIES), tmp_path, "test")

    # The partition NEXUS is the tell that the partitioned path ran.
    assert (tmp_path / "test_partition.nex").exists()
    assert any(f.name == "test_partition.nex" for f in files)


def test_run_phylogeny_falls_back_to_concat_when_partition_disabled(tmp_path):
    reps = _three_reps()
    cfg = _cfg(_TWO_FAMILIES, enabled=False)
    # Concat path goes through pipeline.run_iqtree / run_mafft, not partition.
    with patch("repseq.phylo.pipeline.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.pipeline.run_iqtree", side_effect=_stub_iqtree):
        files = run_phylogeny(reps, cfg, tmp_path, "test")

    assert not (tmp_path / "test_partition.nex").exists()
    assert files  # concat-then-align still produced a tree


def test_build_partitioned_trims_per_family_and_retains_untrimmed(tmp_path):
    """phylo.trimal on → each family trimmed before concat; per-family +
    supermatrix untrimmed companions retained; charsets reflect trimmed widths."""
    reps = _three_reps()
    cfg = _cfg(_TWO_FAMILIES)
    cfg["phylo"]["trimal"] = {"enabled": True, "mode": "automated1"}

    def _trim_half(input_fasta, output_fasta, cfg, settings, *, label=""):
        # Drop the back half of every row (a deterministic stand-in for
        # column trimming), keeping equal width across the family.
        recs, hdr, buf = [], None, []
        for line in Path(input_fasta).read_text().splitlines():
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(buf)))
                hdr, buf = line, []
            else:
                buf.append(line.strip())
        if hdr is not None:
            recs.append((hdr, "".join(buf)))
        keep = max(1, (max((len(b) for _, b in recs), default=0)) // 2)
        with open(output_fasta, "w") as fh:
            for h, b in recs:
                fh.write(h + "\n" + b[:keep] + "\n")
        return True

    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree), \
         patch("repseq.phylo.partition.maybe_trim", side_effect=_trim_half):
        files = build_partitioned_phylogeny(reps, cfg, tmp_path, "test")

    names = {f.name for f in files}
    # Per-family + supermatrix untrimmed companions retained.
    assert "test_msa_untrimmed.fasta" in names
    assert "test_msa_S_Bunya_nucleocap_untrimmed.fasta" in names
    # Charsets reflect the TRIMMED widths: supermatrix width == sum of
    # trimmed family widths, and is shorter than the untrimmed supermatrix.
    trimmed = read_msa(tmp_path / "test_msa.fasta")
    untrimmed = read_msa(tmp_path / "test_msa_untrimmed.fasta")
    w_trim = len(next(iter(trimmed.values())))
    w_raw = len(next(iter(untrimmed.values())))
    assert w_trim < w_raw
    nex = (tmp_path / "test_partition.nex").read_text()
    last_end = int(nex.rsplit("-", 1)[1].split(";")[0])
    assert last_end == w_trim   # final charset end == trimmed supermatrix width
    # Provenance.
    assert "trim=" in (tmp_path / "test_tree.xml").read_text()


def test_build_partitioned_honors_mafft_use_auto_from_cfg(tmp_path):
    """Each per-family MAFFT call must honor ``phylo.mafft.use_auto`` from
    cfg, not hardcode True — otherwise a user-set ``use_auto: false`` (or
    the ``--fast`` flag, when partition is somehow re-enabled in YAML) would
    silently re-introduce ``--auto``."""
    reps = _three_reps()
    cfg = _cfg(_TWO_FAMILIES)
    cfg["phylo"]["mafft"] = {"extra_args": ["--retree", "1"], "use_auto": False}

    captured: list[dict] = []

    def _capture_mafft(in_fa, out_fa, cfg, **kwargs):
        captured.append(dict(kwargs))
        _stub_mafft(in_fa, out_fa, cfg, **kwargs)

    with patch("repseq.phylo.partition.run_mafft", side_effect=_capture_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree):
        build_partitioned_phylogeny(reps, cfg, tmp_path, "test")

    # One MAFFT call per declared marker family (two families in _TWO_FAMILIES).
    assert len(captured) == 2
    for kw in captured:
        assert kw.get("use_auto") is False
        assert kw.get("extra_args") == ["--retree", "1"]


def test_run_phylogeny_skips_partition_for_fasttree(tmp_path):
    reps = _three_reps()
    cfg = _cfg(_TWO_FAMILIES, tool="fasttree")

    def _stub_fasttree(msa_fasta, output_newick, cfg, is_protein):
        short_ids = [
            line[1:].split()[0]
            for line in msa_fasta.read_text().splitlines()
            if line.startswith(">")
        ]
        body = short_ids[0]
        for sid in short_ids[1:]:
            body = f"({body}:0.1,{sid}:0.1)"
        output_newick.write_text(body + ";\n")

    with patch("repseq.phylo.pipeline.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.pipeline.run_fasttree", side_effect=_stub_fasttree):
        run_phylogeny(reps, cfg, tmp_path, "test")

    # FastTree can't partition → concat path, no NEXUS.
    assert not (tmp_path / "test_partition.nex").exists()


def test_build_partitioned_honours_marker_length_bounds(tmp_path):
    """v0.76.0: a marker's ``length_aa`` holds in the supermatrix too, so each
    block carries exactly the CDS clustering used — here the in-range 200 aa
    nucleoprotein, not the longer 300 aa fusion beside it."""
    reps = _three_reps()
    s_seg = next(s for s in reps[0].concat_segments if s.segment == "S")
    s_seg.proteins = s_seg.proteins + [
        _prot("S_Nfused", "nucleoprotein", "M" * 300, [_hit("Bunya_nucleocap")]),
    ]
    markers = {
        "S": {"hmms": ["Bunya_nucleocap"], "length_aa": [150, 250]},
        "M": {"hmms": ["Bunya_G2--Bunya_G1"]},
    }
    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree):
        files = build_partitioned_phylogeny(reps, _cfg(markers), tmp_path, "test")
    assert files is not None
    s_msa = read_msa(tmp_path / "test_msa_S_Bunya_nucleocap.fasta")
    # Width = longest in-range body (202 aa); the 300 aa fusion never entered.
    assert {len(v) for v in s_msa.values()} == {202}


# ---------------------------------------------------------------------------
# Partial-gene records in the supermatrix
# ---------------------------------------------------------------------------

def _stub_add_fragments(backbone_msa, fragments_fasta, output_fasta, cfg, *,
                        keeplength=True):
    """Stand-in for `mafft --addfragments --keeplength`: the backbone rows
    unchanged, then each fragment padded / cut to the backbone's width."""
    backbone = read_msa(backbone_msa)
    width = len(next(iter(backbone.values())))
    with open(output_fasta, "w") as fh:
        for sid, row in backbone.items():
            fh.write(f">{sid}\n{row}\n")
        for sid, row in read_msa(fragments_fasta).items():
            fh.write(f">{sid}\n{row[:width].ljust(width, '-')}\n")


def test_supermatrix_registers_its_fragment_rows_for_the_conservation_sweep(tmp_path):
    """Each family alignment registers its fitted fragment rows, and the
    conservation sweep drops them. The supermatrix is written separately,
    by joining the families, so it must register its own rows — otherwise
    the genome alignment alone is scored WITH the mostly-gap fragment rows."""
    from repseq.phylo.conservation import write_msa_conservation_report

    reps = _three_reps()
    frag = _concat_rep("frag", {"S": _S_prot(60), "M": _M_prot(90)})
    frag.concat_segments[0].partial_record = True
    reps.append(frag)
    cfg = _cfg(_TWO_FAMILIES)

    with patch("repseq.phylo.partition.run_mafft", side_effect=_stub_mafft), \
         patch("repseq.phylo.partition.run_iqtree", side_effect=_stub_iqtree), \
         patch("repseq.phylo.pipeline.run_mafft_add_fragments",
               side_effect=_stub_add_fragments):
        files = build_partitioned_phylogeny(reps, cfg, tmp_path, "test")
    assert files is not None

    supermatrix = tmp_path / "test_msa.fasta"
    assert len(read_msa(supermatrix)) == 4                 # the leaf is there
    rows = cfg["_partial_runtime"]["msa_fragment_rows"]
    assert rows[str(supermatrix.resolve())] == ["S0004"]

    report = write_msa_conservation_report(tmp_path, "test", cfg=cfg)
    lines = [l.split("\t") for l in report.read_text().splitlines()]
    hdr = lines[0]
    n_seqs = {l[hdr.index("msa")]: l[hdr.index("n_seqs")] for l in lines[1:]}
    assert n_seqs["test_msa.fasta"] == "3"                 # ...but not scored
    assert set(n_seqs.values()) == {"3"}                   # same for every family
