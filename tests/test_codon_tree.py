"""Tests for the codon-aware nucleotide tree (``repseq/phylo/codon_tree.py``).

The primitives (frame search, back-translation, partition text) are tested in
``tests/test_backtranslate.py``. This file covers the driver: which
representatives reach the tree, what the audit table says about the ones that
don't, how the alignment is assembled, and the guard rails that stop a
frame-broken alignment from reaching IQ-TREE.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from repseq.models import Sequence
from repseq.phylo import codon_tree as codon_tree_module
from repseq.phylo.codon_tree import (
    CodonTreeError,
    _describe_trimal_noise,
    _read_fasta,
    _say,
    _write_fasta,
    build_codon_alignment,
    derive_all_cds,
    write_cds_audit,
)


def _cfg(**codon):
    base = {
        "enabled": True,
        "partition": "codon_position",
        "models": {},
        "min_aa_identity": 1.0,
        "allow_reverse_complement": False,
    }
    base.update(codon)
    return {"phylo": {"codon_tree": base, "trimal": {"enabled": False}}}


def _seq(sid, nt, aa):
    s = Sequence(id=sid, header=f"{sid} test record", sequence=nt)
    s.protein_sequence = aa
    return s


# A short in-frame CDS with a 5' leader, so frame/offset discovery is real
# work rather than frame 0 offset 0.
LEADER = "ACGT"
CDS_A = "ATGGCATCAGGTTTACCAAAGCATTGGGAACGCTAA"   # MASGLPKHWER*
CDS_B = "ATGGCATCCGGTCTGCCGAAACACTGGGAGCGTTAA"   # same protein, synonymous
CDS_C = "ATGGCATCAGGTTTACCAAAGCATTGGGAATGCTAA"   # ...WEC*  (one aa differs)
# One residue longer, so an alignment against A/B yields a real gap column
# rather than a truncated row.
CDS_D = "ATGGCATCAGGTTTACCAAAGCATTGGGAAATTCGCTAA"  # MASGLPKHWEIR*
AA_A = "MASGLPKHWER"
AA_C = "MASGLPKHWEC"
AA_D = "MASGLPKHWEIR"


class TestDeriveAllCds:
    def test_locates_every_representative(self):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("b", LEADER + CDS_B, AA_A),
        ]
        located, failed = derive_all_cds(reps, _cfg())
        assert set(located) == {"a", "b"}
        assert failed == {}
        # The leader must not be swallowed into the CDS.
        assert located["a"].start == len(LEADER)
        assert located["a"].length == len(CDS_A) - 3  # stop codon excluded

    def test_representative_without_a_marker_protein_is_reported_not_raised(self):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("b", LEADER + CDS_B, ""),
        ]
        located, failed = derive_all_cds(reps, _cfg())
        assert set(located) == {"a"}
        assert "b" in failed and "marker protein" in failed["b"]

    def test_representative_without_a_genome_is_reported(self):
        reps = [_seq("a", "", AA_A)]
        located, failed = derive_all_cds(reps, _cfg())
        assert located == {}
        assert "nucleotide sequence" in failed["a"]

    def test_translation_that_no_frame_explains_is_reported(self):
        # Protein belongs to a different gene entirely.
        reps = [_seq("a", LEADER + CDS_A, "MKVLWQQTTRP")]
        located, failed = derive_all_cds(reps, _cfg())
        assert located == {}
        assert "no reading frame explains" in failed["a"]

    def test_min_aa_identity_below_one_admits_a_near_match(self):
        """A relaxed threshold is what lets a frameshift-annotated record in.

        Worth testing both ways round: at 1.0 the mismatch is surfaced in the
        audit instead of averaged into the tree, which is the default the
        config argues for.
        """
        reps = [_seq("a", LEADER + CDS_A, AA_C)]  # 10/11 identical

        located, failed = derive_all_cds(reps, _cfg(min_aa_identity=1.0))
        assert located == {} and "a" in failed

        located, failed = derive_all_cds(reps, _cfg(min_aa_identity=0.9))
        assert "a" in located and failed == {}
        assert located["a"].identity == pytest.approx(10 / 11)


class TestAudit:
    def test_audit_has_one_row_per_representative_including_failures(self, tmp_path):
        reps = [
            _seq("ok1", LEADER + CDS_A, AA_A),
            _seq("bad", LEADER + CDS_A, "MKVLWQQTTRP"),
        ]
        located, failed = derive_all_cds(reps, _cfg())
        path = tmp_path / "audit.tsv"
        write_cds_audit(path, reps, located, failed)

        lines = path.read_text().strip().split("\n")
        header = lines[0].split("\t")
        assert lines[0].startswith("id\tstatus\tframe\t")
        assert len(lines) == 3  # header + both reps

        rows = {ln.split("\t")[0]: dict(zip(header, ln.split("\t")))
                for ln in lines[1:]}
        assert rows["ok1"]["status"] == "ok"
        assert rows["ok1"]["frame"] == str(located["ok1"].frame)
        assert rows["ok1"]["aa_identity"].startswith("1.0")
        assert rows["bad"]["status"] == "excluded"
        assert "no reading frame" in rows["bad"]["note"]

    def test_every_row_has_the_same_column_count_as_the_header(self, tmp_path):
        """A ragged audit silently misaligns in a spreadsheet."""
        reps = [
            _seq("ok1", LEADER + CDS_A, AA_A),
            _seq("bad", "", AA_A),
        ]
        located, failed = derive_all_cds(reps, _cfg())
        path = tmp_path / "audit.tsv"
        write_cds_audit(path, reps, located, failed)

        lines = path.read_text().strip().split("\n")
        widths = {len(ln.split("\t")) for ln in lines}
        assert len(widths) == 1, f"ragged audit table: {widths}"


class TestBuildCodonAlignment:
    def _three_reps(self):
        # "c" carries a one-residue insertion, so the alignment below has a
        # genuine gap column. Every row's UNGAPPED residues still equal its
        # full protein, which is what an untrimmed MSA guarantees and what
        # back-translation relies on.
        return [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("b", LEADER + CDS_B, AA_A),
            _seq("c", LEADER + CDS_D, AA_D),
        ]

    def _aa_msa(self, tmp_path, reps, id_map):
        """A gapped protein alignment over the short ids, as _build_tree writes."""
        rows = {}
        longest = max(
            len(r.protein_sequence or "") for r in reps
            if r.protein_sequence
        )
        for short, rid in id_map.items():
            aa = next(r for r in reps if r.id == rid).protein_sequence or ""
            # Gap INSERTED before the last residue, never substituted for one.
            pad = longest - len(aa)
            rows[short] = (aa[:-1] + "-" * pad + aa[-1:]) if pad else aa
        path = tmp_path / "aa_msa.fasta"
        _write_fasta(rows, path)
        return path

    def test_round_trip_produces_a_frame_correct_codon_alignment(self, tmp_path):
        reps = self._three_reps()
        id_map = {"S0001": "a", "S0002": "b", "S0003": "c"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, _ = derive_all_cds(reps, _cfg())

        codon_msa, part, has_models, n_nt, method, _cm = build_codon_alignment(
            aa_msa, reps, id_map, located, tmp_path, "pfx", _cfg(),
        )
        rows = _read_fasta(codon_msa)
        assert set(rows) == {"S0001", "S0002", "S0003"}
        assert n_nt % 3 == 0
        assert {len(v) for v in rows.values()} == {n_nt}
        # The string is user-facing (phyloXML description, `_summary.md`), so
        # it must name the path AND what it means for comparability.
        assert "python back-translation" in method
        assert "trimming off" in method
        assert "columns still match" in method
        # One inserted residue must become a 3-nt gap, never a 1-nt one.
        assert "---" in rows["S0001"]
        assert rows["S0001"].count("-") == 3
        assert "-" not in rows["S0003"]          # the longest row is ungapped
        # A real codon must survive untouched, and the synonymous differences
        # between A and B must be preserved (they are the whole point).
        assert rows["S0002"].startswith("ATGGCATCC")
        assert rows["S0001"].startswith("ATGGCATCA")

    def test_representatives_without_a_cds_are_dropped_from_the_alignment(
        self, tmp_path,
    ):
        reps = self._three_reps() + [_seq("d", LEADER + CDS_A, "MKVLWQQTTRP")]
        id_map = {"S0001": "a", "S0002": "b", "S0003": "c", "S0004": "d"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, failed = derive_all_cds(reps, _cfg())
        assert "d" in failed

        codon_msa, *_ = build_codon_alignment(
            aa_msa, reps, id_map, located, tmp_path, "pfx", _cfg(),
        )
        assert set(_read_fasta(codon_msa)) == {"S0001", "S0002", "S0003"}

    def test_fewer_than_three_usable_representatives_raises(self, tmp_path):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("b", LEADER + CDS_B, AA_A),
        ]
        id_map = {"S0001": "a", "S0002": "b"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, _ = derive_all_cds(reps, _cfg())
        with pytest.raises(CodonTreeError, match="at least 3"):
            build_codon_alignment(
                aa_msa, reps, id_map, located, tmp_path, "pfx", _cfg(),
            )

    def test_partition_file_is_written_and_has_three_charsets(self, tmp_path):
        reps = self._three_reps()
        id_map = {"S0001": "a", "S0002": "b", "S0003": "c"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, _ = derive_all_cds(reps, _cfg())

        _, part, has_models, n_nt, _, _ = build_codon_alignment(
            aa_msa, reps, id_map, located, tmp_path, "pfx", _cfg(),
        )
        assert part is not None and part.exists()
        text = part.read_text()
        assert text.count("charset") == 3
        assert f"1-{n_nt}\\3" in text
        # No pinned models -> no charpartition, so IQ-TREE runs ModelFinder.
        assert has_models is False
        assert "charpartition" not in text

    def test_partition_none_writes_no_partition_file(self, tmp_path):
        reps = self._three_reps()
        id_map = {"S0001": "a", "S0002": "b", "S0003": "c"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, _ = derive_all_cds(reps, _cfg())

        _, part, has_models, _, _, _ = build_codon_alignment(
            aa_msa, reps, id_map, located, tmp_path, "pfx",
            _cfg(partition="none"),
        )
        assert part is None and has_models is False

    def test_empty_protein_alignment_raises(self, tmp_path):
        empty = tmp_path / "empty.fasta"
        empty.write_text("")
        with pytest.raises(CodonTreeError, match="empty"):
            build_codon_alignment(
                empty, self._three_reps(), {}, {}, tmp_path, "pfx", _cfg(),
            )

    def test_intermediate_alignment_is_not_named_like_an_msa(self, tmp_path):
        """The conservation sweep globs ``*_msa*.fasta``. If the rows fed to
        back-translation were named that way, the report would carry a row
        near-duplicating the whole-genome protein alignment's."""
        reps = self._three_reps()
        id_map = {"S0001": "a", "S0002": "b", "S0003": "c"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, _ = derive_all_cds(reps, _cfg())
        build_codon_alignment(
            aa_msa, reps, id_map, located, tmp_path, "pfx", _cfg(),
        )
        src = tmp_path / "pfx_codon_source_protein.fasta"
        assert src.exists()
        assert set(_read_fasta(src)) == {"S0001", "S0002", "S0003"}
        # The codon alignment itself SHOULD be scored, so it keeps the name.
        assert (tmp_path / "pfx_codon_msa.fasta").exists()
        stray = [p.name for p in tmp_path.glob("*_msa*.fasta")
                 if p.name not in ("pfx_codon_msa.fasta", "aa_msa.fasta")]
        assert not stray, f"unexpected files match the MSA glob: {stray}"

    def test_cds_fasta_is_written_for_review(self, tmp_path):
        reps = self._three_reps()
        id_map = {"S0001": "a", "S0002": "b", "S0003": "c"}
        aa_msa = self._aa_msa(tmp_path, reps, id_map)
        located, _ = derive_all_cds(reps, _cfg())
        build_codon_alignment(
            aa_msa, reps, id_map, located, tmp_path, "pfx", _cfg(),
        )
        cds = _read_fasta(tmp_path / "pfx_cds_nt.fasta")
        assert set(cds) == {"S0001", "S0002", "S0003"}
        # Unaligned: no gaps, and a multiple of 3.
        for name, nt in cds.items():
            assert "-" not in nt
            assert len(nt) % 3 == 0, name


class TestFastaHelpers:
    def test_round_trip(self, tmp_path):
        rows = {"x": "ACGTACGT", "y": "TTTT"}
        p = tmp_path / "f.fasta"
        _write_fasta(rows, p)
        assert _read_fasta(p) == rows

    def test_reader_keys_on_the_first_token_only(self, tmp_path):
        p = tmp_path / "f.fasta"
        p.write_text(">S0001 some description here\nACGT\n")
        assert _read_fasta(p) == {"S0001": "ACGT"}

    def test_reader_joins_wrapped_lines(self, tmp_path):
        p = tmp_path / "f.fasta"
        p.write_text(">a\nACG\nTAC\nGT\n")
        assert _read_fasta(p) == {"a": "ACGTACGT"}


class TestTrimalStderrReporting:
    """trimAl calls a benign unscorable symbol an "Error" and exits 0.

    The real 770-rep enterovirus panel hit exactly this: one Glx (Z) residue
    in the whole alignment, seven lines of ``Error: the symbol 'Z' ...``, a
    zero exit status and a correct, column-matched codon alignment. The log
    read as a failure. These tests pin the distinction down.
    """

    _NOISE = (
        "Error: the symbol 'Z' accesing the matrix is not defined in "
        "this object"
    )

    def test_known_ambiguity_noise_is_explained(self):
        text = _describe_trimal_noise(f"{self._NOISE}\n{self._NOISE}")
        assert text, "the benign ambiguity complaint should be recognised"
        # It must say the alignment was still written, or the explanation
        # does not actually defuse the word "Error".
        assert "still wrote" in text
        assert "2 time(s)" in text, "the count should be reported"

    def test_both_trimal_spellings_match(self):
        # trimAl ships the typo "accesing"; a future release may fix it.
        for verb in ("accesing", "accessing"):
            msg = (
                f"Error: the symbol 'B' {verb} the matrix is not defined "
                f"in this object"
            )
            assert _describe_trimal_noise(msg), verb

    def test_unrecognised_stderr_is_not_classified(self):
        # Anything we do not understand must fall through to being shown
        # verbatim: the point is to classify known noise, never to filter.
        mixed = f"{self._NOISE}\nError: could not open the input file"
        assert _describe_trimal_noise(mixed) == ""
        assert _describe_trimal_noise("Segmentation fault") == ""

    def test_empty_stderr_is_not_classified(self):
        assert _describe_trimal_noise("") == ""
        assert _describe_trimal_noise("   \n  ") == ""


class TestProgressGoesToStderr:
    """The stage's informative lines must actually reach the user.

    ``repseq`` installs no logging handler, so Python's last-resort handler
    drops anything below WARNING. Routing progress through ``logging.info``
    made the line naming the back-translation method — the line that says
    whether this tree is column-matched to the protein tree — invisible on
    every real run, while the benign trimAl warning was all a user saw.
    """

    def test_say_writes_to_stderr(self, capsys):
        _say("[codon] 770 leaves, 5442 nt (1814 codons), trimal -backtrans")
        captured = capsys.readouterr()
        assert captured.err.strip() == (
            "[codon] 770 leaves, 5442 nt (1814 codons), trimal -backtrans"
        )
        assert captured.out == "", "progress must not pollute stdout"

    def test_module_keeps_no_user_facing_logger_calls(self):
        # A regression guard: a logger.info/warning added here would be
        # swallowed or mis-levelled again.
        src = Path(codon_tree_module.__file__).read_text()
        for bad in ("logger.info(", "logger.warning(", "logger.error("):
            assert bad not in src, (
                f"{bad} in codon_tree.py is invisible or mis-levelled at the "
                f"default log level — use _say() for user-facing lines"
            )


# --------------------------------------------------------------------------
# the driver: which leaf each alignment row becomes
# --------------------------------------------------------------------------

class TestDriverKeepsRowsWithTheirRepresentatives:
    """--phylo numbers its alignment rows S0001… over the FULL representative
    list. The codon tree holds a subset (no locatable CDS, a partial record),
    and must keep each surviving row attached to the representative it was
    written for. Renumbering the subset attaches every row after a dropped
    one to its neighbour: a tree with the right shape and the wrong names."""

    def _run(self, tmp_path, monkeypatch, reps, *, extra_cfg=None):
        from repseq.phylo import pipeline as pl

        cfg = _cfg()
        cfg["clustering"] = {"alphabet_for_clustering": "protein"}
        cfg.update(extra_cfg or {})
        id_map = {f"S{i:04d}": r.id for i, r in enumerate(reps, 1)}
        pl._write_id_map(id_map, tmp_path / "pfx_tree_id_map.tsv")
        _write_fasta(
            {s: next(r for r in reps if r.id == rid).protein_sequence
             for s, rid in id_map.items()},
            tmp_path / "pfx_msa.fasta",
        )
        seen = {}

        def fake_build_tree(representatives, bodies, **kw):
            seen["reps"] = [r.id for r in representatives]
            seen["id_map"] = dict(kw["id_map"])
            seen["rows"] = _read_fasta(kw["pre_aligned_msa"])
            return []

        monkeypatch.setattr(pl, "_build_tree", fake_build_tree)
        codon_tree_module.run_codon_phylogeny(reps, cfg, tmp_path, "pfx")
        return seen

    def test_a_dropped_middle_row_does_not_shift_the_names(
        self, tmp_path, monkeypatch,
    ):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("b", LEADER + CDS_A, "MKVLWQQTTRP"),   # no frame explains it
            _seq("c", LEADER + CDS_B, AA_A),
            _seq("d", LEADER + CDS_C, AA_C),
        ]
        seen = self._run(tmp_path, monkeypatch, reps)
        assert seen["reps"] == ["a", "c", "d"]
        assert seen["id_map"] == {"S0001": "a", "S0003": "c", "S0004": "d"}
        # And the row under each short id is that representative's own CDS.
        assert seen["rows"]["S0003"].startswith("ATGGCATCC")     # CDS_B
        assert seen["rows"]["S0004"].endswith("TGC")             # CDS_C

    def test_a_partial_record_does_not_shift_the_names(
        self, tmp_path, monkeypatch,
    ):
        frag = _seq("p", LEADER + CDS_A, AA_A)
        frag.partial_record = True
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            frag,
            _seq("c", LEADER + CDS_B, AA_A),
            _seq("d", LEADER + CDS_C, AA_C),
        ]
        seen = self._run(tmp_path, monkeypatch, reps)
        assert seen["reps"] == ["a", "c", "d"]
        assert seen["id_map"] == {"S0001": "a", "S0003": "c", "S0004": "d"}
        assert seen["rows"]["S0003"].startswith("ATGGCATCC")

    def test_a_supermatrix_run_is_declined_in_plain_words(
        self, tmp_path, monkeypatch,
    ):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("c", LEADER + CDS_B, AA_A),
            _seq("d", LEADER + CDS_C, AA_C),
        ]
        (tmp_path / "pfx_partition.nex").write_text("#nexus\n")
        with pytest.raises(CodonTreeError) as exc:
            self._run(tmp_path, monkeypatch, reps)
        assert "supermatrix" in str(exc.value)
        assert "phylo.partition.enabled: false" in str(exc.value)

    def test_a_nucleotide_run_is_declined_in_plain_words(
        self, tmp_path, monkeypatch,
    ):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("c", LEADER + CDS_B, AA_A),
            _seq("d", LEADER + CDS_C, AA_C),
        ]
        with pytest.raises(CodonTreeError) as exc:
            self._run(
                tmp_path, monkeypatch, reps,
                extra_cfg={"clustering": {
                    "alphabet_for_clustering": "nucleotide"}},
            )
        assert "nucleotide" in str(exc.value)

    def test_pinned_fasttree_records_that_no_partition_was_fitted(
        self, tmp_path, monkeypatch,
    ):
        reps = [
            _seq("a", LEADER + CDS_A, AA_A),
            _seq("c", LEADER + CDS_B, AA_A),
            _seq("d", LEADER + CDS_C, AA_C),
        ]
        from repseq.phylo import pipeline as pl

        cfg = _cfg()
        cfg["clustering"] = {"alphabet_for_clustering": "protein"}
        cfg["phylo"]["tool"] = "fasttree"
        id_map = {f"S{i:04d}": r.id for i, r in enumerate(reps, 1)}
        pl._write_id_map(id_map, tmp_path / "pfx_tree_id_map.tsv")
        _write_fasta({s: AA_A if rid != "d" else AA_C
                      for s, rid in id_map.items()},
                     tmp_path / "pfx_msa.fasta")
        monkeypatch.setattr(pl, "_build_tree", lambda *a, **k: [])
        codon_tree_module.run_codon_phylogeny(reps, cfg, tmp_path, "pfx")
        assert cfg["_codon_runtime"]["partition"] == "none"
        assert not (tmp_path / "pfx_codon_partitions.nex").exists()


def test_build_tree_refuses_a_pre_aligned_msa_without_its_id_map(tmp_path):
    """The guard behind the tests above: numbering afresh is never right for
    an alignment that already carries short ids."""
    from repseq.phylo.pipeline import PhyloError, _build_tree

    msa = tmp_path / "x.fasta"
    _write_fasta({"S0001": "ATG", "S0002": "ATG", "S0003": "ATG"}, msa)
    reps = [_seq(i, "ATG", "M") for i in "abc"]
    with pytest.raises(PhyloError, match="id map"):
        _build_tree(
            reps, {}, is_protein=False, cfg={}, out_dir=tmp_path,
            file_prefix="x", xml_name_prefix="x", pre_aligned_msa=msa,
        )


def test_complementary_strand_marker_is_named_with_the_setting_to_use():
    """Not searched by default; the audit must say so and name the switch,
    rather than report a record 'no reading frame explains'."""
    comp = str.maketrans("ACGT", "TGCA")
    rc = (LEADER + CDS_A).translate(comp)[::-1]
    reps = [_seq("a", rc, AA_A)]
    located, failed = derive_all_cds(reps, _cfg())
    assert located == {}
    assert "COMPLEMENTARY strand" in failed["a"]
    assert "phylo.codon_tree.allow_reverse_complement: true" in failed["a"]
    located, failed = derive_all_cds(
        reps, _cfg(allow_reverse_complement=True))
    assert "a" in located and failed == {}
