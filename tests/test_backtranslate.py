"""Codon-aware back-translation for the 2M nucleotide tree.

These tests exist because the CDS nucleotides are DERIVED, not fetched: the
cached ``ncbi_proteins`` records hold only the amino-acid ``/translation``, so
:mod:`repseq.phylo.backtranslate` locates the coding sequence on the
representative's own genome by translating it in each frame. A silent error
there would not crash anything — it would place a wrong nucleotide tree next
to a right protein tree, which is the worst possible failure for a run whose
whole point is comparing them. So the round-trip property (the derived CDS
must translate back to the stored protein) is asserted directly, on every
frame and on the awkward real-world shapes.
"""
from __future__ import annotations

import pytest

from repseq.phylo.backtranslate import (
    CdsLocation,
    backtranslate_alignment,
    codon_position_partitions,
    derive_cds,
    extract_cds,
    reverse_complement,
    translate_frame,
)

# One unambiguous codon per residue, enough to build synthetic genomes.
_CODON = {
    "A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT",
    "H": "CAT", "I": "ATT", "K": "AAA", "L": "CTT", "M": "ATG", "N": "AAT",
    "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT", "T": "ACT", "V": "GTT",
    "W": "TGG", "Y": "TAT",
}

PROTEIN = (
    "MGAQVSTQKSGSHENQNVAAGGSTINYTTINYYKDSASNSASKQDFSQDPSKFTEPVKDIMIKT"
    "APALNSPNVEACGYSDRVAQLTVGNSTITTQEAANIIVSYAEWPEYCPDTDATAVDKPTRPDVS"
)


def _cds(protein: str) -> str:
    return "".join(_CODON[aa] for aa in protein)


def _genome(protein: str, utr5: str = "TTAAAACAGCC", utr3: str = "TAAGGTTTT") -> str:
    """A synthetic genome: 5'UTR + CDS + stop + 3'UTR."""
    return utr5 + _cds(protein) + "TAA" + utr3


class TestDeriveCds:
    @pytest.mark.parametrize("pad", ["", "A", "AC"])
    def test_finds_cds_in_every_reading_frame(self, pad):
        """The 5'UTR length sets the frame, so all three must work.

        Real enterovirus 5'UTRs are ~740 nt of arbitrary length; the measured
        frame distribution over 365 representatives was 129/125/111.
        """
        genome = pad + _genome(PROTEIN)
        loc = derive_cds(genome, PROTEIN)
        assert loc is not None
        assert loc.frame == len(pad + "TTAAAACAGCC") % 3
        assert loc.identity == 1.0
        assert loc.overhang == 0
        assert extract_cds(genome, loc) == _cds(PROTEIN)

    def test_round_trip_translates_back_to_the_protein(self):
        genome = _genome(PROTEIN)
        loc = derive_cds(genome, PROTEIN)
        assert translate_frame(extract_cds(genome, loc), 0) == PROTEIN

    def test_span_excludes_the_stop_codon(self):
        """GenBank's /translation has no terminal stop, so neither has the span."""
        genome = _genome(PROTEIN)
        loc = derive_cds(genome, PROTEIN)
        assert loc.length == 3 * len(PROTEIN)
        assert extract_cds(genome, loc)[-3:] != "TAA"

    def test_rejects_a_protein_that_is_not_encoded(self):
        genome = _genome(PROTEIN)
        other = "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGE" * 3
        assert derive_cds(genome, other) is None

    def test_trailing_stop_in_the_protein_is_tolerated(self):
        genome = _genome(PROTEIN)
        loc = derive_cds(genome, PROTEIN + "*")
        assert loc is not None
        assert loc.length == 3 * len(PROTEIN)


class TestAmbiguity:
    def test_an_n_in_the_genome_does_not_cost_the_record(self):
        """An ambiguous codon is missing information, not a wrong frame.

        One N would otherwise make the exact match fail and drop a record
        from the tree. 34 of 365 real representatives carry at least one.
        """
        genome = _genome(PROTEIN)
        at = genome.index(_cds(PROTEIN)) + 30          # inside codon 11
        broken = genome[:at] + "N" + genome[at + 1:]
        loc = derive_cds(broken, PROTEIN)
        assert loc is not None
        assert loc.identity == 1.0        # scored only on comparable positions
        assert loc.ambiguous == 1

    def test_mostly_ambiguous_window_is_refused(self):
        """A window that 'matches' only because it is unknown is not a match."""
        genome = _genome(PROTEIN)
        start = genome.index(_cds(PROTEIN))
        masked = (genome[:start]
                  + "N" * (3 * len(PROTEIN))
                  + genome[start + 3 * len(PROTEIN):])
        assert derive_cds(masked, PROTEIN) is None


class TestThreePrimePartialRecord:
    """A 3'-partial record whose last codon is incomplete in the submission.

    GenBank still lists that residue in the /translation, so the translated
    frame is one codon SHORTER than the protein it encodes. Regression test
    for KF128998.1: an exact match at frame 1 offset 248 needing nt 745-7216
    of a 7,215 nt record, which a strict bounds check rejected outright.
    """

    def _truncated(self, drop: int) -> str:
        genome = _genome(PROTEIN, utr3="")
        return genome[: len(genome) - 3 - drop]       # remove stop + `drop` nt

    @pytest.mark.parametrize("drop", [1, 2])
    def test_partial_final_codon_is_accepted_and_padded(self, drop):
        genome = self._truncated(drop)
        loc = derive_cds(genome, PROTEIN)
        assert loc is not None
        assert loc.identity == 1.0
        assert loc.overhang == 1
        cds = extract_cds(genome, loc)
        # Rectangular and in frame, with the shortfall as missing data.
        assert len(cds) == 3 * len(PROTEIN)
        assert cds.endswith("N" * drop)
        assert cds[: -drop] == _cds(PROTEIN)[: -drop]

    def test_a_longer_shortfall_is_still_refused(self):
        """Two missing residues means the record contradicts its own
        annotation, which is a data problem to report, not to pad over."""
        genome = self._truncated(5)       # > one codon short
        assert derive_cds(genome, PROTEIN, max_overhang_residues=1) is None

    def test_a_complete_candidate_is_preferred_over_a_padded_one(self):
        genome = _genome(PROTEIN)
        loc = derive_cds(genome, PROTEIN)
        assert loc.overhang == 0


class TestStrand:
    def test_reverse_strand_is_not_searched_by_default(self):
        """Picornavirus genomes are deposited in mRNA sense; searching the
        reverse strand by default would only invent spurious matches."""
        genome = reverse_complement(_genome(PROTEIN))
        assert derive_cds(genome, PROTEIN) is None

    def test_reverse_strand_is_found_when_asked_for(self):
        genome = reverse_complement(_genome(PROTEIN))
        loc = derive_cds(genome, PROTEIN, allow_reverse_complement=True)
        assert loc is not None and loc.reverse
        assert translate_frame(extract_cds(genome, loc), 0) == PROTEIN

    def test_reverse_complement_round_trips(self):
        seq = "ACGTRYKMSWBDHVN"
        assert reverse_complement(reverse_complement(seq)) == seq


class TestBacktranslateAlignment:
    def test_gaps_become_whole_codons(self):
        cds = _cds("MGAQ")
        assert backtranslate_alignment("M-GA-Q", cds) == (
            _CODON["M"] + "---" + _CODON["G"] + _CODON["A"] + "---"
            + _CODON["Q"]
        )

    def test_width_is_exactly_three_times_the_protein_alignment(self):
        cds = _cds(PROTEIN)
        row = PROTEIN[:40] + "-" * 17 + PROTEIN[40:]
        out = backtranslate_alignment(row, cds)
        assert len(out) == 3 * len(row)

    def test_every_gap_run_is_a_multiple_of_three(self):
        """Frame is preserved by construction — the reason 2M back-translates
        instead of aligning nucleotides with MAFFT."""
        import re

        out = backtranslate_alignment("MG--AQ---VS", _cds("MGAQVS"))
        gap_runs = [len(run) for run in re.findall(r"-+", out)]
        assert gap_runs == [6, 9]
        assert all(n % 3 == 0 for n in gap_runs)

    def test_too_few_codons_raises_rather_than_padding(self):
        with pytest.raises(ValueError, match="ran out of coding nucleotides"):
            backtranslate_alignment("MGAQVS", _cds("MGA"))

    def test_leftover_codons_raise(self):
        with pytest.raises(ValueError, match="disagree in length"):
            backtranslate_alignment("MGA", _cds("MGAQVS"))

    def test_dots_and_tildes_count_as_gaps(self):
        out = backtranslate_alignment("M.G~A", _cds("MGA"))
        assert out == _CODON["M"] + "---" + _CODON["G"] + "---" + _CODON["A"]


class TestCodonPartitions:
    def test_three_charsets_with_a_stride_of_three(self):
        block, _ = codon_position_partitions(9)
        assert "charset codon_pos1 = 1-9\\3;" in block
        assert "charset codon_pos2 = 2-9\\3;" in block
        assert "charset codon_pos3 = 3-9\\3;" in block

    def test_unpinned_file_has_no_charpartition_at_all(self):
        """IQ-TREE's charpartition syntax is MODEL:charset and needs a
        concrete model for every partition. A selection strategy like MFP
        there makes it open a FILE of that name and abort, so per-position
        ModelFinder must be a charsets-only file run with `-m MFP`."""
        block, pins = codon_position_partitions(300)
        assert pins is False
        assert "charpartition" not in block
        for token in ("MFP", "GTR", "JTT", "WAG", "LG", "AUTO"):
            assert token not in block

    def test_all_three_pinned_emits_a_charpartition(self):
        block, pins = codon_position_partitions(
            300, {"pos1": "GTR+G", "pos2": "GTR+G", "pos3": "GTR+G"}
        )
        assert pins is True
        line = [l for l in block.splitlines() if "charpartition" in l][0]
        assert "GTR+G:codon_pos1" in line
        assert "GTR+G:codon_pos3" in line

    def test_partial_pin_is_dropped_not_mixed(self):
        """A charpartition cannot mix pinned models with ModelFinder."""
        block, pins = codon_position_partitions(300, {"pos1": "GTR+G"})
        assert pins is False
        assert "charpartition" not in block
        assert "GTR+G" not in block

    def test_refuses_an_alignment_shorter_than_one_codon(self):
        with pytest.raises(ValueError):
            codon_position_partitions(2)
