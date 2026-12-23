"""FASTA parsing and header detection."""
from __future__ import annotations

import pytest

from pathlib import Path

from repseq.io.fasta import (
    detect_seq_type,
    parse_header,
    read_fasta,
    write_fasta,
)
from repseq.models import SequenceSource, SequenceType


# ---------------------------------------------------------------------------
# detect_seq_type
# ---------------------------------------------------------------------------

def test_detect_seq_type_protein():
    # contains E/F/L/Q — characters that never appear in DNA
    assert detect_seq_type("MEEPQSDPSVEPPLSQETFSDLW") == SequenceType.PROTEIN


def test_detect_seq_type_nucleotide():
    assert detect_seq_type("ATCGATCGATCGATCGATCGATCG") == SequenceType.NUCLEOTIDE


def test_detect_seq_type_empty():
    assert detect_seq_type("") == SequenceType.UNKNOWN


def test_detect_seq_type_protein_using_only_iupac_overlap_letters():
    # Regression: a protein whose residues happen to be only letters that
    # are ALSO IUPAC nucleotide-ambiguity codes (no E/F/I/L/P/Q) must not
    # be misclassified as nucleotide. Detection keys on strict A/C/G/T/U
    # content, not the ambiguity codes.
    # "KWMHRSNDVKWMHRSNDV" — all amino acids, all also IUPAC codes.
    assert detect_seq_type("KWMHRSNDVKWMHRSNDVKWMHRSNDV") == SequenceType.PROTEIN


def test_detect_seq_type_genome_opening_with_an_n_run_is_nucleotide():
    # A genome whose first bases are a sequencing gap. Judged on its first
    # 200 characters it read as protein, and a protein's ambiguity is counted
    # over X/B/Z/J only — so the record passed qc.ambiguous_threshold
    # whatever its N content.
    seq = "N" * 300 + "ACGT" * 2000
    assert detect_seq_type(seq) == SequenceType.NUCLEOTIDE


def test_detect_seq_type_mostly_n_genome_is_still_nucleotide():
    # How much N a record may carry is the ambiguity filter's call; the
    # type must not flip with it.
    assert detect_seq_type("ACGT" * 100 + "N" * 4000) == SequenceType.NUCLEOTIDE
    assert detect_seq_type("N" * 500) == SequenceType.NUCLEOTIDE


def test_detect_seq_type_protein_residue_beyond_the_first_200_is_decisive():
    # A low-complexity N-terminus spelled in letters that double as bases
    # (Gly/Ala/Thr/Cys) must not make a protein read as nucleotide.
    assert detect_seq_type("GATC" * 60 + "MEEPQSDPSVEPPLSQETF") == SequenceType.PROTEIN


def test_n_led_genome_reports_its_true_ambiguous_fraction(tmp_path):
    # The end-to-end consequence: read_fasta must hand QC a record whose
    # ambiguous_fraction counts the N's.
    fa = tmp_path / "g.fasta"
    fa.write_text(">AB000001.1 test genome\n" + "N" * 300 + "ACGT" * 425 + "\n")
    (seq,) = list(read_fasta(fa))
    assert seq.seq_type == SequenceType.NUCLEOTIDE
    assert abs(seq.ambiguous_fraction - 300 / 2000) < 1e-9


def test_detect_seq_type_nucleotide_with_some_ambiguity():
    # A real nucleotide sequence stays nucleotide despite a scattered N
    # (1 ambiguous of 21 => 95% strict bases, above the 90% threshold).
    assert detect_seq_type("ATCGATCGATCGATCGATCGN") == SequenceType.NUCLEOTIDE


# ---------------------------------------------------------------------------
# parse_header
# ---------------------------------------------------------------------------

def test_parse_header_uniprot_swissprot():
    h = "sp|P04637|P53_HUMAN Cellular tumor antigen p53 OS=Homo sapiens OX=9606 GN=TP53 PE=1 SV=4"
    fields = parse_header(h)
    assert fields["source"] == SequenceSource.UNIPROT
    assert fields["accession"] == "P04637"
    assert fields["organism"] == "Homo sapiens"
    assert fields["taxid"] == 9606
    assert fields["is_reviewed"] is True


def test_parse_header_uniprot_trembl_not_reviewed():
    h = "tr|A0A123|HYP_FAKE Hypothetical protein OS=Foo bar OX=999"
    fields = parse_header(h)
    assert fields["source"] == SequenceSource.UNIPROT
    assert fields["is_reviewed"] is False


def test_parse_header_ncbi_with_organism():
    h = "NP_000537.3 cellular tumor antigen p53 [Homo sapiens]"
    fields = parse_header(h)
    assert fields["source"] == SequenceSource.NCBI_VIRUS or fields["source"] == SequenceSource.NCBI
    # RefSeq is detected regardless of which sub-parser ran
    assert fields["is_refseq"] is True
    assert fields["accession"] == "NP_000537.3"


def test_parse_header_ncbi_refseq_flag():
    h = "NC_026438.1 Influenza A virus segment 1"
    fields = parse_header(h)
    assert fields["is_refseq"] is True


def test_parse_header_ncbi_non_refseq():
    h = "MW626064.1 Influenza A virus polymerase"
    fields = parse_header(h)
    assert fields.get("is_refseq", False) is False


def test_parse_header_unknown_fallback():
    h = "weirdformat_no_match"
    fields = parse_header(h)
    assert fields["source"] == SequenceSource.UNKNOWN
    assert fields["accession"] == "weirdformat_no_match"


# ---------------------------------------------------------------------------
# read_fasta / write_fasta
# ---------------------------------------------------------------------------

FASTA_SAMPLE = """\
>sp|P12345|TEST_HUMAN Test protein OS=Homo sapiens OX=9606
MEEPQSDPSVEPPLSQETFSDLWKLLPEN
NPSL
>NC_026438.1 Influenza A virus segment 1
ATGAAGACTATCATTGCTTTGAGCTACATTTTCTGTCTGGCTCT
"""


def test_read_fasta_roundtrip(tmp_path: Path):
    p = tmp_path / "in.fasta"
    p.write_text(FASTA_SAMPLE)
    seqs = list(read_fasta(p))
    assert len(seqs) == 2

    # First: UniProt SwissProt
    s1 = seqs[0]
    assert s1.source == SequenceSource.UNIPROT
    assert s1.accession == "P12345"
    assert s1.is_reviewed is True
    assert s1.seq_type == SequenceType.PROTEIN
    # multi-line sequence joined
    assert s1.sequence == "MEEPQSDPSVEPPLSQETFSDLWKLLPENNPSL"

    # Second: RefSeq NCBI
    s2 = seqs[1]
    assert s2.is_refseq is True
    assert s2.accession == "NC_026438.1"
    assert s2.seq_type == SequenceType.NUCLEOTIDE


def test_read_fasta_source_override(tmp_path: Path):
    p = tmp_path / "in.fasta"
    p.write_text(FASTA_SAMPLE)
    seqs = list(read_fasta(p, source_override=SequenceSource.NCBI_VIRUS))
    for s in seqs:
        assert s.source == SequenceSource.NCBI_VIRUS


def test_read_fasta_strips_alignment_gaps(tmp_path: Path):
    # repseq expects unaligned input; gap ('-', '.') and stop ('*')
    # characters must be stripped on read so they cannot corrupt k-mers
    # or break MMseqs2.
    p = tmp_path / "aligned.fasta"
    p.write_text(">seq1 aligned\nACGT--ACGT..ACGT\n>seq2 prot\nMEEP*QSDP-SV\n")
    seqs = list(read_fasta(p))
    assert seqs[0].sequence == "ACGTACGTACGT"
    assert seqs[1].sequence == "MEEPQSDPSV"


def test_write_fasta_then_read_back(tmp_path: Path, make_seq):
    s = make_seq("X1", "ACGTACGTACGT" * 10, header="X1 some description")
    out = tmp_path / "out.fa"
    write_fasta([s], out, line_width=20)

    # Lines should wrap to width=20
    body_lines = [ln for ln in out.read_text().splitlines() if not ln.startswith(">")]
    assert all(len(ln) <= 20 for ln in body_lines)

    # Re-reading should produce a single sequence with the original content
    [back] = list(read_fasta(out))
    assert back.sequence == s.sequence


@pytest.mark.parametrize("header, accession, source", [
    # An accession glued to its description by a pipe is read on its own:
    # left whole, NCBI was asked for "NC_078003.1|Northway".
    ("NC_078003.1|Northway virus segment L", "NC_078003.1", SequenceSource.NCBI_VIRUS),
    ("MW626064.1|Influenza A virus", "MW626064.1", SequenceSource.NCBI),
    ("NC_078003.1|", "NC_078003.1", SequenceSource.NCBI_VIRUS),
    # Not database accessions: a user's own piped ids must stay distinct.
    ("SAMPLE1|a", "SAMPLE1|a", SequenceSource.UNKNOWN),
    ("SAMPLE1|b", "SAMPLE1|b", SequenceSource.UNKNOWN),
    ("gi|123|gb|MW626064.1| foo", "gi|123|gb|MW626064.1|", SequenceSource.UNKNOWN),
])
def test_parse_header_accession_glued_by_a_pipe(header, accession, source):
    fields = parse_header(header)
    assert fields["accession"] == accession
    assert fields["source"] == source
    assert "|" not in fields["description"] or source == SequenceSource.UNKNOWN


def test_piped_accession_shared_by_two_records_keeps_the_whole_id(tmp_path, capsys):
    """Reading ACC|text as ACC must never give two records one id: the text
    after the pipe is then what tells them apart (pieces of one genome, or a
    user's own ids that merely look like an accession)."""
    fa = tmp_path / "x.fasta"
    fa.write_text(
        ">MN908947.3|S\nACGTACGTAC\n"
        ">MN908947.3|N\nACGTACGTAA\n"
        ">ID00012|a\nACGTACGTCC\n"
        ">ID00012|b\nACGTACGTGG\n"
        ">NC_078003.1|Northway virus segment L\nACGTACGTTT\n"
    )
    seqs = list(read_fasta(fa))
    ids = [s.id for s in seqs]
    assert len(set(ids)) == 5
    assert ids[:4] == ["MN908947.3|S", "MN908947.3|N", "ID00012|a", "ID00012|b"]
    # The one that collides with nothing is still read as its accession.
    assert ids[4] == "NC_078003.1" and seqs[4].accession == "NC_078003.1"
    err = capsys.readouterr().err
    assert "MN908947.3" in err and "ID00012" in err and "NC_078003.1" not in err


def test_piped_accession_colliding_with_a_plain_header_keeps_the_whole_id(tmp_path):
    fa = tmp_path / "x.fasta"
    fa.write_text(">MW626064.1 full record\nACGTACGT\n>MW626064.1|frag\nACGTAC\n")
    assert [s.id for s in read_fasta(fa)] == ["MW626064.1", "MW626064.1|frag"]
