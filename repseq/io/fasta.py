"""FASTA parsing with header field extraction for UniProt, NCBI, and NCBI Virus."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Iterator, Optional

from ..models import Sequence, SequenceSource, SequenceType


# ---------------------------------------------------------------------------
# Sequence type detection
# ---------------------------------------------------------------------------

# Strict A/C/G/T/U only — deliberately NOT the IUPAC ambiguity codes
# (N/R/Y/W/S/K/M/B/D/H/V), since those letters are also amino acids and
# counting them as "nucleotide" makes proteins look like DNA.
_STRICT_NT_CHARS = set("ACGTU")
_PROTEIN_ONLY_CHARS = set("EFILPQZ")


def detect_seq_type(sequence: str) -> SequenceType:
    """Classify a sequence as nucleotide or protein from its WHOLE length.

    Judged on the full sequence, with ``N`` left out of the base count. Both
    matter: sequencing gaps are written as runs of N, and a genome often
    OPENS with one. Looking only at the first 200 characters (as this did
    until v0.81.1) typed such a genome as protein — and a "protein" has its
    ambiguity counted over X/B/Z/J only, so the record sailed through
    ``qc.ambiguous_threshold`` whatever its N content (221 herpesvirus
    genomes with 2-47 % N on the 2026-11 Orthoherpesviridae input).
    """
    if not sequence:
        return SequenceType.UNKNOWN
    seq = sequence.upper()
    # An unambiguous protein-only residue (E/F/I/L/P/Q/Z) is decisive.
    if not _PROTEIN_ONLY_CHARS.isdisjoint(seq):
        return SequenceType.PROTEIN
    # Otherwise classify by strict A/C/G/T/U content among the non-N
    # characters: a real nucleotide sequence is >=90% strict bases even with
    # scattered IUPAC codes; a protein spelled only in letters that double as
    # IUPAC codes (K/W/M/H/R/S/D/V...) is not. N is set aside because it says
    # "unknown base", not "not a base" — how much of it a record may carry is
    # the ambiguity filter's decision, not this function's.
    called = len(seq) - seq.count("N")
    if called == 0:
        # Nothing but N: unusable either way, and only the nucleotide
        # reading lets the ambiguity filter remove it (fraction 1.0).
        return SequenceType.NUCLEOTIDE
    strict_nt = sum(seq.count(c) for c in _STRICT_NT_CHARS)
    if strict_nt / called >= 0.90:
        return SequenceType.NUCLEOTIDE
    return SequenceType.PROTEIN


# ---------------------------------------------------------------------------
# Header parsers
# ---------------------------------------------------------------------------

# UniProt: >sp|P12345|PROT_HUMAN Description OS=Homo sapiens OX=9606 GN=gene PE=1 SV=1
_UNIPROT_RE = re.compile(
    r"^(?P<db>sp|tr)\|(?P<accession>[A-Z0-9]+)\|(?P<entry>\S+)"
    r"\s+(?P<description>.*?)"
    r"(?:\s+OS=(?P<organism>[^=]+?)(?=\s+\w+=|$))?"
    r"(?:\s+OX=(?P<taxid>\d+))?"
    r"(?:\s+GN=(?P<gene>[^=]+?)(?=\s+\w+=|$))?"
    r"(?:\s+PE=\d+)?(?:\s+SV=\d+)?$"
)

# NCBI standard: >accession.version description [organism]
_NCBI_RE = re.compile(
    r"^(?P<accession>[A-Z_]+[\d_]+(?:\.\d+)?)\s+(?P<description>.*?)"
    r"(?:\s+\[(?P<organism>[^\]]+)\])?$"
)

# NCBI Virus: >accession.version strain [host] [organism] [country] [collection_date] ...
# Example: >MW626064.1 Influenza A virus (A/duck/Philippines/14-0056/2014(H5N1)) segment 6
_NCBI_VIRUS_RE = re.compile(
    r"^(?P<accession>[A-Z_]+[\d_]+(?:\.\d+)?)\s+(?P<description>.*)"
)

# Influenza strain nomenclature: A/host/location/number/year(subtype)
_INFLUENZA_STRAIN_RE = re.compile(
    r"\((?P<strain>[AB]/[^/()]+/[^()]+)\)"
    r"|(?P<strain2>[AB]/[^/\s(]+/[^/\s(]+/[^/\s(]+/[^/\s(]+)"
)

# Collection date in header: [YYYY] or [YYYY-MM] or [YYYY-MM-DD]
_DATE_RE = re.compile(r"\[(\d{4}(?:-\d{2}(?:-\d{2})?)?)\]")

# Country in header: [country_name]
_COUNTRY_RE = re.compile(r"\[([A-Z][a-zA-Z\s]+(?::[A-Za-z\s]+)?)\]")

# Host in header
_HOST_RE = re.compile(r"\[(?:host=)?([^\]]+)\]", re.IGNORECASE)

# Segment in header
_SEGMENT_RE = re.compile(r"\bsegment\s+(\d+|\w+)\b", re.IGNORECASE)

# RefSeq accession prefixes
_REFSEQ_PREFIXES = (
    "NC_", "NM_", "NR_", "NP_", "XM_", "XR_", "XP_", "NG_", "NT_", "NW_", "NZ_",
)


# A database accession glued to more text by a pipe, with no space between:
# ">NC_078003.1|Northway virus segment L". Deliberately narrow — only the
# INSDC nucleotide / protein, WGS and RefSeq shapes — so a user's own
# "SAMPLE1|a" / "SAMPLE1|b" ids are left alone. The shape alone cannot
# protect ids that happen to LOOK like an accession ("ID00012|a" /
# "ID00012|b"), nor one record cut into pieces ("MN908947.3|S" /
# "MN908947.3|N"): read_fasta therefore checks each file first and keeps the
# whole token wherever reading the accession alone would give two records
# the same id (see _colliding_piped_accessions).
_PIPED_ACCESSION_RE = re.compile(
    r"^(?P<accession>(?:[A-Z]{1,2}\d{5,6}|[A-Z]{2}\d{8}|[A-Z]{3}\d{5,7}"
    r"|[A-Z]{4,6}\d{8,10}|[A-Z]{2}_\d{6,9})(?:\.\d+)?)\|(?P<rest>.*)$"
)


def _is_refseq(accession: Optional[str]) -> bool:
    if not accession:
        return False
    return any(accession.startswith(p) for p in _REFSEQ_PREFIXES)


def _parse_uniprot_header(header: str) -> dict:
    m = _UNIPROT_RE.match(header)
    if not m:
        return {}
    db = m.group("db")
    return {
        "accession": m.group("accession"),
        "description": (m.group("description") or "").strip(),
        "organism": (m.group("organism") or "").strip() or None,
        "taxid": int(m.group("taxid")) if m.group("taxid") else None,
        "is_reviewed": db == "sp",
        "source": SequenceSource.UNIPROT,
    }


def _parse_ncbi_virus_header(header: str) -> dict:
    """Parse NCBI Virus FASTA headers, extracting all embedded metadata."""
    m = _NCBI_VIRUS_RE.match(header)
    if not m:
        return {}

    accession = m.group("accession")
    description = m.group("description")

    result: dict = {
        "accession": accession,
        "description": description,
        "is_refseq": _is_refseq(accession),
        "source": SequenceSource.NCBI_VIRUS,
    }

    # Organism: last [...] block that looks like a species name
    brackets = re.findall(r"\[([^\]]+)\]", description)
    for b in reversed(brackets):
        if re.match(r"[A-Z][a-z]", b) and len(b.split()) >= 2:
            result["organism"] = b
            break

    # Strain from influenza-style nomenclature
    sm = _INFLUENZA_STRAIN_RE.search(description)
    if sm:
        result["strain"] = sm.group("strain") or sm.group("strain2")

    # Collection date
    dm = _DATE_RE.search(description)
    if dm:
        result["collection_date"] = dm.group(1)

    # Segment
    segm = _SEGMENT_RE.search(description)
    if segm:
        result["segment"] = segm.group(1)

    # Country — look for [Country] or [Country: Region] not already captured
    remaining = description
    for b in brackets:
        if b == result.get("organism"):
            continue
        if re.match(r"[A-Z][a-zA-Z\s]+(?::[A-Za-z\s]+)?$", b):
            if not re.match(r"\d{4}", b):
                result.setdefault("country", b)
                break

    # Host — look for [host] bracket early in the description
    host_candidates = [b for b in brackets if b not in (result.get("organism"), result.get("country"))]
    if host_candidates:
        result.setdefault("host", host_candidates[0])

    return result


def _parse_ncbi_header(header: str) -> dict:
    m = _NCBI_RE.match(header)
    if not m:
        return {}
    accession = m.group("accession")
    return {
        "accession": accession,
        "description": (m.group("description") or "").strip(),
        "organism": (m.group("organism") or "").strip() or None,
        "is_refseq": _is_refseq(accession),
        "source": SequenceSource.NCBI,
    }


def _colliding_piped_accessions(path: Path) -> set[str]:
    """Accessions that reading ``ACC|text`` as ``ACC`` would give to MORE
    than one record of this file.

    One cheap pass over the header lines. A collision means the text after
    the pipe is what tells the records apart, so it must stay in the id.
    """
    counts: dict[str, int] = {}
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            token = (line[1:].split() or [""])[0]
            m = _PIPED_ACCESSION_RE.match(token)
            key = m.group("accession") if m else token
            counts[key] = counts.get(key, 0) + 1
    return {k for k, n in counts.items() if n > 1}


def parse_header(header: str, keep_piped: Optional[set[str]] = None) -> dict:
    """Auto-detect header format and return extracted fields.

    ``keep_piped`` lists accessions whose ``ACC|text`` headers must NOT be
    read as ``ACC`` (see :func:`_colliding_piped_accessions`).
    """
    h = header.lstrip(">").strip()

    # UniProt
    if h.startswith("sp|") or h.startswith("tr|"):
        result = _parse_uniprot_header(h)
        if result:
            return result

    # "ACC|text": read the accession on its own. Left whole, "ACC|text"
    # became the record's accession, and NCBI answered a lookup of it with
    # nothing — or with an unrelated record (a hantavirus segment came back
    # as zebrafish). The header itself is kept verbatim by the caller.
    piped = _PIPED_ACCESSION_RE.match(h)
    if piped and keep_piped and piped.group("accession") in keep_piped:
        piped = None
    if piped:
        # (the trailing space keeps a bare "ACC|" recognisable below)
        h = f"{piped.group('accession')} {piped.group('rest').strip()}"

    # NCBI Virus — detect by presence of virus-like bracket patterns or accession pattern
    accession_match = re.match(r"^([A-Z_]+[\d_]+(?:\.\d+)?)\s", h)
    if accession_match:
        acc = accession_match.group(1)
        if _is_refseq(acc) or re.search(r"\[[^\]]+\].*\[[^\]]+\]", h):
            result = _parse_ncbi_virus_header(h)
            if result:
                return result
        result = _parse_ncbi_header(h)
        if result:
            return result

    # Fallback: use full header as description
    return {
        "accession": h.split()[0] if h.split() else None,
        "description": h,
        "source": SequenceSource.UNKNOWN,
    }


# ---------------------------------------------------------------------------
# FASTA reader
# ---------------------------------------------------------------------------

def read_fasta(
    path: str | Path,
    source_override: Optional[SequenceSource] = None,
) -> Iterator[Sequence]:
    """Yield Sequence objects from a FASTA file.

    Args:
        path: Path to the FASTA file.
        source_override: If set, force this source on every sequence instead
                         of auto-detecting from the header.
    """
    path = Path(path)
    current_header: Optional[str] = None
    current_lines: list[str] = []
    keep_piped = _colliding_piped_accessions(path)
    if keep_piped:
        import sys
        shown = sorted(keep_piped)
        print(
            f"[load] {path.name}: {len(shown)} accession(s) head more than "
            f"one record as ACCESSION|text ({', '.join(shown[:5])}"
            f"{' …' if len(shown) > 5 else ''}). Those records keep their "
            f"whole header id so they stay distinct; database lookups need "
            f"a plain accession, so they are treated as records without "
            f"one. If they are different records, give each its own "
            f"accession; if they are pieces of one record, supply the "
            f"whole record.",
            file=sys.stderr,
        )

    def _emit(header: str, lines: list[str]) -> Sequence:
        # Strip whitespace and alignment characters: '-'/'.' gaps and '*'
        # stop markers. repseq expects unaligned sequences; stripping gaps
        # from an alignment recovers the original residues, and leaving
        # them in would corrupt k-mers and break MMseqs2.
        seq_str = "".join(lines).upper()
        for ch in (" ", "\r", "-", ".", "*"):
            seq_str = seq_str.replace(ch, "")
        fields = parse_header(header, keep_piped)
        seq_type = detect_seq_type(seq_str)
        seq = Sequence(
            id=fields.get("accession") or header.split()[0].lstrip(">"),
            header=header.lstrip(">").strip(),
            sequence=seq_str,
            seq_type=seq_type,
            source=source_override if source_override is not None else fields.get("source", SequenceSource.UNKNOWN),
            accession=fields.get("accession"),
            organism=fields.get("organism"),
            description=fields.get("description"),
            strain=fields.get("strain"),
            host=fields.get("host"),
            collection_date=fields.get("collection_date"),
            country=fields.get("country"),
            segment=fields.get("segment"),
            is_refseq=fields.get("is_refseq", False),
            is_reviewed=fields.get("is_reviewed", False),
        )
        if fields.get("taxid"):
            from ..models import TaxonomyInfo
            seq.taxonomy = TaxonomyInfo(taxid=fields["taxid"])
        return seq

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if current_header is not None:
                    yield _emit(current_header, current_lines)
                current_header = line[1:].strip()
                current_lines = []
            else:
                current_lines.append(line.strip())

    if current_header is not None:
        yield _emit(current_header, current_lines)


_HEADER_BREAK_RE = re.compile(r"[\r\n]+")


def _safe_fasta_header(header: str) -> str:
    """Collapse embedded line breaks in a FASTA header to a single space.

    A header carrying ``\\n`` or ``\\r`` (e.g. from poorly cleaned input
    or a metadata field that was joined verbatim into a description)
    would otherwise split a single record into two when written, or
    leak the post-break fragment into the sequence body when read back.
    """
    return _HEADER_BREAK_RE.sub(" ", header)


def write_fasta(sequences: list[Sequence], path: str | Path, line_width: int = 70) -> None:
    """Write a list of Sequence objects to a FASTA file."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as fh:
        for seq in sequences:
            fh.write(f">{_safe_fasta_header(seq.header)}\n")
            for i in range(0, len(seq.sequence), line_width):
                fh.write(seq.sequence[i : i + line_width] + "\n")
