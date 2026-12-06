"""Issue #2317: ``indel_length`` / ``is_frameshift`` on ``c.``/``n.``/``r.`` ranges.

The span used to be ``end.base - start.base + 1``, which counts a position 0
that HGVS does not have (``c.-1_1``), drops intronic offsets
(``c.100+5_100+7``) and mixes ``*N`` numbering with CDS numbering
(``c.4398_*2``). The Rust table lives in ``src/python_helpers.rs``; this pins
the binding, which calls the same functions.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

import ferro_hgvs


@pytest.mark.parametrize(
    ("hgvs", "length", "frameshift"),
    [
        ("NM_000088.3:c.1_2del", -2, True),
        ("NM_000088.3:c.-1_1del", -2, True),
        ("NM_000088.3:c.-2_1del", -3, False),
        ("NM_000088.3:c.-1_1dup", 2, True),
        ("NM_000088.3:c.100+5_100+7del", -3, False),
        ("NM_000088.3:c.101-2_101del", -3, False),
        ("NR_046018.2:n.-1_1del", -2, True),
        ("NM_000088.3:r.100+5_100+6del", -2, True),
        ("NM_000088.3:c.100+1_101-1del", None, False),
        ("NM_000088.3:c.4398_*2del", None, False),
        ("NM_000088.3:c.-2_*2del", None, False),
        ("NM_000088.3:c.101-1_102del", None, False),
        ("NM_000088.3:c.100+5_100+?del", None, False),
        ("NM_000088.3:c.100+5_100+3del", None, False),
        ("NM_000088.3:c.*1+1_*1+3del", -3, False),
    ],
)
def test_indel_length_and_frameshift(hgvs: str, length: int | None, frameshift: bool) -> None:
    v = ferro_hgvs.parse(hgvs)
    assert v.indel_length == length
    assert v.is_frameshift() is frameshift
    # `to_dict` omits the key when the length is unknown.
    assert v.to_dict().get("indel_length") == length


@pytest.mark.skipif(sys.maxsize < 2**63 - 1, reason="requires 64-bit inserted counts")
@pytest.mark.parametrize(
    ("count", "length"),
    [
        (2**63 + 1, 2**63 - 2),
        (2**63 + 2, 2**63 - 1),
        (2**63 + 3, None),
    ],
)
def test_counted_lengths_keep_representable_net(count: int, length: int | None) -> None:
    variant = ferro_hgvs.parse(f"NM_000088.3:c.100+5_100+7delins{count}")
    assert variant.indel_length == length
    assert variant.to_dict().get("indel_length") == length
    assert variant.is_frameshift() is (length is not None and length != 0 and length % 3 != 0)
    insertion = ferro_hgvs.parse(f"NM_000088.3:c.100_101ins{count}")
    assert insertion.indel_length is None


@pytest.mark.parametrize("axis", ["g", "m", "o"])
@pytest.mark.parametrize(
    ("start", "end", "length"),
    [
        (2**63 - 2, 2**63 + 1, -4),
        (2**63 + 9, 2**63 + 11, -3),
        (2**64 - 4, 2**64 - 1, -4),
        (1, 2**63 - 1, -(2**63 - 1)),
        (1, 2**63, None),
        (1, 2**64 - 1, None),
    ],
)
def test_extreme_genomic_indel_length(axis: str, start: int, end: int, length: int | None) -> None:
    variant = ferro_hgvs.parse(f"NC_000001.11:{axis}.{start}_{end}del")
    assert variant.indel_length == length
    assert variant.to_dict().get("indel_length") == length
    assert variant.is_frameshift() is (length is not None and length % 3 != 0)


def make_transcript_only_projector(
    root: Path, strand: str, exon_coordinates: list[tuple[int, int, int, int]]
) -> ferro_hgvs.VariantProjector:
    """A six-base CDS with no genomic sequence, retaining its exon placement."""
    fixture = {
        "transcripts": [
            {
                "id": "NM_SPAN.1",
                "strand": strand,
                "sequence": "ATGTAA",
                "cds_start": 1,
                "cds_end": 6,
                "chromosome": "chr1",
                "exons": [
                    {
                        "number": number,
                        "start": tx_start,
                        "end": tx_end,
                        "genomic_start": g_start,
                        "genomic_end": g_end,
                    }
                    for number, (tx_start, tx_end, g_start, g_end) in enumerate(
                        exon_coordinates, start=1
                    )
                ],
            }
        ]
    }
    path = root / "transcript-only.json"
    path.write_text(json.dumps(fixture))
    return ferro_hgvs.VariantProjector(reference_json=str(path))


@pytest.mark.parametrize(("offset", "frameshift"), [(2000, False), (3, True), (4, False)])
def test_bare_minus_offset_declines_underflow(
    tmp_path: Path, offset: int, frameshift: bool
) -> None:
    projector = make_transcript_only_projector(tmp_path, "-", [(1, 6, 1000, 1005)])
    result = projector.project(f"NM_SPAN.1:c.4_5+{offset}del", transcript="NM_SPAN.1")
    assert result.g_name is None
    assert result.p_name is None
    assert result.is_frameshift is frameshift


@pytest.mark.parametrize("second_exon_start", [2**63 + 2, 2**64 - 4])
def test_bare_genomic_span_declines_unrepresentable_length(
    tmp_path: Path, second_exon_start: int
) -> None:
    projector = make_transcript_only_projector(
        tmp_path, "+", [(1, 3, 1, 3), (4, 6, second_exon_start, second_exon_start + 2)]
    )
    result = projector.project("NM_SPAN.1:c.2_4-1del", transcript="NM_SPAN.1")
    assert result.g_name is None
    assert result.p_name is None
    assert result.is_frameshift is False


@pytest.fixture
def intronic_projector(tmp_path: Path) -> ferro_hgvs.VariantProjector:
    return make_intronic_projector(tmp_path)


def make_intronic_projector(
    tmp_path: Path, *, incomplete: bool = False, coding: bool = True
) -> ferro_hgvs.VariantProjector:
    """Two exons at g.1000-1009 and g.2000-2009, with optional CDS metadata."""
    exon1 = "ATGCGCAAAG"
    exon2 = "GGTAACCCGG"
    fixture = {
        "transcripts": [
            {
                "id": "NM_INTR.1",
                "gene_symbol": "INTRGENE",
                "strand": "+",
                "sequence": exon1 + exon2,
                "cds_start": 1 if coding else None,
                "cds_end": 18 if coding else None,
                "cds_start_incomplete": incomplete,
                "exons": [
                    {
                        "number": 1,
                        "start": 1,
                        "end": 10,
                        "genomic_start": 1000,
                        "genomic_end": 1009,
                    },
                    {
                        "number": 2,
                        "start": 11,
                        "end": 20,
                        "genomic_start": 2000,
                        "genomic_end": 2009,
                    },
                ],
                "chromosome": "chr1",
                "genomic_start": 1000,
                "genomic_end": 2009,
            }
        ],
        "genomic_sequences": {
            "chr1": "N" * 999 + exon1 + "N" * 990 + exon2 + "N" * 100,
        },
    }
    path = tmp_path / "transcripts.json"
    path.write_text(json.dumps(fixture))
    return ferro_hgvs.VariantProjector(reference_json=str(path))


@pytest.mark.parametrize("allele", ["n.8_10+3del", "n.[8_10+3del;11-2_11del]"])
def test_noncoding_opaque_allele_has_no_protein(tmp_path: Path, allele: str) -> None:
    projector = make_intronic_projector(tmp_path, coding=False)
    result = projector.project(f"NM_INTR.1:{allele}", transcript="NM_INTR.1")
    assert result.n_name is not None
    assert result.c_name is None
    assert result.p_name is None
    assert result.is_frameshift is False


@pytest.mark.parametrize(
    ("genomic", "coding", "c_length", "frameshift"),
    [
        # Intronic: the c. length counts the offsets.
        ("NC_000001.11:g.1015_1016del", "c.10+6_10+7del", -2, True),
        ("NC_000001.11:g.1015_1017del", "c.10+6_10+8del", -3, False),
        ("NC_000001.11:g.1015_1019del", "c.10+6_10+10del", -5, True),
        # Exon boundary: the c. length needs the exon structure, so the flag
        # reads the length of the projection's own g. form.
        ("NC_000001.11:g.1008_1012del", "c.9_10+3del", None, True),
        ("NC_000001.11:g.1007_1012del", "c.8_10+3del", None, False),
    ],
)
def test_projection_deletion_frameshift_without_protein(
    intronic_projector: ferro_hgvs.VariantProjector,
    genomic: str,
    coding: str,
    c_length: int | None,
    frameshift: bool,
) -> None:
    # No protein is predicted for these, so `is_frameshift` falls back to the
    # net nucleotide length: the c. form's where it is known, the g. form's
    # where the c. span needs the exon structure. It is a nucleotide count,
    # not a splicing or reading-frame prediction: a 2-base deep-intronic
    # deletion reads True because 2 is not a multiple of 3, and nothing more.
    result = intronic_projector.project(genomic, transcript="NM_INTR.1")
    assert result.c_name is not None
    assert result.c_name.endswith(coding)
    assert result.p_name is None
    assert result.is_frameshift is frameshift
    # The library length of the c. form is unchanged by the fallback: it
    # stays None for the boundary spans.
    assert ferro_hgvs.parse("NM_INTR.1:" + coding).indel_length == c_length


@pytest.mark.parametrize(
    ("member", "frameshift"),
    [
        ("9_10+3del", True),
        ("8_10+3del", False),
        ("10_10+1del", True),
        ("10_10+2del", False),
        ("11-2_11del", False),
        ("16_*1del", True),
    ],
)
def test_cis_allele_with_boundary_member_is_protein_unknown(
    intronic_projector: ferro_hgvs.VariantProjector, member: str, frameshift: bool
) -> None:
    # An exon-boundary or CDS-to-3'UTR member predicts no protein of its own,
    # so the allele's protein is unknown (p.?) rather than absent. The flag is
    # the OR of the members' own flags, each read from the member's c. length
    # or, where that needs the exon structure, from its g. length.
    result = intronic_projector.project(f"NM_INTR.1:c.[4_6del;{member}]", transcript="NM_INTR.1")
    assert result.p_name is not None
    assert result.p_name.endswith("p.?")
    assert result.is_frameshift is frameshift


@pytest.mark.parametrize(
    "allele",
    ["c.[8_10+3del;11-2_11del]", "c.[9_10+1del;16_*1del]"],
)
def test_cis_allele_with_no_member_protein_is_protein_unknown(
    intronic_projector: ferro_hgvs.VariantProjector, allele: str
) -> None:
    # No member predicts a protein, so the p.? takes the transcript's own
    # protein accession instead of the allele having no protein. It names the
    # same protein as a sibling allele whose accession comes from a member.
    result = intronic_projector.project(f"NM_INTR.1:{allele}", transcript="NM_INTR.1")
    sibling = intronic_projector.project("NM_INTR.1:c.[4_6del;9_10+3del]", transcript="NM_INTR.1")
    assert sibling.p_name is not None and sibling.p_name.endswith(":p.?")
    assert result.p_name == sibling.p_name


@pytest.mark.parametrize(
    "coding",
    [
        "c.8_10+3del",
        "c.11-2_11del",
        "c.[8_10+3del;11-2_11del]",
        "c.[9_10+1del;16_*1del]",
        "c.[4_6del;9_10+3del]",
    ],
)
def test_incomplete_cds_start_suppresses_cis_unknown_protein(tmp_path: Path, coding: str) -> None:
    projector = make_intronic_projector(tmp_path, incomplete=True)
    result = projector.project(f"NM_INTR.1:{coding}", transcript="NM_INTR.1")
    assert result.c_name is None
    assert result.p_name is None


def make_multi_build_projector(root: Path, primary_incomplete: bool) -> ferro_hgvs.VariantProjector:
    """Generated manifest with opposite CDS completeness flags on the two builds."""
    exon1, exon2 = "ATGCGCAAAG", "GGTAACCCNN"
    genome = "N" * 999 + exon1 + "N" * 990 + exon2 + "N" * 100
    for filename, records in [
        ("tx.fna", {"NM_INTR.1": exon1 + exon2}),
        ("genome.fna", {"NC_000001.10": genome, "NC_000001.11": genome}),
    ]:
        content = ""
        index = ""
        for name, sequence in records.items():
            content += f">{name}\n"
            offset = len(content.encode("ascii"))
            content += sequence + "\n"
            index += f"{name}\t{len(sequence)}\t{offset}\t{len(sequence)}\t{len(sequence) + 1}\n"
        (root / filename).write_bytes(content.encode("ascii"))
        (root / (filename + ".fai")).write_text(index)
    builds = {
        build: {
            "contig": contig,
            "strand": "+",
            "exons": [[999, 1009, 1, 1, 10, "M10"], [1999, 2009, 2, 11, 20, "M10"]],
            "tag": "cds_start_NF" if incomplete else "",
        }
        for build, contig, incomplete in [
            ("GRCh37", "NC_000001.10", not primary_incomplete),
            ("GRCh38", "NC_000001.11", primary_incomplete),
        ]
    }
    (root / "cdot.json").write_text(
        json.dumps(
            {
                "transcripts": {
                    "NM_INTR.1": {
                        "gene_name": "INTRGENE",
                        "protein": "NP_INTR.1",
                        "start_codon": 0,
                        "stop_codon": 18,
                        "genome_builds": builds,
                    }
                }
            }
        )
    )
    manifest = root / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "prepared_at": "2026-12-05T00:00:00Z",
                "transcript_fastas": ["tx.fna"],
                "genome_fasta": "genome.fna",
                "cdot_json": "cdot.json",
                "transcript_count": 1,
                "available_prefixes": ["NM_"],
            }
        )
    )
    return ferro_hgvs.VariantProjector.from_manifest(str(manifest), assembly="GRCh37")


@pytest.mark.parametrize("line_ending", ["\n", "\r\n"])
def test_multi_build_fasta_offsets_are_platform_independent(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, line_ending: str
) -> None:
    write_text = Path.write_text

    def platform_write_text(
        path: Path,
        data: str,
        encoding: str | None = None,
        errors: str | None = None,
        newline: str | None = None,
    ) -> int:
        return write_text(
            path,
            data,
            encoding=encoding,
            errors=errors,
            newline=line_ending if newline is None else newline,
        )

    # Exercise Windows text-mode translation even when this test runs on Unix.
    monkeypatch.setattr(Path, "write_text", platform_write_text)
    projector = make_multi_build_projector(tmp_path, primary_incomplete=False)
    for filename, names in [
        ("tx.fna", {"NM_INTR.1"}),
        ("genome.fna", {"NC_000001.10", "NC_000001.11"}),
    ]:
        data = (tmp_path / filename).read_bytes()
        assert b"\r" not in data
        rows = (tmp_path / (filename + ".fai")).read_text(encoding="ascii").splitlines()
        assert {row.split("\t")[0] for row in rows} == names
        for row in rows:
            name, length, offset, line_bases, line_width = row.split("\t")
            size, start = int(length), int(offset)
            header = f">{name}\n".encode("ascii")
            assert data[start - len(header) : start] == header
            sequence = data[start : start + size]
            assert len(sequence) == size and b"\n" not in sequence
            assert data[start + size : start + size + 1] == b"\n"
            assert int(line_bases) == size
            assert int(line_width) == size + 1
    result = projector.project("NC_000001.11:g.[1003_1005del;1008_1012del]", transcript="NM_INTR.1")
    assert result.p_name == "NP_INTR.1:p.?"


@pytest.mark.parametrize("primary_incomplete", [False, True])
def test_incomplete_flags_follow_projection_build(tmp_path: Path, primary_incomplete: bool) -> None:
    projector = make_multi_build_projector(tmp_path, primary_incomplete)
    for contig, incomplete in [
        ("NC_000001.10", not primary_incomplete),
        ("NC_000001.11", primary_incomplete),
    ]:
        single = projector.project(f"{contig}:g.1003_1005del", transcript="NM_INTR.1")
        assert (single.p_name is None) is incomplete
        for input_hgvs in [
            f"{contig}:g.[1003_1005del;1008_1012del]",
            f"{contig}(NM_INTR.1):c.[4_6del;9_10+3del]",
        ]:
            result = projector.project(input_hgvs, transcript="NM_INTR.1")
            assert result.p_name == (None if incomplete else "NP_INTR.1:p.?")
    bare = projector.project("NM_INTR.1:c.[4_6del;9_10+3del]", transcript="NM_INTR.1")
    assert bare.p_name == (None if primary_incomplete else "NP_INTR.1:p.?")


def test_cis_allele_with_opaque_member_that_has_protein_keeps_bracket(
    intronic_projector: ferro_hgvs.VariantProjector,
) -> None:
    # The CDS is 18 bases, so c.17 sits in the codon the classifier treats as
    # the terminal stop: the member is opaque to the combined build, but it
    # predicts its own protein, so the allele keeps the per-member form.
    result = intronic_projector.project("NM_INTR.1:c.[4C>G;17C>A]", transcript="NM_INTR.1")
    assert result.p_name is not None
    assert result.p_name.endswith("p.[(Arg2Gly);(Pro6His)]")
    assert result.is_frameshift is False
