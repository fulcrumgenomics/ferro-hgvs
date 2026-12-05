"""Issue #2317: ``indel_length`` / ``is_frameshift`` on ``c.``/``n.``/``r.`` ranges.

The span used to be ``end.base - start.base + 1``, which counts a position 0
that HGVS does not have (``c.-1_1``), drops intronic offsets
(``c.100+5_100+7``) and mixes ``*N`` numbering with CDS numbering
(``c.4398_*2``). The Rust table lives in ``src/python_helpers.rs``; this pins
the binding, which calls the same functions.
"""

from __future__ import annotations

import json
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


@pytest.fixture
def intronic_projector(tmp_path: Path) -> ferro_hgvs.VariantProjector:
    return make_intronic_projector(tmp_path)


def make_intronic_projector(
    tmp_path: Path, *, incomplete: bool = False
) -> ferro_hgvs.VariantProjector:
    """Two-exon plus-strand transcript: exon 1 is c.1-c.10 (g.1000-1009), a
    990-base intron follows, and exon 2 is c.11-c.20 (g.2000-2009)."""
    exon1 = "ATGCGCAAAG"
    exon2 = "GGTAACCCGG"
    fixture = {
        "transcripts": [
            {
                "id": "NM_INTR.1",
                "gene_symbol": "INTRGENE",
                "strand": "+",
                "sequence": exon1 + exon2,
                "cds_start": 1,
                "cds_end": 18,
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
