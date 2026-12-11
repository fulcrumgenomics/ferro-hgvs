"""Manifest-free PAR-Y projection and versionless provider fallback regressions."""

import json
from pathlib import Path

import pytest

import ferro_hgvs


@pytest.fixture
def par_y_projector(tmp_path: Path) -> ferro_hgvs.VariantProjector:
    """Keep both twins present with different codon 2 sequences."""
    fixture = {
        "transcripts": [
            {
                "id": accession,
                "gene_symbol": "PAR",
                "strand": "+",
                "sequence": sequence,
                "cds_start": 1,
                "cds_end": 9,
                "exons": [{"number": 1, "start": 1, "end": 9}],
                "protein_id": protein,
            }
            for accession, sequence, protein in [
                ("ENST00000000001.1", "ATGCCCTAA", "ENSP00000000001.1"),
                ("ENST00000000001.1_PAR_Y", "ATGAAATAA", "ENSP00000000001.1_PAR_Y"),
            ]
        ]
    }
    path = tmp_path / "transcripts.json"
    path.write_text(json.dumps(fixture))
    return ferro_hgvs.VariantProjector(
        reference_json=str(path), error_config=ferro_hgvs.ErrorConfig.strict()
    )


def test_par_y_direct_projection_has_no_gene_selector(
    par_y_projector: ferro_hgvs.VariantProjector,
) -> None:
    result = par_y_projector.project(
        "ENST00000000001.1_PAR_Y:n.4A>C", transcript="ENST00000000001.1_PAR_Y"
    )
    assert result.transcript_id == "ENST00000000001.1_PAR_Y"
    assert result.gene_symbol == "PAR"
    assert result.c_name == "ENST00000000001.1_PAR_Y:c.4A>C"
    assert not result.has_warnings()


def test_par_y_direct_projection_uses_tagged_protein(
    par_y_projector: ferro_hgvs.VariantProjector,
) -> None:
    result = par_y_projector.project(
        "ENST00000000001.1_PAR_Y:n.4A>C", transcript="ENST00000000001.1_PAR_Y"
    )
    assert result.p_name == "ENSP00000000001.1_PAR_Y:p.(Lys2Gln)"


def test_par_y_versionless_projection_resolves_y_not_untagged_twin(
    par_y_projector: ferro_hgvs.VariantProjector,
) -> None:
    # Parse independently so strict reference checking does not turn this into
    # a missing-version parser-policy test.
    variant = ferro_hgvs.parse("ENST00000000001_PAR_Y:n.4A>C")
    result = par_y_projector.project_variant(variant, transcript="ENST00000000001_PAR_Y")
    assert result.c_name == "ENST00000000001_PAR_Y:c.4A>C"
    assert result.p_name == "ENSP00000000001.1_PAR_Y:p.(Lys2Gln)"
    assert not result.has_warnings()


def _phase3_projector(tmp_path: Path, fixture: dict[str, object]) -> ferro_hgvs.VariantProjector:
    path = tmp_path / "phase3_reference.json"
    path.write_text(json.dumps(fixture))
    return ferro_hgvs.VariantProjector(
        reference_json=str(path), error_config=ferro_hgvs.ErrorConfig.strict()
    )


def test_phase3_missing_recognized_y_cannot_project_against_opaque_metadata(tmp_path: Path) -> None:
    projector = _phase3_projector(
        tmp_path,
        {
            "transcripts": [
                {
                    "id": "ENST00000000001_PAR_Y.100",
                    "gene_symbol": "PAR",
                    "strand": "+",
                    "sequence": "ATGCCCTAA",
                    "cds_start": 1,
                    "cds_end": 9,
                    "exons": [{"number": 1, "start": 1, "end": 9}],
                }
            ]
        },
    )
    # C matches the opaque record, so a reference mismatch cannot fake this refusal.
    variant = ferro_hgvs.parse("ENST00000000001_PAR_Y:n.4C>A")
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        projector.project_variant(variant, transcript="ENST00000000001_PAR_Y")
    assert "Reference not found" in str(raised.value)
    assert "ENST00000000001_PAR_Y" in str(raised.value)


@pytest.fixture
def phase3_padded_projector(tmp_path: Path) -> ferro_hgvs.VariantProjector:
    """Load distinct exact .2 and .02 records, each with complete genomic backing."""
    genome = "N" * 999 + "ATGAAATAA" + "N" * 991 + "ATGCCCTAA" + "N" * 100
    return _phase3_projector(
        tmp_path,
        {
            "transcripts": [
                {
                    "id": accession,
                    "gene_symbol": "PAR",
                    "strand": "+",
                    "sequence": sequence,
                    "cds_start": 1,
                    "cds_end": 9,
                    "protein_id": "ENSP00000000001.2_PAR_Y",
                    "chromosome": "NC_000024.10",
                    "genomic_start": start,
                    "genomic_end": start + 8,
                    "genome_build": "GRCh38",
                    "exons": [
                        {
                            "number": 1,
                            "start": 1,
                            "end": 9,
                            "genomic_start": start,
                            "genomic_end": start + 8,
                        }
                    ],
                }
                for accession, sequence, start in [
                    ("ENST00000000001.2_PAR_Y", "ATGAAATAA", 1000),
                    ("ENST00000000001.02_PAR_Y", "ATGCCCTAA", 2000),
                ]
            ],
            "genomic_sequences": {"NC_000024.10": genome},
        },
    )


def test_phase3_padded_description_projects_safely_to_canonical_loaded_target(
    phase3_padded_projector: ferro_hgvs.VariantProjector,
) -> None:
    variant = ferro_hgvs.parse("ENST00000000001.02_PAR_Y:n.4A>C")
    assert str(variant) == "ENST00000000001.2_PAR_Y:n.4A>C"
    result = phase3_padded_projector.project_variant(variant, transcript="ENST00000000001.2_PAR_Y")
    assert result.transcript_id == "ENST00000000001.2_PAR_Y"
    assert result.c_name == "ENST00000000001.2_PAR_Y:c.4A>C"
    assert result.p_name == "ENSP00000000001.2_PAR_Y:p.(Lys2Gln)"
    assert not result.has_warnings()


def test_phase3_raw_padded_loaded_target_declines_with_both_identity_keys(
    phase3_padded_projector: ferro_hgvs.VariantProjector,
) -> None:
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        phase3_padded_projector.project(
            "NC_000024.10:g.2005del", transcript="ENST00000000001.02_PAR_Y"
        )
    assert "ENST00000000001.02_PAR_Y" in str(raised.value)
    assert "ENST00000000001.2_PAR_Y" in str(raised.value)


def test_phase3_padded_protein_metadata_does_not_escape_as_opaque_prediction(
    tmp_path: Path,
) -> None:
    projector = _phase3_projector(
        tmp_path,
        {
            "transcripts": [
                {
                    "id": "ENST00000000001.2_PAR_Y",
                    "gene_symbol": "PAR",
                    "strand": "+",
                    "sequence": "ATGAAATAA",
                    "cds_start": 1,
                    "cds_end": 9,
                    "protein_id": "ENSP00000000001.02_PAR_Y",
                    "exons": [{"number": 1, "start": 1, "end": 9}],
                }
            ],
            "proteins": {"ENSP00000000001.2_PAR_Y": "MP", "ENSP00000000001.02_PAR_Y": "MK"},
        },
    )
    result = projector.project(
        "ENST00000000001.2_PAR_Y:n.4A>C", transcript="ENST00000000001.2_PAR_Y"
    )
    assert result.c_name == "ENST00000000001.2_PAR_Y:c.4A>C"
    assert result.n_name == "ENST00000000001.2_PAR_Y:n.4A>C"
    assert result.p_name is None


def _phase5_projector(
    tmp_path: Path, sequence: str, transcript: str, cds_end: int, protein: str | None
) -> ferro_hgvs.VariantProjector:
    return _phase3_projector(
        tmp_path,
        {
            "transcripts": [
                {
                    "id": transcript,
                    "gene_symbol": "PAR",
                    "strand": "+",
                    "sequence": sequence,
                    "cds_start": 1,
                    "cds_end": cds_end,
                    "protein_id": protein,
                    "chromosome": "NC_000024.10",
                    "genomic_start": 1000,
                    "genomic_end": 999 + len(sequence),
                    "genome_build": "GRCh38",
                    "exons": [
                        {
                            "number": 1,
                            "start": 1,
                            "end": len(sequence),
                            "genomic_start": 1000,
                            "genomic_end": 999 + len(sequence),
                        }
                    ],
                }
            ],
            "genomic_sequences": {"NC_000024.10": "C" + "N" * 998 + sequence},
        },
    )


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
@pytest.mark.parametrize(
    ("sequence", "edits", "frameshift"),
    [
        ("ATGCGATGGTAA", "[6A>G;9G>T]", False),
        ("ATGAAACCCGGGTAA", "[6del;10G>A]", True),
        ("ATGGATTATTGCTAA", "[4del;11_12del]", False),
        ("ATGGTAAAAGGGCCCTAA", "[4_5delinsTA;9A>G]", False),
    ],
    ids=["residue", "net-frameshift", "compensated", "terminator"],
)
def test_phase5_cis_cannot_resurrect_declined_protein(
    tmp_path: Path, sequence: str, edits: str, frameshift: bool, normalize: bool
) -> None:
    transcript = "ENST00000000001.2_PAR_Y"
    projector = _phase5_projector(
        tmp_path, sequence, transcript, len(sequence), "ENSP00000000001.02_PAR_Y"
    )
    variant = ferro_hgvs.parse(f"{transcript}:c.{edits}")
    assert variant.num_variants == 2
    project = projector.project_variant if normalize else projector.project_normalized
    result = project(variant, transcript=transcript)
    assert result.c_name is not None
    assert result.n_name is not None
    assert ferro_hgvs.parse(result.c_name).num_variants == 2
    assert ferro_hgvs.parse(result.n_name).num_variants == 2
    expected_edits = "[4del;12dup]" if normalize and edits == "[4_5delinsTA;9A>G]" else edits
    assert result.c_name == f"{transcript}:c.{expected_edits}"
    assert result.n_name == f"{transcript}:n.{expected_edits}"
    assert result.p_name is None
    assert result.is_frameshift is frameshift


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
@pytest.mark.parametrize("position", [1, 2])
@pytest.mark.parametrize("axis", ["c", "n", "g"])
def test_phase5_initiation_deletion_without_protein_uses_nucleotide_frame(
    tmp_path: Path, axis: str, position: int, normalize: bool
) -> None:
    transcript = "ENST00000000001.2_PAR_Y"
    projector = _phase5_projector(tmp_path, "ATGAAATAA", transcript, 9, "ENSP00000000001.02_PAR_Y")
    description = (
        f"NC_000024.10:g.{999 + position}del"
        if axis == "g"
        else f"{transcript}:{axis}.{position}del"
    )
    variant = ferro_hgvs.parse(description)
    assert variant.num_variants == 1
    assert variant.indel_length == -1
    project = projector.project_variant if normalize else projector.project_normalized
    result = project(variant, transcript=transcript)
    accession = f"NC_000024.10({transcript})" if axis == "g" else transcript
    assert result.c_name == f"{accession}:c.{position}del"
    assert result.n_name == f"{accession}:n.{position}del"
    assert result.p_name is None
    assert result.is_frameshift


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
@pytest.mark.parametrize("edit", ["c.*4A>C", "n.13A>C", "c.[*4A>C;*6T>G]"])
def test_phase5_optional_utr_axes_cannot_swallow_resolved_transcript_identity(
    tmp_path: Path, edit: str, normalize: bool
) -> None:
    projector = _phase5_projector(tmp_path, "ATGAAATAAACGACT", "ENST00000000001.02_PAR_Y", 9, None)
    bare = "ENST00000000001_PAR_Y"
    variant = ferro_hgvs.parse(f"{bare}:{edit}")
    project = projector.project_variant if normalize else projector.project_normalized
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        project(variant, transcript=bare)
    assert "ENST00000000001.02_PAR_Y" in str(raised.value)
    assert "ENST00000000001.2_PAR_Y" in str(raised.value)


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
def test_phase5_bare_request_rejects_padded_returned_record_on_repeated_calls(
    tmp_path: Path, normalize: bool
) -> None:
    projector = _phase5_projector(tmp_path, "ATGCCCTAA", "ENST00000000001.02_PAR_Y", 9, None)
    bare = "ENST00000000001_PAR_Y"
    variant = ferro_hgvs.parse(f"{bare}:n.4C>A")
    project = projector.project_variant if normalize else projector.project_normalized
    for _ in range(2):
        with pytest.raises(ferro_hgvs.ProjectionError) as raised:
            project(variant, transcript=bare)
        assert "ENST00000000001.02_PAR_Y" in str(raised.value)
        assert "ENST00000000001.2_PAR_Y" in str(raised.value)


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
@pytest.mark.parametrize("edits", ["[spl;0]", "[spl;0];[spl?]"])
@pytest.mark.parametrize("padded", [False, True], ids=["canonical", "unused-padded"])
def test_phase9_rna_effect_aggregate_metadata_policy(
    tmp_path: Path, edits: str, padded: bool, normalize: bool
) -> None:
    stored = "ENST00000000001.02_PAR_Y" if padded else "ENST00000000001.2_PAR_Y"
    projector = _phase5_projector(tmp_path, "ATGAAATAAACGACT", stored, 9, None)
    target = "ENST00000000001_PAR_Y"
    variant = ferro_hgvs.parse(f"{target}:r.{edits}")
    assert variant.num_variants == 2
    project = projector.project_variant if normalize else projector.project_normalized
    result = project(variant, transcript=target)
    assert result.g_name is None
    assert result.c_name is None
    assert result.n_name is None
    assert result.r_name is None
    expected_protein = f"{target}:p.?" if not padded and edits == "[spl;0]" else None
    assert result.p_name == expected_protein
    assert not result.is_frameshift
    assert not result.is_intronic
    assert not result.is_utr


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
def test_phase9_mixed_rna_aggregate_still_requires_safe_metadata(
    tmp_path: Path, normalize: bool
) -> None:
    projector = _phase5_projector(tmp_path, "ATGAAATAAACGACT", "ENST00000000001.02_PAR_Y", 9, None)
    target = "ENST00000000001_PAR_Y"
    variant = ferro_hgvs.parse(f"{target}:r.[spl;13a>c]")
    assert variant.num_variants == 2
    project = projector.project_variant if normalize else projector.project_normalized
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        project(variant, transcript=target)
    assert "ENST00000000001.02_PAR_Y" in str(raised.value)
    assert "ENST00000000001.2_PAR_Y" in str(raised.value)


def _phase9_manifest_projector(
    tmp_path: Path, fasta_id: str, cdot_id: str
) -> ferro_hgvs.VariantProjector:
    """Resolve FASTA identity independently from the mapper's cdot metadata."""
    sequence = "ATGAAATAAACGACT"
    genome = "NC_000024.10"
    for filename, accession, bases in [
        ("tx.fna", fasta_id, sequence),
        ("genome.fna", genome, "C" + "N" * 998 + sequence),
    ]:
        (tmp_path / filename).write_text(f">{accession}\n{bases}\n")
        (tmp_path / f"{filename}.fai").write_text(
            f"{accession}\t{len(bases)}\t{len(accession) + 2}\t{len(bases)}\t{len(bases) + 1}\n"
        )
    metadata = {
        "transcripts": {
            cdot_id: {
                "gene_name": "PAR",
                "start_codon": 0,
                "stop_codon": 9,
                "genome_builds": {
                    "GRCh38": {
                        "contig": genome,
                        "strand": "+",
                        "exons": [[999, 1014, 1, 1, 15, "M15"]],
                    }
                },
            }
        }
    }
    (tmp_path / "cdot.json").write_text(json.dumps(metadata))
    manifest = {
        "prepared_at": "test",
        "transcript_fastas": ["tx.fna"],
        "genome_fasta": "genome.fna",
        "cdot_json": "cdot.json",
        "transcript_count": 1,
        "available_prefixes": ["ENST", "NC_"],
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(manifest))
    return ferro_hgvs.VariantProjector.from_manifest(
        str(path), error_config=ferro_hgvs.ErrorConfig.strict()
    )


@pytest.mark.parametrize("padded_provider", [False, True], ids=["canonical", "unused-padded"])
def test_phase9_whole_arm_aggregate_uses_cdot_not_unused_provider(
    tmp_path: Path, padded_provider: bool
) -> None:
    target = "ENST00000000001.2_PAR_Y"
    padded = "ENST00000000001.02_PAR_Y"
    projector = _phase9_manifest_projector(tmp_path, padded if padded_provider else target, target)
    parented = f"NC_000024.10({target})"
    for edits, genomic in [
        ("pterdel", "1del"),
        ("qterdel", "1014del"),
        ("[pterdel;qterdel]", "[1del;1014del]"),
    ]:
        variant = ferro_hgvs.parse(f"{parented}:c.{edits}")
        result = projector.project_normalized(variant, transcript=target)
        assert result.g_name == f"NC_000024.10:g.{genomic}"
        assert result.c_name == f"{parented}:c.{edits}"
        assert result.n_name is None
        assert result.p_name is None
        assert result.r_name is None
        assert not result.is_frameshift
        assert not result.is_intronic
        assert not result.is_utr
    if padded_provider:
        # Unlike the whole-arm route, a mixed allele must consume this record.
        mixed = ferro_hgvs.parse(f"{parented}:c.[pterdel;*4A>C]")
        with pytest.raises(ferro_hgvs.ProjectionError) as raised:
            projector.project_normalized(mixed, transcript=target)
        assert padded in str(raised.value)
        assert target in str(raised.value)


@pytest.mark.parametrize("edits", ["pterdel", "qterdel", "[pterdel;qterdel]"])
def test_phase9_whole_arm_cannot_ignore_consumed_padded_cdot(tmp_path: Path, edits: str) -> None:
    target = "ENST00000000001.2_PAR_Y"
    padded = "ENST00000000001.02_PAR_Y"
    projector = _phase9_manifest_projector(tmp_path, padded, padded)
    variant = ferro_hgvs.parse(f"NC_000024.10({target}):c.{edits}")
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        projector.project_normalized(variant, transcript=target)
    assert padded in str(raised.value)
    assert target in str(raised.value)


@pytest.mark.parametrize("padded_provider", [False, True], ids=["canonical", "padded"])
def test_phase9_normalizing_whole_arm_preserves_earlier_strict_refusal(
    tmp_path: Path, padded_provider: bool
) -> None:
    target = "ENST00000000001.2_PAR_Y"
    stored = "ENST00000000001.02_PAR_Y" if padded_provider else target
    projector = _phase9_manifest_projector(tmp_path, stored, target)
    variant = ferro_hgvs.parse(f"NC_000024.10({target}):c.[pterdel;qterdel]")
    reason = "exact requested version" if padded_provider else "TranscriptFlankNotDescribable"
    with pytest.raises(ferro_hgvs.ProjectionError, match=reason):
        projector.project_variant(variant, transcript=target)
