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


def test_review_bare_par_y_selects_highest_numeric_version_and_raw_key(tmp_path: Path) -> None:
    fixture: dict[str, object] = {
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
                ("ENST00000000001.2_PAR_Y", "ATGAAATAA", "ENSP00000000001.2_PAR_Y"),
                ("ENST00000000001.10_PAR_Y", "ATGCCCTAA", "ENSP00000000001.10_PAR_Y"),
                ("ENST00000000001.010_PAR_Y", "ATGTTTTAA", "ENSP00000000001.010_PAR_Y"),
            ]
        ]
    }
    variant = ferro_hgvs.parse("ENST00000000001_PAR_Y:n.4C>A")
    for _ in range(16):
        projector = _phase3_projector(tmp_path, fixture)
        result = projector.project_variant(variant, transcript="ENST00000000001_PAR_Y")
        assert result.c_name == "ENST00000000001_PAR_Y:c.4C>A"
        assert result.p_name == "ENSP00000000001.10_PAR_Y:p.(Pro2Thr)"


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
def test_review_round2_bare_par_y_selects_highest_padded_numeric_version(
    tmp_path: Path, normalize: bool
) -> None:
    raw = "ENST00000000001.011_PAR_Y"
    canonical = "ENST00000000001.11_PAR_Y"
    fixture: dict[str, object] = {
        "transcripts": [
            {
                "id": accession,
                "gene_symbol": "PAR",
                "strand": "+",
                "sequence": sequence,
                "cds_start": 1,
                "cds_end": 9,
                "exons": [{"number": 1, "start": 1, "end": 9}],
            }
            for accession, sequence in [
                ("ENST00000000001.2_PAR_Y", "ATGCAATAA"),
                ("ENST00000000001.10_PAR_Y", "ATGCCCTAA"),
                (raw, "ATGCTTTAA"),
            ]
        ]
    }
    variant = ferro_hgvs.parse("ENST00000000001_PAR_Y:n.4C>A")
    for _ in range(4):
        projector = _phase3_projector(tmp_path, fixture)
        project = projector.project_variant if normalize else projector.project_normalized
        for _ in range(2):
            with pytest.raises(ferro_hgvs.ProjectionError) as raised:
                project(variant, transcript="ENST00000000001_PAR_Y")
            assert "cannot project raw PAR-Y reference" in str(raised.value)
            assert raw in str(raised.value)
            assert canonical in str(raised.value)


def test_review_all_refused_par_y_fanout_raises_instead_of_returning_empty(tmp_path: Path) -> None:
    canonical = "ENST00000000001.2_PAR_Y"
    padded = "ENST00000000001.02_PAR_Y"
    projectors: dict[str, ferro_hgvs.VariantProjector] = {}
    for accession in [canonical, padded]:
        projectors[accession] = _phase3_projector(
            tmp_path,
            {
                "transcripts": [
                    {
                        "id": accession,
                        "gene_symbol": "PAR",
                        "strand": "+",
                        "sequence": "ATGAAATAA",
                        "cds_start": 1,
                        "cds_end": 9,
                        "chromosome": "NC_000024.10",
                        "genomic_start": 1000,
                        "genomic_end": 1008,
                        "genome_build": "GRCh38",
                        "exons": [
                            {
                                "number": 1,
                                "start": 1,
                                "end": 9,
                                "genomic_start": 1000,
                                "genomic_end": 1008,
                            }
                        ],
                    }
                ],
                "genomic_sequences": {"NC_000024.10": "C" + "N" * 998 + "ATGAAATAA"},
            },
        )
    variant = ferro_hgvs.parse(f"NC_000024.10({canonical}):n.4A>G")
    assert len(projectors[canonical].project_normalized_all(variant)) == 1
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        projectors[padded].project_normalized_all(variant)
    assert "cannot project raw PAR-Y reference" in str(raised.value)
    assert padded in str(raised.value)
    # A bare NC_ input enumerates RefSeq candidates, so the empty-locus control
    # uses a RefSeq transcript that does overlap an in-exon edit.
    refseq = _phase3_projector(
        tmp_path,
        {
            "transcripts": [
                {
                    "id": "NM_900001.1",
                    "gene_symbol": "PAR",
                    "strand": "+",
                    "sequence": "ATGAAATAA",
                    "cds_start": 1,
                    "cds_end": 9,
                    "chromosome": "NC_000024.10",
                    "genomic_start": 1000,
                    "genomic_end": 1008,
                    "genome_build": "GRCh38",
                    "exons": [
                        {
                            "number": 1,
                            "start": 1,
                            "end": 9,
                            "genomic_start": 1000,
                            "genomic_end": 1008,
                        }
                    ],
                }
            ],
            "genomic_sequences": {"NC_000024.10": "C" + "N" * 998 + "ATGAAATAA"},
        },
    )
    overlapping = refseq.project_normalized_all(ferro_hgvs.parse("NC_000024.10:g.1003A>G"))
    assert [projection.transcript_id for projection in overlapping] == ["NM_900001.1"]
    outside = ferro_hgvs.parse("NC_000024.10:g.1C>G")
    assert refseq.project_normalized_all(outside) == []


def test_review_fanout_suppresses_identity_refusal_mixed_with_unrelated_failure(
    tmp_path: Path,
) -> None:
    canonical = "ENST00000000001.2_PAR_Y"
    padded = "ENST00000000001.02_PAR_Y"
    other = "ENST00000000002.1_PAR_Y"
    fixture: dict[str, object] = {
        "transcripts": [
            {
                "id": accession,
                "gene_symbol": "PAR",
                "strand": "+",
                "sequence": "ATGAAATAA",
                "cds_start": 1,
                "cds_end": 9,
                "chromosome": "NC_000024.10",
                "genomic_start": 1000,
                "genomic_end": 1008,
                "genome_build": "GRCh38",
                "exons": [
                    {"number": 1, "start": 1, "end": 9, "genomic_start": 1000, "genomic_end": 1008}
                ],
            }
            for accession in [padded, other]
        ],
        "genomic_sequences": {"NC_000024.10": "C" + "N" * 998 + "ATGAAATAA"},
    }
    projector = _phase3_projector(tmp_path, fixture)
    variant = ferro_hgvs.parse(f"NC_000024.10({canonical}):n.4A>G")
    with pytest.raises(ferro_hgvs.ProjectionError, match="cannot project raw PAR-Y reference"):
        projector.project_normalized(variant, transcript=padded)
    with pytest.raises(ferro_hgvs.ProjectionError, match="transcript_id mismatch"):
        projector.project_normalized(variant, transcript=other)
    assert projector.project_normalized_all(variant) == []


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
        (tmp_path / filename).write_text(f">{accession}\n{bases}\n", newline="\n")
        (tmp_path / f"{filename}.fai").write_text(
            f"{accession}\t{len(bases)}\t{len(accession) + 2}\t{len(bases)}\t{len(bases) + 1}\n",
            newline="\n",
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
    projector = _phase9_manifest_projector(tmp_path, target, padded)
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


def _review_ng_manifest_projector(
    tmp_path: Path,
    *,
    padded_primary: bool = False,
    padded_selected: bool = False,
    rna_run: bool = False,
    selected_accession: str | None = None,
) -> ferro_hgvs.VariantProjector:
    """Reconstruct distinguishable transcripts from two genomes and one NG placement."""
    canonical = "ENST00000000001.2_PAR_Y"
    padded = "ENST00000000001.02_PAR_Y"
    if rna_run:
        tail = "CGTCGACGCATGCTAATAA"
        selected_sequence = "ATGAAAACG" + tail
        primary_sequence = "ATGAAAAAA" + tail
        assert selected_sequence[6:8] == "AC"
        assert primary_sequence[8:10] == "AC"
        assert selected_sequence[19] == primary_sequence[19] == "T"
    else:
        selected_sequence = "ATGCGCAAAGGGTAA"
        primary_sequence = "ATGCCTAAAGGGTAA"
        assert selected_sequence[3:6] == "CGC"
        assert primary_sequence[3:6] == "CCT"
    assert len(selected_sequence) == len(primary_sequence)
    length = len(selected_sequence)

    def write_fasta(filename: str, records: list[tuple[str, str]]) -> None:
        data = bytearray()
        rows = []
        for accession, sequence in records:
            data.extend(f">{accession}\n".encode("ascii"))
            offset = len(data)
            data.extend(f"{sequence}\n".encode("ascii"))
            rows.append(
                f"{accession}\t{len(sequence)}\t{offset}\t{len(sequence)}\t{len(sequence) + 1}\n"
            )
        (tmp_path / filename).write_bytes(data)
        (tmp_path / f"{filename}.fai").write_bytes("".join(rows).encode("ascii"))

    write_fasta("dummy.fna", [("NM_999998.1", "ATGTAA")])
    write_fasta(
        "genome.fna",
        [
            ("NC_000001.10", "N" * 999 + selected_sequence),
            ("NC_000001.11", "N" * 1999 + primary_sequence),
            ("NG_000999.1", selected_sequence),
        ],
    )
    for build, filename, accession, contig, start, protein in [
        (
            "GRCh38",
            "cdot38.json",
            padded if padded_primary else canonical,
            "NC_000001.11",
            1999,
            "ENSP00000000001.3_PAR_Y",
        ),
        (
            "GRCh37",
            "cdot37.json",
            selected_accession or (padded if padded_selected else canonical),
            "NC_000001.10",
            999,
            "ENSP00000000001.2_PAR_Y",
        ),
    ]:
        metadata = {
            "cdot_version": "0.2.34",
            "transcripts": {
                accession: {
                    "gene_name": f"PAR_{build}",
                    "start_codon": 0,
                    "stop_codon": length,
                    "protein": protein,
                    "genome_builds": {
                        build: {
                            "contig": contig,
                            "strand": "+",
                            "exons": [[start, start + length, 1, 1, length, f"M{length}"]],
                        }
                    },
                }
            },
        }
        (tmp_path / filename).write_text(json.dumps(metadata))
    (tmp_path / "placement.gff3").write_text(
        "##gff-version 3\n"
        f"NC_000001.10\tRefSeq\tmatch\t1000\t{999 + length}\t100\t+\t.\t"
        f"ID=placed;Target=NG_000999.1 1 {length} +;gap_count=0\n",
        newline="\n",
    )
    manifest = {
        "prepared_at": "test",
        "transcript_fastas": ["dummy.fna"],
        "genome_fasta": "genome.fna",
        "cdot_json": "cdot38.json",
        "cdot_grch37_json": "cdot37.json",
        "refseqgene_alignments_grch37": "placement.gff3",
        "transcript_count": 1,
        "available_prefixes": ["NM_", "ENST", "NC_", "NG_"],
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(manifest))
    projector = ferro_hgvs.VariantProjector.from_manifest(
        str(path), error_config=ferro_hgvs.ErrorConfig.strict()
    )
    assert projector.has_genomic_data()
    return projector


@pytest.mark.parametrize("normalize", [False, True], ids=["raw", "normalized"])
@pytest.mark.parametrize("unsafe_selected", [False, True], ids=["unused-primary", "selected"])
@pytest.mark.parametrize("edit", ["c.4C>A", "n.4C>A", "r.4c>a"])
@pytest.mark.parametrize("parent", ["NG_000999.1", "NC_000001.10"])
def test_review_round2_genomic_only_validates_selected_raw_cdot_identity(
    tmp_path: Path, normalize: bool, unsafe_selected: bool, edit: str, parent: str
) -> None:
    projector = _review_ng_manifest_projector(
        tmp_path, padded_primary=not unsafe_selected, padded_selected=unsafe_selected
    )
    target = "ENST00000000001_PAR_Y"
    variant = ferro_hgvs.parse(f"{parent}({target}):{edit}")
    if unsafe_selected:
        with pytest.raises(ferro_hgvs.ProjectionError) as raised:
            projector.project_to_genomic(variant, normalize=normalize)
        assert "cannot project raw PAR-Y reference" in str(raised.value)
        assert "ENST00000000001.02_PAR_Y" in str(raised.value)
        assert "ENST00000000001.2_PAR_Y" in str(raised.value)
    else:
        result = projector.project_to_genomic(variant, normalize=normalize)
        position = 4 if parent == "NG_000999.1" else 1003
        assert str(result) == f"{parent}:g.{position}C>A"


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
def test_review_selected_build_sibling_version_withholds_requested_protein(
    tmp_path: Path, normalize: bool
) -> None:
    # GRCh37 carries only .3_PAR_Y while the primary build carries the requested
    # .2_PAR_Y: the selected build's .3 bases must not be reported as .2's protein.
    projector = _review_ng_manifest_projector(
        tmp_path, selected_accession="ENST00000000001.3_PAR_Y"
    )
    target = "ENST00000000001.2_PAR_Y"
    variant = ferro_hgvs.parse(f"NG_000999.1({target}):c.4C>A")
    project = projector.project_variant if normalize else projector.project_normalized
    try:
        result = project(variant, transcript=target)
    except ferro_hgvs.ProjectionError:
        return
    assert result.p_name is None, result.p_name


@pytest.mark.parametrize("sibling_only", [False, True], ids=["exact", "sibling"])
def test_review_selected_build_sibling_version_withholds_cis_protein(
    tmp_path: Path, sibling_only: bool
) -> None:
    # The cis allele c.[4del;9_10insC] on GRCh37's genome. With only .3_PAR_Y on
    # GRCh37, its bases must not give a combined protein under .2_PAR_Y; the
    # exact control keeps its protein.
    projector = _review_ng_manifest_projector(
        tmp_path,
        selected_accession="ENST00000000001.3_PAR_Y" if sibling_only else None,
    )
    target = "ENST00000000001.2_PAR_Y"
    variant = ferro_hgvs.parse("NC_000001.10:g.[1003del;1008_1009insC]")
    result = projector.project_normalized(variant, transcript=target)
    assert result.is_frameshift is False
    if sibling_only:
        assert result.p_name is None, result.p_name
    else:
        assert result.p_name is not None


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
def test_review_ng_placement_uses_selected_build_for_all_axes(
    tmp_path: Path, normalize: bool
) -> None:
    projector = _review_ng_manifest_projector(tmp_path)
    # The real provider's version-exact protein gate needs this exact primary key.
    target = "ENST00000000001.2_PAR_Y"
    parent = f"NG_000999.1({target})"
    variant = ferro_hgvs.parse(f"{parent}:c.4C>A")
    project = projector.project_variant if normalize else projector.project_normalized
    result = project(variant, transcript=target)
    assert result.transcript_id == target
    assert result.g_name == "NG_000999.1:g.4C>A"
    assert result.c_name == f"{parent}:c.4C>A"
    assert result.n_name == f"{parent}:n.4C>A"
    assert result.r_name == f"{parent}:r.(4c>a)"
    assert result.p_name == "ENSP00000000001.2_PAR_Y:p.(Arg2Ser)"
    assert not result.is_frameshift
    assert not result.is_intronic
    assert not result.is_utr


def test_review_ng_unused_unsafe_primary_keeps_selected_nucleotide_axes(tmp_path: Path) -> None:
    projector = _review_ng_manifest_projector(tmp_path, padded_primary=True)
    target = "ENST00000000001_PAR_Y"
    parent = f"NG_000999.1({target})"
    variant = ferro_hgvs.parse(f"{parent}:c.4C>A")
    result = projector.project_normalized(variant, transcript=target)
    assert result.g_name == "NG_000999.1:g.4C>A"
    assert result.c_name == f"{parent}:c.4C>A"
    assert result.n_name == f"{parent}:n.4C>A"
    assert result.r_name == f"{parent}:r.(4c>a)"
    # Bare synthesis does not pass the provider's primary-only exact-version gate.
    assert result.p_name is None
    assert not result.is_frameshift
    assert not result.is_intronic
    assert not result.is_utr


@pytest.mark.parametrize("normalize", [False, True], ids=["normalized", "normalizing"])
def test_review_ng_selected_unsafe_identity_raises_projection_error(
    tmp_path: Path, normalize: bool
) -> None:
    projector = _review_ng_manifest_projector(tmp_path, padded_selected=True)
    target = "ENST00000000001_PAR_Y"
    variant = ferro_hgvs.parse(f"NG_000999.1({target}):c.4C>A")
    project = projector.project_variant if normalize else projector.project_normalized
    with pytest.raises(ferro_hgvs.ProjectionError) as raised:
        project(variant, transcript=target)
    assert "ENST00000000001.02_PAR_Y" in str(raised.value)
    assert "ENST00000000001.2_PAR_Y" in str(raised.value)


def test_review_ng_cis_translation_uses_selected_reference_codons(tmp_path: Path) -> None:
    projector = _review_ng_manifest_projector(tmp_path)
    target = "ENST00000000001.2_PAR_Y"
    variant = ferro_hgvs.parse(f"NG_000999.1({target}):c.[4del;9_10insC]")
    assert variant.num_variants == 2
    result = projector.project_normalized(variant, transcript=target)
    # CGC AAA -> GCA AAC, rather than primary-build CCT AAA -> CTA AAC.
    assert result.p_name == "ENSP00000000001.2_PAR_Y:p.(Arg2_Lys3delinsAlaAsn)"
    assert not result.is_frameshift
    assert not result.is_intronic
    assert not result.is_utr


def test_review_ng_aggregate_rna_shifts_on_selected_build_sequence(tmp_path: Path) -> None:
    projector = _review_ng_manifest_projector(tmp_path, rna_run=True)
    target = "ENST00000000001_PAR_Y"
    parent = f"NG_000999.1({target})"
    variant = ferro_hgvs.parse(f"{parent}:c.[5del;20T>C]")
    assert variant.num_variants == 2
    result = projector.project_normalized(variant, transcript=target)
    assert result.r_name == f"{parent}:r.[(7del;20u>c)]"
    assert result.is_frameshift
    assert not result.is_intronic
    assert not result.is_utr
