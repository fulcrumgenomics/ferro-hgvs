"""GENCODE PAR-Y identity survives the Python parser and serialization boundary."""

import json

import pytest

import ferro_hgvs


@pytest.mark.parametrize(
    ("description", "prefix", "genomic_context", "gene"),
    [
        ("ENST00000000001.1_PAR_Y:c.1A>G", "ENST", None, None),
        ("ENST00000000001.1_PAR_Y:n.1A>G", "ENST", None, None),
        ("ENST00000000001.1_PAR_Y:r.1a>g", "ENST", None, None),
        (
            "NC_000024.10(ENST00000000001.1_PAR_Y):c.51+400A>G",
            "ENST",
            "NC_000024.10",
            None,
        ),
        ("ENST00000000001.1_PAR_Y(GENE):c.1A>G", "ENST", None, "GENE"),
        ("ENSP00000000001.1_PAR_Y:p.Gly2Arg", "ENSP", None, None),
    ],
)
def test_par_y_primary_reference_is_not_a_gene_selector(
    description: str, prefix: str, genomic_context: str | None, gene: str | None
) -> None:
    variant = ferro_hgvs.parse(description)
    expected = description.replace("(GENE)", "")
    assert str(variant) == expected
    assert variant.reference == expected.split(":")[0]
    assert variant.to_dict()["reference"] == variant.reference
    # Display alone misses the old compound-reference misclassification.
    body = next(iter(json.loads(variant.to_json()).values()))
    accession = body["accession"]
    assert accession["prefix"] == prefix
    assert accession["version"] == 1
    assert body["gene_symbol"] == gene
    if genomic_context is None:
        assert accession["genomic_context"] is None
    else:
        context = accession["genomic_context"]
        assert context["prefix"] == "NC"
        assert context["number"] == "000024"
        assert context["version"] == 10
    reparsed = ferro_hgvs.parse(str(variant))
    reparsed_body = next(iter(json.loads(reparsed.to_json()).values()))
    assert reparsed_body["accession"] == accession


def test_par_y_and_untagged_twins_remain_distinct() -> None:
    tagged = ferro_hgvs.parse("ENST00000000001.1_PAR_Y:c.1A>G")
    plain = ferro_hgvs.parse("ENST00000000001.1:c.1A>G")
    assert tagged != plain
    assert len({tagged, plain}) == 2
    opaque = ferro_hgvs.parse("tx1.1_PAR_Y:c.1A>G")
    assert str(opaque) == "tx1.1_PAR_Y:c.1A>G"
    assert opaque.reference == "tx1.1_PAR_Y"
