"""Tests for SPDI functionality."""

import pytest

import ferro_hgvs


class TestSpdiParsing:
    """Tests for SPDI parsing."""

    def test_parse_spdi_snv(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        assert spdi.sequence == "NC_000001.11"
        assert spdi.position == 12344
        assert spdi.deletion == "A"
        assert spdi.insertion == "G"

    def test_parse_spdi_deletion(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344:ATG:")
        assert spdi.deletion == "ATG"
        assert spdi.insertion == ""

    def test_parse_spdi_insertion(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344::ATG")
        assert spdi.deletion == ""
        assert spdi.insertion == "ATG"

    def test_parse_spdi_invalid(self) -> None:
        with pytest.raises(ValueError):
            ferro_hgvs.parse_spdi("invalid")


class TestSpdiVariant:
    """Tests for SpdiVariant class."""

    def test_is_snv(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        assert spdi.is_snv()

    def test_is_deletion(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344:ATG:")
        assert spdi.is_deletion()

    def test_is_insertion(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344::ATG")
        assert spdi.is_insertion()

    def test_str_representation(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        assert str(spdi) == "NC_000001.11:12344:A:G"

    def test_equality(self) -> None:
        s1 = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        s2 = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        assert s1 == s2

    def test_hash(self) -> None:
        s1 = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        s2 = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        assert hash(s1) == hash(s2)

    def test_to_dict(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:12344:A:G")
        d = spdi.to_dict()
        assert d["sequence"] == "NC_000001.11"
        assert d["position"] == 12344
        assert d["deletion"] == "A"
        assert d["insertion"] == "G"
        assert d["deletion_length"] is None


class TestSpdiLengthForm:
    """SPDI's integer deleted-length form, ``seq:pos:len:ins`` (#2307)."""

    def test_parse_length_form(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:100:2:")
        assert spdi.deletion == ""
        assert spdi.deletion_length == 2
        assert spdi.deleted_len() == 2
        assert spdi.is_deletion()
        assert str(spdi) == "NC_000001.11:100:2:"
        assert spdi.to_dict()["deletion_length"] == 2

    def test_sequence_form_has_no_length(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:100:AT:")
        assert spdi.deletion_length is None
        assert spdi.deleted_len() == 2

    def test_mixed_deletion_field_is_refused(self) -> None:
        with pytest.raises(ferro_hgvs.ParseError, match="deletion '2A'"):
            ferro_hgvs.parse_spdi("NC_000001.11:100:2A:")

    def test_digit_in_insertion_is_refused(self) -> None:
        with pytest.raises(ferro_hgvs.ParseError, match="insertion '2'"):
            ferro_hgvs.parse_spdi("NC_000001.11:100::2")

    @pytest.mark.parametrize(
        ("deletion", "insertion", "field"),
        [("2", "", "deletion"), ("A2", "", "deletion"), ("", "2", "insertion")],
    )
    def test_constructor_refuses_digits(self, deletion: str, insertion: str, field: str) -> None:
        """A digit would print as text that parses to another value, or to none."""
        with pytest.raises(ValueError, match=field):
            ferro_hgvs.SpdiVariant("NC_000001.11", 100, deletion, insertion)

    def test_constructor_refuses_a_negative_length(self) -> None:
        with pytest.raises(OverflowError):
            ferro_hgvs.SpdiVariant("NC_000001.11", 100, "", "", deletion_length=-1)

    def test_zero_length_equals_the_empty_sequence_form(self) -> None:
        zero = ferro_hgvs.SpdiVariant("NC_000001.11", 100, "", "ATG", deletion_length=0)
        empty = ferro_hgvs.SpdiVariant("NC_000001.11", 100, "", "ATG")
        assert zero == empty
        assert hash(zero) == hash(empty)
        assert len({zero, empty}) == 1
        assert str(zero) == "NC_000001.11:100:0:ATG"

    def test_constructed_values_round_trip(self) -> None:
        for spdi in [
            ferro_hgvs.SpdiVariant("NC_000001.11", 100, "AT", ""),
            ferro_hgvs.SpdiVariant("NC_000001.11", 100, "", "TT", deletion_length=2),
        ]:
            assert ferro_hgvs.parse_spdi(str(spdi)) == spdi

    def test_to_one_based_position_overflow(self) -> None:
        spdi = ferro_hgvs.SpdiVariant("NC_000001.11", 2**64 - 1, "A", "G")
        with pytest.raises(OverflowError):
            spdi.to_one_based_position()

    def test_constructor(self) -> None:
        spdi = ferro_hgvs.SpdiVariant("NC_000001.11", 100, "", "TT", deletion_length=2)
        assert str(spdi) == "NC_000001.11:100:2:TT"
        assert spdi.is_delins()
        assert spdi == ferro_hgvs.parse_spdi("NC_000001.11:100:2:TT")

    def test_constructor_refuses_both_forms(self) -> None:
        with pytest.raises(ValueError):
            ferro_hgvs.SpdiVariant("NC_000001.11", 100, "AT", "", deletion_length=2)

    def test_hgvs_to_spdi_without_bases(self) -> None:
        variant = ferro_hgvs.parse("NC_000001.11:g.101_102del")
        assert str(ferro_hgvs.hgvs_to_spdi(variant)) == "NC_000001.11:100:2:"
        variant = ferro_hgvs.parse("NC_000001.11:g.101_102delinsTTC")
        assert str(ferro_hgvs.hgvs_to_spdi(variant)) == "NC_000001.11:100:2:TTC"

    def test_hgvs_to_spdi_coding_rna_without_bases_declines(self) -> None:
        # r.N on a coding transcript counts from the CDS start, which needs a provider.
        with pytest.raises(ferro_hgvs.ProjectionError, match="CDS start"):
            ferro_hgvs.hgvs_to_spdi(ferro_hgvs.parse("NM_000088.3:r.100_102del"))
        variant = ferro_hgvs.parse("NR_046018.2:r.5_7del")
        assert str(ferro_hgvs.hgvs_to_spdi(variant)) == "NR_046018.2:4:3:"

    def test_spdi_to_hgvs_length_form(self) -> None:
        spdi = ferro_hgvs.parse_spdi("NC_000001.11:99:3:")
        assert str(ferro_hgvs.spdi_to_hgvs_variant(spdi)) == "NC_000001.11:g.100_102del"
