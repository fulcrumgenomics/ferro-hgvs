"""Tests for VCF functionality."""

import pytest

import ferro_hgvs


class TestVcfRecord:
    """Tests for VcfRecord class."""

    def test_create_vcf_record(self) -> None:
        record = ferro_hgvs.VcfRecord("chr1", 12345, "A", "G")
        assert record.chrom == "chr1"
        assert record.pos == 12345
        assert record.reference == "A"
        assert record.alternate == "G"

    def test_create_vcf_record_with_id(self) -> None:
        record = ferro_hgvs.VcfRecord("chr1", 12345, "A", "G", id="rs12345")
        assert record.id == "rs12345"

    def test_alternate_is_one_string_not_split(self) -> None:
        # #2321: the constructor takes exactly one ALT string, stored as given.
        record = ferro_hgvs.VcfRecord("chr1", 12345, "A", "G,T")
        assert record.alternates == ["G,T"]

    def test_alternate_list_is_rejected(self) -> None:
        with pytest.raises(TypeError, match=r"argument 'alternate'"):
            ferro_hgvs.VcfRecord("chr1", 12345, "A", ["G", "T"])  # type: ignore[arg-type]

    def test_snv_factory(self) -> None:
        record = ferro_hgvs.VcfRecord.snv("chr1", 12345, "A", "G")
        assert record.chrom == "chr1"
        assert record.pos == 12345
        assert record.reference == "A"
        assert record.alternate == "G"

    def test_snv_empty_ref_raises(self) -> None:
        with pytest.raises(ValueError, match="ref_base must be a non-empty string"):
            ferro_hgvs.VcfRecord.snv("chr1", 12345, "", "G")

    def test_snv_empty_alt_raises(self) -> None:
        with pytest.raises(ValueError, match="alt_base must be a non-empty string"):
            ferro_hgvs.VcfRecord.snv("chr1", 12345, "A", "")

    def test_alternates_property(self) -> None:
        record = ferro_hgvs.VcfRecord("chr1", 12345, "A", "G")
        alts = record.alternates
        assert isinstance(alts, list)
        assert "G" in alts

    def test_repr(self) -> None:
        record = ferro_hgvs.VcfRecord("chr1", 12345, "A", "G")
        repr_str = repr(record)
        assert "VcfRecord" in repr_str
        assert "chr1" in repr_str


class TestVcfToHgvs:
    """Tests for VCF to HGVS conversion."""

    def test_vcf_to_genomic_hgvs(self) -> None:
        record = ferro_hgvs.VcfRecord("NC_000001.11", 12345, "A", "G")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(record)
        assert variant.variant_type == "genomic"
        assert "12345" in str(variant)

    def test_vcf_to_genomic_hgvs_deletion(self) -> None:
        record = ferro_hgvs.VcfRecord("NC_000001.11", 12345, "ATG", "A")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(record)
        # The interval alone describes a deletion; the deleted bases are not
        # appended (`delTG` is refused by the strict parser).
        assert str(variant) == "NC_000001.11:g.12346_12347del"

    @pytest.mark.parametrize(
        ("ref", "alt"),
        [("AXG", "A"), ("ACGTACGTAXGT", "A"), ("AXG", "TTT"), ("XAC", "X"), ("AU", "A")],
    )
    def test_vcf_to_genomic_hgvs_invalid_ref_raises(self, ref: str, alt: str) -> None:
        # Every REF base is checked, including a delins REF and an anchor base
        # trimmed away as shared; only A, C, G, T and N are VCF bases.
        record = ferro_hgvs.VcfRecord("NC_000001.11", 100, ref, alt)
        with pytest.raises(ferro_hgvs.ProjectionError, match="Invalid sequence"):
            ferro_hgvs.vcf_to_genomic_hgvs(record)

    def test_vcf_to_genomic_hgvs_insertion(self) -> None:
        record = ferro_hgvs.VcfRecord("NC_000001.11", 12345, "A", "ATG")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(record)
        # The insertion sits between the anchor (12345) and the next base.
        assert str(variant) == "NC_000001.11:g.12345_12346insTG"

    def test_vcf_to_genomic_hgvs_identity(self) -> None:
        record = ferro_hgvs.VcfRecord("NC_000001.11", 12345, "A", "A")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(record)
        assert str(variant) == "NC_000001.11:g.12345A="

    def test_vcf_to_genomic_hgvs_identity_at_max_position(self) -> None:
        # A one-base identity spans only POS, so it is valid at u64::MAX.
        max_pos = 2**64 - 1
        record = ferro_hgvs.VcfRecord("NC_000001.11", max_pos, "A", "A")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(record)
        assert str(variant) == f"NC_000001.11:g.{max_pos}A="

    def test_vcf_to_genomic_hgvs_mixed_case(self) -> None:
        # Alleles are case-folded before trimming, so a lower-case anchor
        # still trims to an insertion and a case-only difference is identity.
        insertion = ferro_hgvs.VcfRecord("NC_000001.11", 12345, "A", "aT")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(insertion)
        assert str(variant) == "NC_000001.11:g.12345_12346insT"
        identity = ferro_hgvs.VcfRecord("NC_000001.11", 12345, "a", "A")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(identity)
        assert str(variant) == "NC_000001.11:g.12345A="
        # A shared lower-case suffix is trimmed too, leaving a substitution.
        substitution = ferro_hgvs.VcfRecord("NC_000001.11", 100, "AC", "ag")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(substitution)
        assert str(variant) == "NC_000001.11:g.101C>G"

    def test_vcf_to_genomic_hgvs_insertion_after_first_base(self) -> None:
        # Right-anchored at POS 2: the preceding base is position 1.
        record = ferro_hgvs.VcfRecord("NC_000001.11", 2, "A", "TGA")
        variant = ferro_hgvs.vcf_to_genomic_hgvs(record)
        assert str(variant) == "NC_000001.11:g.1_2insTG"

    def test_vcf_to_genomic_hgvs_insertion_before_first_base_refused(self) -> None:
        # Right-anchored at POS 1: no base precedes the insertion, so HGVS has
        # no flanking-base interval for it.
        record = ferro_hgvs.VcfRecord("NC_000001.11", 1, "A", "TGA")
        with pytest.raises(ferro_hgvs.ProjectionError, match="first base"):
            ferro_hgvs.vcf_to_genomic_hgvs(record)

    @pytest.mark.parametrize(
        ("pos", "reference", "alternate", "message"),
        [
            pytest.param(12345, "", "A", "Empty REF", id="empty-ref"),
            pytest.param(0, "A", "G", "Position 0", id="pos-0-substitution"),
            # A shared prefix must not shift a POS-0 record onto position 1.
            pytest.param(0, "AC", "AG", "Position 0", id="pos-0-shared-prefix"),
            # The insertion's right flank would be POS + 1, past u64::MAX.
            pytest.param(2**64 - 1, "A", "AT", "overflow", id="pos-overflow"),
            pytest.param(12345, "A", "Aé", "Non-ASCII alternate", id="non-ascii-alt"),
            # An ASCII ALT outside A, C, G, T and N is not a VCF base.
            pytest.param(12345, "A", "U", "Invalid alternate base: U", id="non-vcf-base-alt"),
            # The whole REF span must exist, even if trimming leaves one base.
            pytest.param(2**64 - 1, "AC", "GC", "overflow", id="ref-span-overflow"),
        ],
    )
    def test_vcf_to_genomic_hgvs_invalid_record_refused(
        self, pos: int, reference: str, alternate: str, message: str
    ) -> None:
        record = ferro_hgvs.VcfRecord("NC_000001.11", pos, reference, alternate)
        with pytest.raises(ferro_hgvs.ProjectionError, match=message):
            ferro_hgvs.vcf_to_genomic_hgvs(record)
