from collections import Counter
from pathlib import Path

from Bio.SeqFeature import CompoundLocation

from reference import group_reference_features, load_reference_features

PROJECT_DIR = Path(__file__).resolve().parents[1]
ANGIOSPERM_REFERENCE = PROJECT_DIR / "src" / "reference" / "angiosperms"


def test_real_reference_is_extracted_into_all_legacy_query_groups() -> None:
    features = load_reference_features(ANGIOSPERM_REFERENCE)
    groups = group_reference_features(features)

    assert Counter(
        feature.query_kind
        for feature in groups["nucleotide_gene"]
        + groups["nucleotide_rna"]
        + groups["protein_cds"]
        + groups["protein_exon"]
    ) == {
        "nucleotide_gene": 114,
        "nucleotide_rna": 40,
        "protein_cds": 80,
        "protein_exon": 26,
    }
    assert set(groups) == {
        "nucleotide_gene",
        "nucleotide_rna",
        "protein_cds",
        "protein_exon",
    }
    all_queries = [feature for entries in groups.values() for feature in entries]
    assert len({feature.query_id for feature in all_queries}) == len(all_queries)
    assert any(feature.name == "trnH-GUG" for feature in all_queries)


def test_compound_cds_retains_all_exon_queries() -> None:
    features = load_reference_features(ANGIOSPERM_REFERENCE)
    clpp = [feature for feature in features if feature.name == "clpP"]

    full = next(feature for feature in clpp if feature.query_kind == "protein_cds")
    exons = [feature for feature in clpp if feature.query_kind == "protein_exon"]

    assert isinstance(full.location, CompoundLocation)
    assert [feature.exon_number for feature in exons] == [1, 2, 3]
    assert all(feature.sequence for feature in exons)


def test_compound_trna_uses_individual_nucleotide_exon_queries() -> None:
    features = load_reference_features(ANGIOSPERM_REFERENCE)
    trnk = [feature for feature in features if feature.name == "trnK-UUU"]

    exons = [feature for feature in trnk if feature.query_kind == "nucleotide_rna"]

    assert [feature.exon_number for feature in exons] == [1, 2]
    assert [len(feature.sequence) for feature in exons] == [37, 35]
    assert all(not isinstance(feature.location, CompoundLocation) for feature in exons)


def test_second_protein_exon_uses_legacy_phase_offset() -> None:
    features = load_reference_features(ANGIOSPERM_REFERENCE)
    rpl2_exon2 = next(
        feature
        for feature in features
        if feature.name == "rpl2"
        and feature.query_kind == "protein_exon"
        and feature.exon_number == 2
    )

    assert len(rpl2_exon2.sequence) == 143
    assert str(rpl2_exon2.sequence).endswith("*")


def test_origin_split_trna_is_merged_in_coding_order() -> None:
    features = load_reference_features(ANGIOSPERM_REFERENCE)
    trnh = [feature for feature in features if feature.name == "trnH-GUG"]

    assert len(trnh) == 2
    assert {feature.query_kind for feature in trnh} == {
        "nucleotide_gene",
        "nucleotide_rna",
    }
    assert {len(feature.sequence) for feature in trnh} == {74}
    assert all(isinstance(feature.location, CompoundLocation) for feature in trnh)
