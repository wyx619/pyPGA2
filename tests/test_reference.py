from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.SeqFeature import CompoundLocation, SeqFeature

from pga_io import read_genbank
from reference import (
    extract_reference_features,
    group_reference_features,
    load_reference_features,
)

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


def test_identical_queries_are_deduplicated_only_within_each_record() -> None:
    original = next(
        feature
        for feature in load_reference_features(ANGIOSPERM_REFERENCE)
        if feature.name == "rbcL" and feature.query_kind == "protein_cds"
    )
    copy = replace(original, location=original.location + 500)
    other = replace(original, record_id="second_reference")

    queries = group_reference_features([original, copy, other])["protein_cds"]

    assert len(queries) == 2
    assert {query.query_id for query in queries} == {original.query_id, other.query_id}


def test_reference_files_with_the_same_accession_keep_distinct_votes(
    tmp_path: Path,
) -> None:
    (record,) = read_genbank(ANGIOSPERM_REFERENCE / "Amborella_trichopoda.gb")
    record.features = [
        feature
        for feature in record.features
        if feature.type == "CDS" and feature.qualifiers.get("gene") == ["rbcL"]
    ]
    for name in ("first.gb", "second.gb"):
        SeqIO.write(record, tmp_path / name, "genbank")

    queries = group_reference_features(load_reference_features(tmp_path))["protein_cds"]
    assert len({query.record_id for query in queries}) == 2
    assert len({query.query_id for query in queries}) == 2
    assert queries[0].sequence == queries[1].sequence


@pytest.mark.parametrize("copies", [1, 2])
def test_linked_rps12_recovers_shared_cds_and_spliced_tails(copies: int) -> None:
    (record,) = read_genbank(ANGIOSPERM_REFERENCE / "Amborella_trichopoda.gb")
    record.features = [
        feature
        for feature in record.features
        if feature.type == "CDS" and feature.qualifiers.get("gene") == ["rps12"]
    ]
    record.features = record.features[: copies + 1]
    expected = extract_reference_features([record])
    shared, *tails = record.features
    record.features = [
        SeqFeature(
            CompoundLocation([*tail.location.parts, shared.location]),
            type="CDS",
            qualifiers=tail.qualifiers,
        )
        for tail in tails
    ]

    actual = extract_reference_features([record])

    assert Counter(query.query_kind for query in actual) == {
        "protein_cds": 1 + copies,
        "protein_exon": 2 * copies,
    }
    for query, original in zip(actual, expected, strict=True):
        assert query.location.parts == original.location.parts
        assert query.exon_number == original.exon_number
        assert query.sequence == original.sequence

    # A shared interval alone does not make an unrelated CDS trans-spliced.
    for feature in record.features:
        feature.qualifiers["gene"] = ["other"]
    unchanged = extract_reference_features([record])
    assert sum(query.exon_number == 3 for query in unchanged) == copies
