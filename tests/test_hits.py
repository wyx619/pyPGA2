from dataclasses import replace
from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SimpleLocation

from config import AnnotationConfig
from hits import MatchedFeature, filter_matches, select_best_hits
from models import BlastHit, QueryKind, ReferenceFeature


def _reference(
    name: str = "psbA", query_kind: QueryKind = "protein_cds"
) -> ReferenceFeature:
    return ReferenceFeature(
        name=name,
        kind="gene" if query_kind == "nucleotide_gene" else "CDS",
        record_id="reference",
        location=SimpleLocation(0, 12, strand=1),
        sequence=Seq("MPEP"),
        query_kind=query_kind,
    )


def _hit(query_id: str, identity: float, length: int) -> BlastHit:
    return BlastHit(
        query_id,
        "target",
        identity,
        length,
        0,
        0,
        1,
        length,
        20,
        20 + length,
        1e-20,
        100.0,
    )


def _config() -> AnnotationConfig:
    return AnnotationConfig(
        Path("reference"), Path("target"), Path("gb"), Path("blast")
    )


def test_select_best_hits_prefers_identity_then_alignment_length() -> None:
    reference = _reference()
    hits = [
        _hit(reference.query_id, identity=90, length=20),
        _hit(reference.query_id, identity=95, length=10),
        _hit(reference.query_id, identity=95, length=12),
    ]

    selected = select_best_hits(hits, [reference])

    assert len(selected) == 1
    assert selected[0].hit.identity == 95
    assert selected[0].hit.alignment_length == 12


def test_low_identity_protein_match_generates_warning() -> None:
    reference = _reference()
    match = MatchedFeature(reference, _hit(reference.query_id, identity=39, length=4))

    selected, warnings = filter_matches([match], _config())

    assert not selected
    assert warnings == [
        "Warning: psbA has not been annotated due to low similarity with reference!"
    ]


def test_legacy_pidentity_argument_does_not_change_the_effective_threshold() -> None:
    reference = _reference()
    match = MatchedFeature(reference, _hit(reference.query_id, identity=60, length=4))
    config = AnnotationConfig(
        Path("reference"),
        Path("target"),
        Path("gb"),
        Path("blast"),
        protein_identity_minimum=80,
    )

    selected, warnings = filter_matches([match], config)

    assert config.effective_protein_identity_minimum == 40
    assert selected == [match]
    assert not warnings


@pytest.mark.parametrize("name", ["ycf1", "ycf2", "ycf15"])
def test_ycf_low_identity_remains_annotatable(name: str) -> None:
    reference = _reference(name=name)
    match = MatchedFeature(reference, _hit(reference.query_id, identity=10, length=4))

    selected, warnings = filter_matches([match], _config())

    assert selected == [match]
    assert not warnings


def test_weak_synthetic_join_does_not_veto_gene() -> None:
    gene = _reference(query_kind="nucleotide_gene")
    joined = replace(
        _reference(),
        location=CompoundLocation([SimpleLocation(0, 6), SimpleLocation(30, 36)]),
    )
    nucleotide = MatchedFeature(gene, _hit(gene.query_id, 99, 4))
    weak = MatchedFeature(joined, _hit(joined.query_id, 39, 4))
    assert filter_matches([nucleotide, weak], _config()) == ([nucleotide], [])


def test_low_identity_cds_from_another_reference_does_not_reject_the_gene() -> None:
    gene = _reference(query_kind="nucleotide_gene")
    weak = _reference()
    strong = replace(weak, record_id="second")
    matches = [
        MatchedFeature(ref, _hit(ref.query_id, identity, 4))
        for ref, identity in [(gene, 90), (weak, 39), (strong, 40)]
    ]

    selected, warnings = filter_matches(matches, _config())

    assert selected == [matches[0], matches[2]]
    assert not warnings


@pytest.mark.parametrize(
    ("name", "cds_identity", "exon_identity", "expected"),
    [
        ("atpF", 90, 40, ["gene", "cds", "exon1", "exon2"]),
        ("atpF", 90, 39, ["cds"]),
        ("atpF", 39, 90, ["exon1", "exon2"]),
        ("atpF", 39, 39, []),
        ("ycf1", 39, 90, ["gene", "cds", "exon1", "exon2"]),
        ("ycf1", 39, 39, ["gene", "cds"]),
        ("ycf15", 39, 39, ["gene", "cds"]),
    ],
)
def test_cds_and_exon_groups_are_filtered_independently(
    name: str, cds_identity: int, exon_identity: int, expected: list[str]
) -> None:
    exon = _reference(name, "protein_exon")
    evidence = {
        "gene": (_reference(name, "nucleotide_gene"), 90),
        "cds": (_reference(name), cds_identity),
        "exon1": (replace(exon, exon_number=1), 39),
        "exon2": (replace(exon, exon_number=2, record_id="second"), exon_identity),
    }
    matches = {
        label: MatchedFeature(ref, _hit(ref.query_id, identity, 4))
        for label, (ref, identity) in evidence.items()
    }

    selected, warnings = filter_matches(list(matches.values()), _config())

    assert selected == [matches[label] for label in expected]
    if "gene" in expected:
        assert not warnings
    else:
        assert warnings == [
            f"Warning: {name} has not been annotated due to low similarity with reference!"
        ]
