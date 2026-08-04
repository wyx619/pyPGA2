from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import SimpleLocation

from config import AnnotationConfig
from hits import MatchedFeature, filter_matches, select_best_hits
from models import BlastHit, ReferenceFeature


def _reference(name: str = "psbA", query_kind: str = "protein_cds") -> ReferenceFeature:
    return ReferenceFeature(
        name=name,
        kind="CDS",
        record_id="reference",
        location=SimpleLocation(0, 12, strand=1),
        sequence=Seq("MPEP"),
        query_kind=query_kind,  # type: ignore[arg-type]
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


def test_ycf_low_identity_remains_annotatable() -> None:
    reference = _reference(name="ycf1")
    match = MatchedFeature(reference, _hit(reference.query_id, identity=10, length=4))

    selected, warnings = filter_matches([match], _config())

    assert selected == [match]
    assert not warnings
