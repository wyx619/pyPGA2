from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

import annotation
from annotation import LocusEvidence, _translated_intron_has_stop, resolve_annotations
from config import AnnotationConfig
from hits import MatchedFeature
from models import BlastHit, ReferenceFeature, TargetSequence


def _match(reference: ReferenceFeature, start: int, end: int) -> MatchedFeature:
    return MatchedFeature(
        reference,
        BlastHit(
            query_id=reference.query_id,
            subject_id="target",
            identity=99,
            alignment_length=end - start + 1,
            mismatches=0,
            gap_opens=0,
            query_start=1,
            query_end=max(1, (end - start + 1) // 3),
            subject_start=start,
            subject_end=end,
            evalue=0,
            bitscore=100,
        ),
    )


def test_resolver_emits_cds_from_protein_evidence_once() -> None:
    coding = "ATG" + "AAA" * 8 + "TAA"
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("CCC" * 4 + coding), id="target"))
    gene = ReferenceFeature(
        name="generic",
        kind="gene",
        record_id="reference",
        location=SimpleLocation(0, len(coding), strand=1),
        sequence=Seq(coding),
        query_kind="nucleotide_gene",
        nucleotide_sequence=Seq(coding),
    )
    cds = ReferenceFeature(
        name="generic",
        kind="CDS",
        record_id="reference",
        location=SimpleLocation(0, len(coding), strand=1),
        sequence=Seq("M" * 10),
        query_kind="protein_cds",
        nucleotide_sequence=Seq(coding),
        source_feature=SeqFeature(SimpleLocation(0, len(coding), strand=1), type="CDS"),
    )
    config = AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast"))

    resolved = resolve_annotations(target, [_match(gene, 13, 42), _match(cds, 13, 42)], config)

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(12, 42, strand=1)),
        ("CDS", SimpleLocation(12, 42, strand=1)),
    ]


def test_unlinked_trans_spliced_evidence_keeps_shared_and_tail_fragments(monkeypatch) -> None:
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target"))
    tail_source = SeqFeature(
        CompoundLocation([SimpleLocation(100, 130, strand=1), SimpleLocation(200, 230, strand=1)], operator="join"),
        type="CDS",
    )
    shared = ReferenceFeature(
        name="generic-trans-spliced",
        kind="CDS",
        record_id="shared",
        location=SimpleLocation(0, 30, strand=-1),
        sequence=Seq("M" * 10),
        query_kind="protein_cds",
        nucleotide_sequence=Seq("A" * 30),
        source_feature=SeqFeature(SimpleLocation(0, 30, strand=-1), type="CDS"),
    )
    first = ReferenceFeature(
        name=shared.name,
        kind="CDS",
        record_id="tail",
        location=tail_source.location.parts[0],
        sequence=Seq("M" * 10),
        query_kind="protein_exon",
        exon_number=1,
        source_feature=tail_source,
    )
    second = ReferenceFeature(
        name=shared.name,
        kind="CDS",
        record_id="tail",
        location=tail_source.location.parts[1],
        sequence=Seq("M" * 10),
        query_kind="protein_exon",
        exon_number=2,
        source_feature=tail_source,
    )
    shared_match = _match(shared, 31, 60)
    first_match = _match(first, 101, 130)
    second_match = _match(second, 201, 230)
    evidence = LocusEvidence.from_matches(shared.name, [shared_match, first_match, second_match])
    config = AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast"), link_rps12=False)
    resolver = annotation.AnnotationResolver(target, config, warnings=[])
    shared_location = SimpleLocation(30, 60, strand=-1)
    tail_parts = [SimpleLocation(100, 130, strand=1), SimpleLocation(200, 230, strand=1)]
    monkeypatch.setattr(annotation, "recover_hsp_location", lambda match: shared_location)
    monkeypatch.setattr(annotation, "recover_spliced_cds_parts", lambda target, matches: tail_parts)

    resolved = resolver._resolve_locus(evidence)

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", shared_location),
        ("CDS", shared_location),
        ("gene", SimpleLocation(100, 230, strand=1)),
        ("CDS", CompoundLocation(tail_parts, operator="join")),
    ]
    assert not resolver.warnings


def test_redundant_cds_is_kept_with_coverage_warning_but_not_repeat_eligible(monkeypatch) -> None:
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("A" * 10 + "ATGAAAAAAA" + "A" * 90), id="target"))
    reference = ReferenceFeature(
        name="redundant",
        kind="CDS",
        record_id="reference",
        location=SimpleLocation(0, 100, strand=1),
        sequence=Seq("M" * 33),
        query_kind="protein_cds",
        nucleotide_sequence=Seq("A" * 100),
        source_feature=SeqFeature(SimpleLocation(0, 100, strand=1), type="CDS"),
    )
    match = _match(reference, 11, 20)
    config = AnnotationConfig(
        Path("reference"),
        Path("target"),
        Path("out"),
        Path("blast"),
        retain_redundant_cds=True,
    )
    warnings: list[str] = []
    resolver = annotation.AnnotationResolver(target, config, warnings=warnings)
    monkeypatch.setattr(annotation, "recover_single_exon_cds_location", lambda target, match: SimpleLocation(10, 20, strand=1))

    resolved = resolver._resolve_locus(LocusEvidence.from_matches(reference.name, [match]))

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(10, 20, strand=1)),
        ("CDS", SimpleLocation(10, 20, strand=1)),
    ]
    assert all(not feature.repeat_eligible for feature in resolved)
    assert warnings == [
        "Warning: redundant (positive no-intron PCG) need to be checked due to query coverage per annotated PCG less than 0.5!"
    ]


@pytest.mark.parametrize(
    ("length", "accepted"),
    ((147, False), (150, False), (153, True), (600, True), (601, False), (603, False)),
)
def test_qcoverage_uses_perl_strict_open_bounds(length: int, accepted: bool) -> None:
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("A" * 603), id="target"))
    config = AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast"))
    resolver = annotation.AnnotationResolver(target, config)

    assert resolver._coverage_in_range(SimpleLocation(0, length, strand=1), 300) is accepted


def test_spliced_cds_rejects_exons_separated_by_legacy_limit(monkeypatch) -> None:
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("A" * 10_000), id="target"))
    source = SeqFeature(
        CompoundLocation([SimpleLocation(0, 30, strand=1), SimpleLocation(100, 130, strand=1)], operator="join"),
        type="CDS",
    )
    references = [
        ReferenceFeature("far", "CDS", "reference", part, Seq("M" * 10), "protein_exon", exon_number=index, source_feature=source)
        for index, part in enumerate(source.location.parts, start=1)
    ]
    evidence = LocusEvidence.from_matches("far", [_match(reference, 101, 130) for reference in references])
    resolver = annotation.AnnotationResolver(target, AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")), warnings=[])
    monkeypatch.setattr(
        annotation,
        "recover_spliced_cds_parts",
        lambda *args, **kwargs: [SimpleLocation(100, 130, strand=1), SimpleLocation(4_100, 4_130, strand=1)],
    )

    assert resolver._resolve_locus(evidence) == []
    assert resolver.warnings == ["Warning: far (positive one-intron PCG) has not been annotated due to two far exons!"]


def test_negative_intron_without_stop_is_classified_as_lost() -> None:
    first = SimpleLocation(20, 30, strand=-1)
    second = SimpleLocation(10, 15, strand=-1)

    assert not _translated_intron_has_stop("A" * 40, first, second)
    assert _translated_intron_has_stop("A" * 15 + "ATTA" + "A" * 21, first, second)



