from dataclasses import replace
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


def _vote(
    record: str, start: int, identity: float, name: str = "generic"
) -> MatchedFeature:
    ref = ReferenceFeature(
        name,
        "CDS",
        record,
        SimpleLocation(0, 90, strand=1),
        Seq("M" * 30),
        "protein_cds",
    )
    match = _match(ref, start, start + 89)
    return replace(match, hit=replace(match.hit, identity=identity))


def test_consensus_separates_reference_anchor_from_coordinate_support() -> None:
    best = _vote("A", 101, 99)
    votes = [best, _vote("B", 104, 91), _vote("C", 104, 89)]
    for order in (votes, votes[::-1]):
        (selected,) = LocusEvidence.from_matches("generic", order).protein_matches
        assert selected.reference == best.reference
        assert selected.hit.subject_interval == (104, 193)


def test_tied_votes_are_stable_and_repeat_copies_do_not_outvote_a_reference() -> None:
    best = _vote("A", 101, 99)
    other = _vote("B", 104, 95)
    copy = replace(other, reference=replace(other.reference, source_order=2))
    for order in ([other, copy, best], [best, copy, other]):
        assert LocusEvidence.from_matches("generic", order).protein_matches == (best,)


@pytest.mark.parametrize(
    ("name", "number", "ordered"),
    [
        ("clpP", 3, True),
        ("ycf3", 3, True),
        ("rps12", 2, True),
        ("other", 3, False),
        ("clpP", 2, False),
    ],
)
@pytest.mark.parametrize("strand", [-1, 1])
def test_coding_order_is_limited_to_legacy_splice_layouts(
    name: str, number: int, ordered: bool, strand: int
) -> None:
    votes = []
    for record, start in (("A", 201), ("B", 201), ("C", 201 - strand * 3)):
        match = _vote(record, start, 95, name)
        ref = replace(match.reference, query_kind="protein_exon", exon_number=number)
        votes.append(
            MatchedFeature(
                ref,
                replace(
                    match.hit, query_id=ref.query_id, subject_end=start + strand * 89
                ),
            )
        )
    (chosen,) = LocusEvidence.from_matches(name, votes).matches
    assert chosen.hit.subject_start == (201 - strand * 3 if ordered else 201)


def test_resolver_emits_cds_from_protein_evidence_once() -> None:
    coding = "ATG" + "AAA" * 8 + "TAA"
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("CCC" * 4 + coding), id="target")
    )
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
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("out"), Path("blast")
    )

    resolved = resolve_annotations(
        target, [_match(gene, 13, 42), _match(cds, 13, 42)], config
    )

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(12, 42, strand=1)),
        ("CDS", SimpleLocation(12, 42, strand=1)),
    ]


def test_unlinked_trans_spliced_evidence_keeps_shared_and_tail_fragments(
    monkeypatch,
) -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target")
    )
    tail_source = SeqFeature(
        CompoundLocation(
            [SimpleLocation(100, 130, strand=1), SimpleLocation(200, 230, strand=1)],
            operator="join",
        ),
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
    evidence = LocusEvidence.from_matches(
        shared.name, [shared_match, first_match, second_match]
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("out"), Path("blast"), link_rps12=False
    )
    resolver = annotation.AnnotationResolver(target, config, warnings=[])
    shared_location = SimpleLocation(30, 60, strand=-1)
    tail_parts = [
        SimpleLocation(100, 130, strand=1),
        SimpleLocation(200, 230, strand=1),
    ]
    monkeypatch.setattr(
        annotation, "recover_hsp_location", lambda match: shared_location
    )
    monkeypatch.setattr(
        annotation, "recover_spliced_cds_parts", lambda target, matches: tail_parts
    )

    resolved = resolver._resolve_locus(evidence)

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", shared_location),
        ("CDS", shared_location),
        ("gene", SimpleLocation(100, 230, strand=1)),
        ("CDS", CompoundLocation(tail_parts, operator="join")),
    ]
    assert not resolver.warnings


def test_redundant_cds_is_kept_with_coverage_warning_but_not_repeat_eligible(
    monkeypatch,
) -> None:
    target = TargetSequence(
        Path("target.fasta"),
        SeqRecord(Seq("A" * 10 + "ATGAAAAAAA" + "A" * 90), id="target"),
    )
    reference = ReferenceFeature(
        name="redundant",
        kind="CDS",
        record_id="reference",
        location=SimpleLocation(0, 200, strand=1),
        sequence=Seq("M" * 66),
        query_kind="protein_cds",
        nucleotide_sequence=Seq("A" * 200),
        source_feature=SeqFeature(SimpleLocation(0, 200, strand=1), type="CDS"),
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
    monkeypatch.setattr(
        annotation,
        "recover_single_exon_cds_location",
        lambda target, match, *, warn: SimpleLocation(10, 80, strand=1),
    )

    resolved = resolver._resolve_locus(
        LocusEvidence.from_matches(reference.name, [match])
    )

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(10, 80, strand=1)),
        ("CDS", SimpleLocation(10, 80, strand=1)),
    ]
    assert all(not feature.repeat_eligible for feature in resolved)
    assert warnings == [
        "Warning: redundant (positive no-intron PCG) need to be checked due to query coverage per annotated PCG less than 0.5!"
    ]


def test_short_single_cds_is_not_annotated(monkeypatch) -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 100), id="target")
    )
    reference = ReferenceFeature(
        "short",
        "CDS",
        "reference",
        SimpleLocation(0, 90, strand=1),
        Seq("M" * 30),
        "protein_cds",
        nucleotide_sequence=Seq("A" * 90),
        source_feature=SeqFeature(SimpleLocation(0, 90, strand=1), type="CDS"),
    )
    warnings: list[str] = []
    resolver = annotation.AnnotationResolver(
        target,
        AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")),
        warnings=warnings,
    )
    monkeypatch.setattr(
        annotation,
        "recover_single_exon_cds_location",
        lambda target, match, *, warn: SimpleLocation(10, 58, strand=1),
    )

    assert (
        resolver._resolve_locus(
            LocusEvidence.from_matches("short", [_match(reference, 11, 58)])
        )
        == []
    )
    assert warnings == [
        "Warning: short (positive no-intron PCG) has not been annotated due to short length!"
    ]


@pytest.mark.parametrize(
    ("length", "accepted"),
    ((147, False), (150, False), (153, True), (600, True), (601, False), (603, False)),
)
def test_qcoverage_uses_perl_strict_open_bounds(length: int, accepted: bool) -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 603), id="target")
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("out"), Path("blast")
    )
    resolver = annotation.AnnotationResolver(target, config)

    assert (
        resolver._coverage_in_range(SimpleLocation(0, length, strand=1), 300)
        is accepted
    )


@pytest.mark.parametrize("strand, shift", [(1, 0), (-1, 2)])
def test_distant_three_exons_keep_middle_with_legacy_phase(strand, shift):
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("A" * 5000)))
    source = SeqFeature(
        CompoundLocation(
            [
                SimpleLocation(0, 31, strand=1),
                SimpleLocation(100, 130, strand=1),
                SimpleLocation(200, 229, strand=1),
            ]
        ),
        type="CDS",
    )
    matches = []
    for i, part in enumerate(source.location.parts, 1):
        ref = ReferenceFeature(
            "far",
            "CDS",
            "reference",
            part,
            Seq("M" * 10),
            "protein_exon",
            exon_number=i,
            source_feature=source,
        )
        start = 2001 + strand * (i - 2) * 1900
        match = _match(ref, start, start + 29)
        if strand < 0:
            match = replace(
                match,
                hit=replace(match.hit, subject_start=start + 29, subject_end=start),
            )
        matches.append(match)
    resolver = annotation.AnnotationResolver(
        target,
        AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")),
        warnings=[],
    )
    result = resolver._resolve_locus(LocusEvidence.from_matches("far", matches))
    expected = SimpleLocation(2000, 2030 + shift, strand=strand)
    assert [(item.feature_type, item.location) for item in result] == [
        ("gene", expected),
        ("CDS", expected),
    ]


def test_spliced_cds_rejects_exons_separated_by_legacy_limit(monkeypatch) -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 10_000), id="target")
    )
    source = SeqFeature(
        CompoundLocation(
            [SimpleLocation(0, 30, strand=1), SimpleLocation(100, 130, strand=1)],
            operator="join",
        ),
        type="CDS",
    )
    references = [
        ReferenceFeature(
            "far",
            "CDS",
            "reference",
            part,
            Seq("M" * 10),
            "protein_exon",
            exon_number=index,
            source_feature=source,
        )
        for index, part in enumerate(source.location.parts, start=1)
    ]
    evidence = LocusEvidence.from_matches(
        "far", [_match(reference, 101, 130) for reference in references]
    )
    resolver = annotation.AnnotationResolver(
        target,
        AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")),
        warnings=[],
    )
    monkeypatch.setattr(
        annotation,
        "recover_spliced_cds_parts",
        lambda *args, **kwargs: [
            SimpleLocation(100, 130, strand=1),
            SimpleLocation(4_100, 4_130, strand=1),
        ],
    )

    assert resolver._resolve_locus(evidence) == []
    assert resolver.warnings == [
        "Warning: far (positive one-intron PCG) has not been annotated due to two far exons!"
    ]


def test_negative_intron_without_stop_is_classified_as_lost() -> None:
    first = SimpleLocation(20, 30, strand=-1)
    second = SimpleLocation(10, 15, strand=-1)

    assert not _translated_intron_has_stop("A" * 40, first, second)
    assert _translated_intron_has_stop("A" * 15 + "ATTA" + "A" * 21, first, second)


def test_spliced_cds_with_a_missing_long_exon_keeps_only_observed_evidence() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 1_000), id="target")
    )
    source = SeqFeature(
        CompoundLocation(
            [
                SimpleLocation(0, 30, strand=1),
                SimpleLocation(100, 130, strand=1),
                SimpleLocation(200, 300, strand=1),
            ],
            operator="join",
        ),
        type="CDS",
    )
    observed = ReferenceFeature(
        "generic",
        "CDS",
        "reference",
        source.location.parts[0],
        Seq("M" * 10),
        "protein_exon",
        exon_number=1,
        source_feature=source,
    )
    second = ReferenceFeature(
        "generic",
        "CDS",
        "reference",
        source.location.parts[1],
        Seq("M" * 10),
        "protein_exon",
        exon_number=2,
        source_feature=source,
    )
    resolver = annotation.AnnotationResolver(
        target,
        AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")),
    )

    resolved = resolver._resolve_locus(
        LocusEvidence.from_matches(
            "generic", [_match(observed, 101, 130), _match(second, 201, 260)]
        )
    )

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(200, 260, strand=1)),
        ("CDS", SimpleLocation(200, 260, strand=1)),
    ]


def test_missing_short_first_exon_uses_gene_and_second_exon_reading_frames() -> None:
    sequence = list("C" * 600)
    sequence[99:102] = "ATG"
    sequence[414:417] = "TAA"
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("".join(sequence)), id="target")
    )
    source = SeqFeature(
        CompoundLocation(
            [SimpleLocation(0, 40, strand=1), SimpleLocation(100, 297, strand=1)],
            operator="join",
        ),
        type="CDS",
    )
    gene = ReferenceFeature(
        "generic",
        "gene",
        "reference",
        SimpleLocation(0, 500, strand=1),
        Seq("A" * 500),
        "nucleotide_gene",
        nucleotide_sequence=Seq("A" * 500),
    )
    second = ReferenceFeature(
        "generic",
        "CDS",
        "reference",
        source.location.parts[1],
        Seq("M" * 65),
        "protein_exon",
        exon_number=2,
        nucleotide_sequence=Seq("A" * 197),
        source_feature=source,
    )
    resolver = annotation.AnnotationResolver(
        target,
        AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")),
    )

    resolved = resolver._resolve_locus(
        LocusEvidence.from_matches(
            "generic", [_match(gene, 103, 500), _match(second, 400, 537)]
        )
    )

    parts = [SimpleLocation(99, 143, strand=1), SimpleLocation(397, 417, strand=1)]
    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(99, 417, strand=1)),
        ("CDS", CompoundLocation(parts, operator="join")),
    ]


def test_reverse_trna_start_at_last_base_has_no_empty_origin_part():
    sequence = Seq("A" * 100 + "GTACCGATAC" + "C" * 50 + "TCGTAGCAGT")
    target = TargetSequence(Path("target.fasta"), SeqRecord(sequence))
    location = SimpleLocation(100, 170, strand=-1)
    ref = ReferenceFeature(
        "rna", "tRNA", "ref", location, location.extract(sequence), "nucleotide_gene"
    )
    match = _match(ref, 101, 170)
    match = replace(match, hit=replace(match.hit, subject_start=170, subject_end=101))
    assert annotation.recover_trna_location(target, match) == location


def test_spliced_rna_uses_gene_boundary_when_exon_hsps_conflict() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 1_000), id="target")
    )
    source = SeqFeature(
        CompoundLocation(
            [SimpleLocation(0, 35, strand=1), SimpleLocation(100, 150, strand=1)],
            operator="join",
        ),
        type="tRNA",
    )
    gene = ReferenceFeature(
        "trnX-AAA",
        "gene",
        "reference",
        SimpleLocation(0, 559, strand=1),
        Seq("A" * 559),
        "nucleotide_gene",
        nucleotide_sequence=Seq("A" * 559),
    )
    exons = [
        ReferenceFeature(
            "trnX-AAA",
            "tRNA",
            "reference",
            part,
            Seq("A" * (int(part.end) - int(part.start))),
            "nucleotide_rna",
            exon_number=index,
            nucleotide_sequence=Seq("A" * (int(part.end) - int(part.start))),
            source_feature=source,
        )
        for index, part in enumerate(source.location.parts, start=1)
    ]
    first = MatchedFeature(
        exons[0],
        BlastHit(exons[0].query_id, "target", 99, 11, 0, 0, 13, 23, 375, 365, 0, 100),
    )
    second = MatchedFeature(
        exons[1],
        BlastHit(exons[1].query_id, "target", 99, 50, 0, 0, 1, 50, 391, 440, 0, 100),
    )
    warnings: list[str] = []
    resolver = annotation.AnnotationResolver(
        target,
        AnnotationConfig(Path("reference"), Path("target"), Path("out"), Path("blast")),
        warnings=warnings,
    )
    resolved = resolver._resolve_locus(
        LocusEvidence.from_matches("trnX-AAA", [_match(gene, 20, 440), first, second])
    )

    assert [(feature.feature_type, feature.location) for feature in resolved] == [
        ("gene", SimpleLocation(19, 440, strand=1)),
        (
            "tRNA",
            CompoundLocation(
                [SimpleLocation(19, 57, strand=1), SimpleLocation(402, 440, strand=1)],
                operator="join",
            ),
        ),
    ]
    assert warnings == [
        "Warning: trnX-AAA (positive one-intron tRNA) must be checked due to non-identical boundary with reference!"
    ]
