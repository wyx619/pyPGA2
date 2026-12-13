from pathlib import Path

import pytest
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from coding import (
    _SplicedCdsRecovery,
    _terminal_anchor_start,
    _trailing_anchor,
    recover_exon_location,
    recover_nucleotide_location,
    recover_single_exon_cds_location,
    recover_spliced_cds_parts,
)
from hits import MatchedFeature
from models import BlastHit, ReferenceFeature, TargetSequence


def test_trailing_anchor_keeps_the_final_nine_mer() -> None:
    assert _trailing_anchor("ABCDEFGHIJK", 9, 9) == "CDEFGHIJK"


@pytest.mark.parametrize("direction", [-1, 1])
def test_terminal_anchor_search_uses_the_full_translated_window(direction: int) -> None:
    window = "G" + "MKTA" + "G" * 16
    assert (
        _terminal_anchor_start(window, "LMKTA", direction=direction, origin=120)
        == 120 + direction * (20 + 1) * 3
    )
    # Perl uses a strict upper bound, excluding the very first residue.
    assert (
        _terminal_anchor_start(window[1:], "MKTA", direction=direction, origin=120)
        is None
    )


def _match(
    target: TargetSequence,
    *,
    subject_start: int,
    subject_end: int,
    query_start: int = 1,
    name: str = "generic_cds",
    nucleotide_sequence: str | None = None,
) -> MatchedFeature:
    reference = ReferenceFeature(
        name=name,
        kind="CDS",
        record_id="reference",
        location=SimpleLocation(0, 30, strand=1),
        sequence=Seq("M" * 10),
        query_kind="protein_cds",
        nucleotide_sequence=Seq(nucleotide_sequence)
        if nucleotide_sequence is not None
        else None,
        source_feature=SeqFeature(SimpleLocation(0, 30, strand=1), type="CDS"),
    )
    alignment_length = abs(subject_end - subject_start) + 1
    hit = BlastHit(
        query_id=reference.query_id,
        subject_id=target.name,
        identity=99.0,
        alignment_length=alignment_length,
        mismatches=0,
        gap_opens=0,
        query_start=query_start,
        query_end=query_start + alignment_length // 3 - 1,
        subject_start=subject_start,
        subject_end=subject_end,
        evalue=0.0,
        bitscore=100.0,
    )
    return MatchedFeature(reference, hit)


def test_preserves_a_complete_forward_protein_hsp() -> None:
    coding = "ATG" + "AAA" * 8 + "TAA"
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("CCC" * 4 + coding), id="target")
    )
    match = _match(
        target,
        subject_start=13,
        subject_end=12 + len(coding),
        nucleotide_sequence=coding,
    )

    location = recover_single_exon_cds_location(target, match)

    assert location == SimpleLocation(12, 12 + len(coding), strand=1)


def test_preserves_a_complete_reverse_protein_hsp() -> None:
    coding = "ATG" + "AAA" * 8 + "TAA"
    feature_start = 10
    feature_end = feature_start + len(coding)
    target = TargetSequence(
        Path("target.fasta"),
        SeqRecord(
            Seq(
                "C" * feature_start + str(Seq(coding).reverse_complement()) + "CCC" * 4
            ),
            id="target",
        ),
    )
    match = _match(
        target,
        subject_start=feature_end,
        subject_end=feature_start + 1,
        nucleotide_sequence=coding,
    )

    location = recover_single_exon_cds_location(target, match)

    assert location == SimpleLocation(feature_start, feature_end, strand=-1)


def test_recovers_reverse_cds_terminus_after_an_incomplete_protein_hsp() -> None:
    reference_coding = "ATG" + "AAA" * 98 + "TAA"
    target_coding = reference_coding[:-3] + "CAA" + "TAA"
    coding_oriented_target = "TAA" * 20 + target_coding + "CCC" * 20
    target = TargetSequence(
        Path("target.fasta"),
        SeqRecord(Seq(coding_oriented_target).reverse_complement(), id="target"),
    )
    match = _match(
        target,
        subject_start=363,
        subject_end=67,
        nucleotide_sequence=reference_coding,
    )

    location = recover_single_exon_cds_location(target, match)

    assert location == SimpleLocation(60, 363, strand=-1)


def test_recovers_missing_terminal_exon_from_outer_gene_boundary() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 2000), id="target")
    )
    exon = ReferenceFeature(
        name="petB",
        kind="CDS",
        record_id="reference",
        location=SimpleLocation(0, 642, strand=1),
        sequence=Seq("M" * 214),
        query_kind="protein_exon",
        exon_number=2,
        nucleotide_sequence=Seq("N" * 642),
    )
    location = recover_exon_location(
        target,
        None,
        reference=exon,
        outer_location=SimpleLocation(452, 1881, strand=1),
    )

    assert location == SimpleLocation(1240, 1882, strand=1)


def test_rejects_noncanonical_hsp_when_the_perl_terminal_scan_has_no_stop() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("CCC" * 300), id="target")
    )
    match = _match(target, subject_start=301, subject_end=360)

    warnings: list[str] = []
    assert recover_single_exon_cds_location(target, match, warn=warnings.append) is None
    assert not warnings


@pytest.mark.parametrize("direction", ["positive", "negative"])
def test_internal_stop_rejects_single_exon_and_warns_once(direction: str) -> None:
    coding = "ATG" + "AAA" * 8 + "TAG" + "AAA" * 14 + "TAA"
    sequence = Seq("CCC" * 20 + coding + "CCC" * 20)
    start, end = 61, 60 + len(coding)
    if direction == "negative":
        sequence = sequence.reverse_complement()
        start, end = end, start
    target = TargetSequence(Path("target.fasta"), SeqRecord(sequence, id="target"))
    match = _match(target, subject_start=start, subject_end=end, name="chlN")
    warnings: list[str] = []

    assert recover_single_exon_cds_location(target, match, warn=warnings.append) is None
    expected = (
        f"Warning: chlN ({direction} no-intron PCG) has not been annotated "
        "due to internal stop codon!"
    )
    assert warnings == [expected]


def test_repetitive_alignment_does_not_count_all_optimal_paths() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 10_000), id="target")
    )
    match = _match(
        target,
        subject_start=5_000,
        subject_end=5_029,
        nucleotide_sequence="A" * 30,
    )

    location = recover_nucleotide_location(target, match)

    assert int(location.start) >= 0
    assert int(location.end) <= len(target.sequence)


def test_missing_exon_uses_oriented_hsp_when_gene_boundary_is_unavailable() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target")
    )
    source_location = CompoundLocation(
        [SimpleLocation(0, 30, strand=1), SimpleLocation(100, 130, strand=1)],
        operator="join",
    )
    reference = ReferenceFeature(
        name="petB",
        kind="CDS",
        record_id="reference",
        location=source_location.parts[0],
        sequence=Seq("M" * 10),
        query_kind="protein_exon",
        nucleotide_sequence=Seq("A" * 30),
        exon_number=1,
        source_feature=SeqFeature(source_location, type="CDS"),
    )
    match = MatchedFeature(
        reference,
        BlastHit(
            reference.query_id, "target", 99.0, 30, 0, 0, 1, 10, 20, 49, 0.0, 100.0
        ),
    )

    parts = recover_spliced_cds_parts(target, [match])

    assert parts == [SimpleLocation(19, 49, strand=1), SimpleLocation(20, 50, strand=1)]


def test_phase_branch_requires_a_complete_coding_sequence() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("ATGAAATAA"), id="target")
    )
    recovery = _SplicedCdsRecovery(target, (), {}, None)

    assert recovery._is_complete_cds([SimpleLocation(0, 9, strand=1)])
    assert not recovery._is_complete_cds([SimpleLocation(0, 6, strand=1)])


@pytest.mark.parametrize("strand", [1, -1])
def test_spliced_cds_keeps_the_first_terminal_stop(strand: int) -> None:
    sequence = Seq("ATGAAA" + "CCC" * 11 + "AAATAA" + "TAG")
    if strand == 1:
        first = SimpleLocation(0, 6, strand=1)
        partial = SimpleLocation(39, 42, strand=1)
        terminal = SimpleLocation(39, 45, strand=1)
    else:
        sequence = sequence.reverse_complement()
        first = SimpleLocation(42, 48, strand=-1)
        partial = SimpleLocation(6, 9, strand=-1)
        terminal = SimpleLocation(3, 9, strand=-1)
    target = TargetSequence(Path("target.fasta"), SeqRecord(sequence, id="target"))
    matches = {}
    for number, part in enumerate((first, terminal), start=1):
        start, end = int(part.start) + 1, int(part.end)
        if strand == -1:
            start, end = end, start
        matches[number] = _match(target, subject_start=start, subject_end=end)
    recovery = _SplicedCdsRecovery(target, (first, terminal), matches, None)

    assert recovery._restore_terminal_boundary([first, partial]) == [first, terminal]
    assert recovery._restore_terminal_boundary([first, terminal]) == [first, terminal]


def test_negative_phase_one_uses_the_nucleotide_gene_terminal_anchor() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 2_000), id="target")
    )
    source = (
        SimpleLocation(1_000, 1_145, strand=-1),
        SimpleLocation(500, 910, strand=-1),
    )
    first = _match(target, subject_start=1_451, subject_end=1_308)
    second = _match(target, subject_start=1_047, subject_end=658, query_start=7)
    recovery = _SplicedCdsRecovery(
        target,
        source,
        {1: first, 2: second},
        SimpleLocation(657, 1_237, strand=-1),
    )

    parts = recovery._restore_negative_phase_one_terminal(
        [SimpleLocation(1_306, 1_451, strand=-1), SimpleLocation(597, 1_067, strand=-1)]
    )

    assert parts == [
        SimpleLocation(1_306, 1_451, strand=-1),
        SimpleLocation(657, 1_067, strand=-1),
    ]
