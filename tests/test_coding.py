from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from coding import recover_single_exon_cds_location, recover_spliced_cds_parts
from hits import MatchedFeature
from models import BlastHit, ReferenceFeature, TargetSequence
from pga_io import read_targets
from reference import load_reference_features

PROJECT_DIR = Path(__file__).resolve().parents[1]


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
        nucleotide_sequence=Seq(nucleotide_sequence) if nucleotide_sequence is not None else None,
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
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("CCC" * 4 + coding), id="target"))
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
        SeqRecord(Seq("C" * feature_start + str(Seq(coding).reverse_complement()) + "CCC" * 4), id="target"),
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


def test_recovers_missing_short_first_exon_from_outer_gene_boundary() -> None:
    fixture = PROJECT_DIR / "validation" / "edge_cases" / "short_missing_exon"
    target = read_targets(fixture / "target")[0]
    exon = next(
        feature
        for feature in load_reference_features(fixture / "reference")
        if feature.query_kind == "protein_exon" and feature.exon_number == 2
    )
    match = MatchedFeature(
        exon,
        BlastHit(
            query_id=exon.query_id,
            subject_id=target.name,
            identity=100.0,
            alignment_length=642,
            mismatches=0,
            gap_opens=0,
            query_start=1,
            query_end=len(exon.sequence),
            subject_start=1240,
            subject_end=1881,
            evalue=0.0,
            bitscore=100.0,
        ),
    )

    parts = recover_spliced_cds_parts(
        target,
        [match],
        outer_location=SimpleLocation(452, 1881, strand=1),
    )

    assert parts == [SimpleLocation(452, 458, strand=1), SimpleLocation(1239, 1881, strand=1)]


def test_rejects_noncanonical_hsp_when_the_perl_terminal_scan_has_no_stop() -> None:
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq("CCC" * 300), id="target"))
    match = _match(target, subject_start=301, subject_end=360)

    assert recover_single_exon_cds_location(target, match) is None


@pytest.mark.parametrize(
    ("subject_start", "subject_end", "expected"),
    [
        (59408, 60226, SimpleLocation(58780, 60244, strand=1)),
        (51895, 51206, SimpleLocation(51205, 51886, strand=-1)),
        (65215, 65129, SimpleLocation(65092, 65236, strand=-1)),
        (129918, 126085, SimpleLocation(126075, 131802, strand=-1)),
    ],
)
def test_ports_perl_fixed_window_recovery_for_internal_protein_hsps(
    subject_start: int,
    subject_end: int,
    expected: SimpleLocation,
) -> None:
    record = SeqIO.read(PROJECT_DIR / "validation" / "angiosperms" / "target" / "Rosa_roxburghii.fasta", "fasta")
    target = TargetSequence(PROJECT_DIR / "target.fasta", record)
    match = _match(target, subject_start=subject_start, subject_end=subject_end)

    assert recover_single_exon_cds_location(target, match) == expected



