from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from coding import recover_exon_location
from config import AnnotationConfig
from hits import MatchedFeature
from ir import InvertedRepeat
from models import BlastHit, ReferenceFeature, TargetSequence
from reconstruct import reconstruct_record
from writer import write_annotation


def _hit(query: str, start: int, end: int, strand: int = 1) -> BlastHit:
    if strand < 0:
        subject_start, subject_end = end, start
    else:
        subject_start, subject_end = start, end
    return BlastHit(
        query,
        "target",
        99,
        end - start,
        0,
        0,
        1,
        end - start,
        subject_start,
        subject_end,
        0.0,
        100.0,
    )


def _reference(
    name: str,
    query_kind: str,
    sequence: str,
    location: object,
    *,
    exon_number: int | None = None,
    kind: str = "CDS",
) -> ReferenceFeature:
    return ReferenceFeature(
        name=name,
        kind=kind,  # type: ignore[arg-type]
        record_id="reference",
        location=location,
        sequence=Seq(sequence),
        query_kind=query_kind,  # type: ignore[arg-type]
        exon_number=exon_number,
    )


def test_reconstructs_simple_cds_and_round_trips_genbank(tmp_path: Path) -> None:
    coding = "ATG" + "AAA" * 15 + "TAA"
    sequence = "A" * 79 + str(Seq(coding).reverse_complement()) + "A" * 70
    target = TargetSequence(
        tmp_path / "target.fasta", SeqRecord(Seq(sequence), id="target")
    )
    gene = _reference(
        "atpA", "nucleotide_gene", "A" * 50, SimpleLocation(0, 50, strand=-1)
    )
    cds = _reference("atpA", "protein_cds", "M" * 16, SimpleLocation(0, 48, strand=-1))
    config = AnnotationConfig(
        Path("reference"),
        Path("target"),
        tmp_path / "out",
        Path("blast"),
        retain_redundant_cds=True,
    )

    result = reconstruct_record(
        target,
        [
            MatchedFeature(gene, _hit(gene.query_id, 80, 130, -1)),
            MatchedFeature(cds, _hit(cds.query_id, 80, 130, -1)),
        ],
        config,
    )
    output = tmp_path / "out" / "target.gb"
    write_annotation(result, output)
    record = SeqIO.read(output, "genbank")

    assert record.annotations["topology"] == "circular"
    assert record.features[0].location.strand == 1
    assert record.features[0].qualifiers["note"] == [
        "Annotation Method :: PGA-Plastid Genome Annotator"
    ]
    assert [
        (feature.type, feature.qualifiers.get("gene"))
        for feature in record.features[1:]
    ] == [
        ("gene", ["atpA"]),
        ("CDS", ["atpA"]),
    ]
    assert record.features[-1].qualifiers["product"] == [
        "ATP synthase CF1 alpha subunit"
    ]
    assert int(record.features[-1].location.start) == 79
    assert int(record.features[-1].location.end) == 130
    assert record.features[-1].location.strand == -1


def test_reconstruct_preserves_genbank_target_metadata_but_replaces_old_features(
    tmp_path: Path,
) -> None:
    notes = ["Annotation Method :: PGA-Plastid Genome Annotator", "Original note"]
    input_record = SeqRecord(
        Seq("A" * 90), id="MN123456.1", name="MN123456", description="A plastome record"
    )
    input_record.annotations.update(
        {
            "accession": "MN123456",
            "source": "Rosa example",
            "organism": "Rosa example",
            "taxonomy": ["Eukaryota", "Viridiplantae"],
        }
    )
    target = TargetSequence(
        tmp_path / "target.gb",
        input_record,
        source_qualifiers={
            "organism": ["Rosa example"],
            "country": ["China: Shandong"],
            "note": notes.copy(),
        },
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), tmp_path / "out", Path("blast")
    )

    result = reconstruct_record(target, [], config)
    output = tmp_path / "out" / "target.gb"
    write_annotation(result, output)
    record = SeqIO.read(output, "genbank")

    assert record.description == "A plastome record"
    assert record.annotations["accessions"] == ["MN123456"]
    assert record.annotations["source"] == "Rosa example"
    assert record.annotations["organism"] == "Rosa example"
    assert record.annotations["taxonomy"] == ["Eukaryota", "Viridiplantae"]
    assert [feature.type for feature in record.features] == ["source"]
    assert record.features[0].qualifiers["country"] == ["China: Shandong"]
    assert record.features[0].qualifiers["note"] == notes


def test_reconstructs_compound_protein_exons() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target")
    )
    parent_location = CompoundLocation(
        [SimpleLocation(200, 220, strand=-1), SimpleLocation(150, 180, strand=-1)],
        operator="join",
    )
    first = _reference(
        "clpP", "protein_exon", "M" * 6, parent_location.parts[0], exon_number=1
    )
    second = _reference(
        "clpP", "protein_exon", "M" * 10, parent_location.parts[1], exon_number=2
    )
    first = ReferenceFeature(
        name=first.name,
        kind=first.kind,
        record_id=first.record_id,
        location=first.location,
        sequence=first.sequence,
        query_kind=first.query_kind,
        exon_number=first.exon_number,
        source_feature=SeqFeature(location=parent_location, type="CDS"),
    )
    second = ReferenceFeature(
        name=second.name,
        kind=second.kind,
        record_id=second.record_id,
        location=second.location,
        sequence=second.sequence,
        query_kind=second.query_kind,
        exon_number=second.exon_number,
        source_feature=SeqFeature(location=parent_location, type="CDS"),
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("gb"), Path("blast")
    )

    result = reconstruct_record(
        target,
        [
            MatchedFeature(first, _hit(first.query_id, 210, 220, -1)),
            MatchedFeature(second, _hit(second.query_id, 150, 180, -1)),
        ],
        config,
    )

    cds = next(feature for feature in result.record.features if feature.type == "CDS")
    assert isinstance(cds.location, CompoundLocation)
    assert len(cds.location.parts) == 2


def test_recovers_missing_negative_first_exon_with_full_half_open_length() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 200), id="target")
    )
    outer = SimpleLocation(40, 100, strand=-1)
    reference = type(
        "MissingExon",
        (),
        {
            "exon_number": 1,
            "sequence": Seq("N" * 9),
            "nucleotide_sequence": Seq("N" * 9),
        },
    )()

    location = recover_exon_location(
        target, None, reference=reference, outer_location=outer
    )

    assert location == SimpleLocation(91, 100, strand=-1)


def test_recovers_missing_short_compound_exon_from_outer_gene_boundary() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target")
    )
    parent = CompoundLocation(
        [SimpleLocation(20, 27, strand=1), SimpleLocation(100, 130, strand=1)],
        operator="join",
    )
    source = SeqFeature(parent, type="CDS")
    gene = ReferenceFeature(
        name="petB",
        kind="gene",
        record_id="reference",
        location=SimpleLocation(20, 130, strand=1),
        sequence=Seq("A" * 110),
        query_kind="nucleotide_gene",
    )
    second = ReferenceFeature(
        name="petB",
        kind="CDS",
        record_id="reference",
        location=parent.parts[1],
        sequence=Seq("M" * 10),
        nucleotide_sequence=Seq("A" * 30),
        query_kind="protein_exon",
        exon_number=2,
        source_feature=source,
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("gb"), Path("blast")
    )

    result = reconstruct_record(
        target,
        [
            MatchedFeature(gene, _hit(gene.query_id, 21, 130)),
            MatchedFeature(second, _hit(second.query_id, 101, 130)),
        ],
        config,
    )

    cds = next(feature for feature in result.record.features if feature.type == "CDS")
    assert cds.location == CompoundLocation(
        [SimpleLocation(20, 27, strand=1), SimpleLocation(100, 130, strand=1)],
        operator="join",
    )


def test_collapses_lost_one_intron_cds_and_records_warning() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target")
    )
    parent = CompoundLocation(
        [SimpleLocation(50, 80, strand=-1), SimpleLocation(20, 50, strand=-1)],
        operator="join",
    )
    source = SeqFeature(parent, type="CDS")
    first = ReferenceFeature(
        name="atpF",
        kind="CDS",
        record_id="reference",
        location=parent.parts[0],
        sequence=Seq("M" * 10),
        nucleotide_sequence=Seq("A" * 30),
        query_kind="protein_exon",
        exon_number=1,
        source_feature=source,
    )
    second = ReferenceFeature(
        name="atpF",
        kind="CDS",
        record_id="reference",
        location=parent.parts[1],
        sequence=Seq("M" * 10),
        nucleotide_sequence=Seq("A" * 30),
        query_kind="protein_exon",
        exon_number=2,
        source_feature=source,
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("gb"), Path("blast")
    )
    warnings: list[str] = []

    result = reconstruct_record(
        target,
        [
            MatchedFeature(first, _hit(first.query_id, 51, 80, -1)),
            MatchedFeature(second, _hit(second.query_id, 21, 50, -1)),
        ],
        config,
        warnings=warnings,
    )

    cds = next(feature for feature in result.record.features if feature.type == "CDS")
    assert cds.location == SimpleLocation(20, 80, strand=-1)
    assert warnings == ["Warning: atpF (negative one-intron PCG) lost intron!"]


def test_reconstructs_repeat_regions_and_mirrors_features() -> None:
    first_repeat = "ACGTTGCATGCATCGATCGAA"
    sequence = (
        "A" * 9
        + first_repeat
        + "A" * 69
        + str(Seq(first_repeat).reverse_complement())
        + "A" * 80
    )
    target = TargetSequence(Path("target.fasta"), SeqRecord(Seq(sequence), id="target"))
    reference = _reference(
        "rrn5",
        "nucleotide_rna",
        first_repeat[2:11],
        SimpleLocation(0, 10, strand=1),
        kind="rRNA",
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("gb"), Path("blast")
    )

    result = reconstruct_record(
        target,
        [MatchedFeature(reference, _hit(reference.query_id, 12, 20))],
        config,
        inverted_repeat=InvertedRepeat(10, 30, 100, 120),
    )

    repeats = [
        feature for feature in result.record.features if feature.type == "repeat_region"
    ]
    genes = [feature for feature in result.record.features if feature.type == "gene"]
    rnas = [feature for feature in result.record.features if feature.type == "rRNA"]
    assert len(repeats) == 2
    assert repeats[0].location.strand == 1
    assert repeats[1].location.strand == -1
    assert len(genes) == 2
    assert len(rnas) == 2
    assert sorted(int(feature.location.start) for feature in genes) == [11, 109]


def test_reconstructs_compound_trna_from_exon_queries() -> None:
    target = TargetSequence(
        Path("target.fasta"), SeqRecord(Seq("A" * 300), id="target")
    )
    parent = CompoundLocation(
        [SimpleLocation(20, 58, strand=1), SimpleLocation(180, 215, strand=1)],
        operator="join",
    )
    source = SeqFeature(parent, type="tRNA")
    first = ReferenceFeature(
        name="trnA-UGC",
        kind="tRNA",
        record_id="reference",
        location=parent.parts[0],
        sequence=Seq("A" * 38),
        query_kind="nucleotide_rna",
        exon_number=1,
        source_feature=source,
    )
    second = ReferenceFeature(
        name="trnA-UGC",
        kind="tRNA",
        record_id="reference",
        location=parent.parts[1],
        sequence=Seq("A" * 35),
        query_kind="nucleotide_rna",
        exon_number=2,
        source_feature=source,
    )
    config = AnnotationConfig(
        Path("reference"), Path("target"), Path("gb"), Path("blast")
    )

    result = reconstruct_record(
        target,
        [
            MatchedFeature(first, _hit(first.query_id, 21, 59)),
            MatchedFeature(second, _hit(second.query_id, 181, 216)),
        ],
        config,
    )

    gene = next(feature for feature in result.record.features if feature.type == "gene")
    trna = next(feature for feature in result.record.features if feature.type == "tRNA")
    assert gene.location == SimpleLocation(20, 216, strand=1)
    assert trna.location == CompoundLocation(
        [SimpleLocation(20, 59, strand=1), SimpleLocation(180, 216, strand=1)],
        operator="join",
    )
