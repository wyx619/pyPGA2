from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from compare import read_legacy_genbank, record_signature, semantic_differences


def test_genbank_round_trips_to_the_same_semantic_signature(tmp_path: Path) -> None:
    source = tmp_path / "source.gb"
    record = SeqRecord(
        Seq("ACTG"), id="target", name="target", description="test record"
    )
    record.annotations.update({"molecule_type": "DNA", "topology": "circular"})
    record.features.append(SeqFeature(SimpleLocation(0, 4, strand=1), type="source"))
    SeqIO.write(record, source, "genbank")
    first = SeqIO.read(source, "genbank")
    copied = tmp_path / "copy.gb"
    SeqIO.write(first, copied, "genbank")
    second = SeqIO.read(copied, "genbank")

    assert record_signature(first) == record_signature(second)
    assert semantic_differences(first, second) == []


def test_semantic_comparison_includes_topology_and_molecule_type() -> None:
    expected = SeqRecord(Seq("ACGT"), id="target")
    expected.annotations.update({"topology": "circular", "molecule_type": "DNA"})
    actual = SeqRecord(Seq("ACGT"), id="target")
    actual.annotations.update({"topology": "linear", "molecule_type": "RNA"})

    differences = semantic_differences(expected, actual)

    assert differences == [
        "topology differs ('circular' != 'linear')",
        "molecule_type differs ('DNA' != 'RNA')",
    ]


def test_semantic_comparison_handles_unparseable_legacy_locations() -> None:
    expected = SeqRecord(Seq("ACGT"), id="target")
    expected.features.append(SeqFeature(None, type="CDS"))
    actual = SeqRecord(Seq("ACGT"), id="target")

    differences = semantic_differences(expected, actual)

    assert differences == ["CDS ('unparseable',): expected 1, actual 0"]


def test_legacy_reader_repairs_nested_complement_typo(tmp_path: Path) -> None:
    path = tmp_path / "legacy.gb"
    path.write_text(
        "LOCUS       target                   12 bp    DNA     linear   01-JAN-2000\n"
        "FEATURES             Location/Qualifiers\n"
        "     CDS             join(1..3,complement(6..8,10..12))\n"
        '                     /gene="rps12"\n'
        "ORIGIN\n"
        "        1 acgtacgtacgt\n"
        "//\n",
        encoding="ascii",
    )

    record = read_legacy_genbank(path)

    assert record.features[0].location == CompoundLocation(
        [
            SimpleLocation(0, 3, strand=1),
            SimpleLocation(9, 12, strand=-1),
            SimpleLocation(5, 8, strand=-1),
        ],
        operator="join",
    )
