from pathlib import Path

import pytest
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from pga_io import InputError, discover_target_files, normalize_identifier, read_targets


def test_read_targets_uses_the_last_record_of_a_multirecord_fasta(
    tmp_path: Path,
) -> None:
    target_dir = tmp_path / "targets"
    target_dir.mkdir()
    (target_dir / "sample.fasta").write_text(
        ">first id\nACTG\n>second/id\nGGTT\n", encoding="ascii"
    )

    targets = read_targets(target_dir)

    assert [target.name for target in targets] == ["sample"]
    assert [str(target.sequence) for target in targets] == ["GGTT"]


def test_target_discovery_ignores_nested_directories(tmp_path: Path) -> None:
    direct = tmp_path / "direct.fasta"
    direct.write_text(">direct\nATGC\n", encoding="ascii")
    archived = tmp_path / "archived"
    archived.mkdir()
    (archived / "old.fasta").write_text(">old\nATGC\n", encoding="ascii")

    assert discover_target_files(tmp_path) == [direct]


def test_read_targets_rejects_invalid_nucleotide(tmp_path: Path) -> None:
    target_dir = tmp_path / "targets"
    target_dir.mkdir()
    (target_dir / "sample.fasta").write_text(">bad\nACTZ\n", encoding="ascii")

    with pytest.raises(InputError, match="invalid nucleotide"):
        read_targets(target_dir)


def test_identifier_normalization_uses_fallback() -> None:
    assert normalize_identifier("    ", "fallback") == "fallback"
    assert normalize_identifier("A sample/name") == "A_sample_name"


def test_read_targets_accepts_genbank_and_retains_metadata_without_old_features(
    tmp_path: Path,
) -> None:
    target_dir = tmp_path / "targets"
    target_dir.mkdir()
    record = SeqRecord(
        Seq("ACTG"), id="MN123456.1", name="MN123456", description="A plastome record"
    )
    record.annotations.update(
        {
            "molecule_type": "DNA",
            "accessions": ["MN123456"],
            "keywords": ["complete genome"],
            "source": "Rosa example",
            "organism": "Rosa example",
            "taxonomy": ["Eukaryota", "Viridiplantae"],
        }
    )
    record.features.extend(
        [
            SeqFeature(
                SimpleLocation(0, 4, strand=1),
                type="source",
                qualifiers={
                    "organism": ["Rosa example"],
                    "country": ["China: Shandong"],
                },
            ),
            SeqFeature(
                SimpleLocation(0, 3, strand=1),
                type="gene",
                qualifiers={"gene": ["old_gene"]},
            ),
        ]
    )
    SeqIO.write(record, target_dir / "target.gb", "genbank")

    targets = read_targets(target_dir)

    assert len(targets) == 1
    target = targets[0]
    assert target.name == "MN123456.1"
    assert target.record.description == "A plastome record"
    assert target.record.annotations["accession"] == "MN123456"
    assert target.record.annotations["organism"] == "Rosa example"
    assert target.source_qualifiers["country"] == ["China: Shandong"]
    assert not target.record.features


def test_read_targets_uses_each_record_in_a_multirecord_genbank_file(
    tmp_path: Path,
) -> None:
    target_dir = tmp_path / "targets"
    target_dir.mkdir()
    records = []
    for identifier in ("first", "second"):
        record = SeqRecord(
            Seq("ACTG"), id=identifier, name=identifier, description=identifier
        )
        record.annotations["molecule_type"] = "DNA"
        records.append(record)
    SeqIO.write(records, target_dir / "targets.gb", "genbank")

    targets = read_targets(target_dir)

    assert [target.name for target in targets] == ["first", "second"]
