from pathlib import Path

from Bio import SeqIO
from conftest import require_local_fixture

from compare import record_signature, semantic_differences

PROJECT_DIR = Path(__file__).resolve().parents[1]


def test_golden_genbank_round_trips_to_the_same_semantic_signature(tmp_path: Path) -> None:
    require_local_fixture("angiosperms", "out", "Rosa_roxburghii.gb")
    source = PROJECT_DIR / "validation" / "angiosperms" / "out" / "Rosa_roxburghii.gb"
    first = SeqIO.read(source, "genbank")
    copied = tmp_path / "copy.gb"
    SeqIO.write(first, copied, "genbank")
    second = SeqIO.read(copied, "genbank")

    assert record_signature(first) == record_signature(second)
    assert semantic_differences(first, second) == []


def test_semantic_comparison_includes_topology_and_molecule_type() -> None:
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord

    expected = SeqRecord(Seq("ACGT"), id="target")
    expected.annotations.update({"topology": "circular", "molecule_type": "DNA"})
    actual = SeqRecord(Seq("ACGT"), id="target")
    actual.annotations.update({"topology": "linear", "molecule_type": "RNA"})

    differences = semantic_differences(expected, actual)

    assert differences == [
        "topology differs ('circular' != 'linear')",
        "molecule_type differs ('DNA' != 'RNA')",
    ]



