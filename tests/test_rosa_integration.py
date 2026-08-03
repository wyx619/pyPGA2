from collections import Counter
from pathlib import Path

from Bio import SeqIO
from conftest import require_local_fixture

from compare import semantic_differences
from config import AnnotationConfig
from pipeline import annotate

PROJECT_DIR = Path(__file__).resolve().parents[1]


def _locations(record, feature_type: str, gene_name: str) -> list[str]:
    return sorted(
        str(feature.location)
        for feature in record.features
        if feature.type == feature_type and feature.qualifiers.get("gene", [""])[0] == gene_name
    )


def test_first_pass_matches_legacy_rosa_feature_inventory(tmp_path: Path) -> None:
    require_local_fixture("angiosperms", "reference")
    config = AnnotationConfig(
        reference_dir=PROJECT_DIR / "validation" / "angiosperms" / "reference",
        target_dir=PROJECT_DIR / "validation" / "angiosperms" / "target",
        output_dir=tmp_path / "out",
        blast_dir=PROJECT_DIR / "validation" / "blast",
    )
    results = annotate(config)
    actual = results[0].record
    expected = SeqIO.read(PROJECT_DIR / "validation" / "angiosperms" / "out" / "Rosa_roxburghii.gb", "genbank")

    assert len(results) == 1
    assert (config.output_dir / "Rosa_roxburghii.gb").is_file()
    assert (config.output_dir / config.warning_log_name).is_file()
    assert (
        (config.output_dir / config.warning_log_name).read_text(encoding="utf-8")
        == (PROJECT_DIR / "validation" / "angiosperms" / "out" / "warning.log").read_text(encoding="utf-8")
    )
    assert Counter(feature.type for feature in actual.features) == Counter(feature.type for feature in expected.features)
    assert {feature.qualifiers.get("gene", [""])[0] for feature in actual.features if "gene" in feature.qualifiers} == {
        feature.qualifiers.get("gene", [""])[0] for feature in expected.features if "gene" in feature.qualifiers
    }
    for gene_name in ("accD", "atpB", "psbA", "rbcL"):
        assert _locations(actual, "gene", gene_name) == _locations(expected, "gene", gene_name)
        assert _locations(actual, "CDS", gene_name) == _locations(expected, "CDS", gene_name)
    assert semantic_differences(expected, actual) == []



