from pathlib import Path

import pytest

from config import AnnotationConfig, ConfigurationError, CoverageRange


def test_coverage_range_parses_legacy_default() -> None:
    coverage = CoverageRange.parse("0.5,2.0")

    assert coverage.minimum == 0.5
    assert coverage.maximum == 2.0
    assert str(coverage) == "0.5,2"


@pytest.mark.parametrize("value", ["", "1", "a,b", "2,1", "-1,2", "0,0"])
def test_coverage_range_rejects_invalid_values(value: str) -> None:
    with pytest.raises(ConfigurationError):
        CoverageRange.parse(value)


def test_config_rejects_invalid_topology() -> None:
    with pytest.raises(ConfigurationError, match="form"):
        AnnotationConfig(
            reference_dir=Path("reference"),
            target_dir=Path("target"),
            output_dir=Path("gb"),
            blast_dir=Path("blast"),
            topology="fragmented",
        )


def test_config_rejects_non_positive_thread_count() -> None:
    with pytest.raises(ConfigurationError, match="threads"):
        AnnotationConfig(
            reference_dir=Path("reference"),
            target_dir=Path("target"),
            output_dir=Path("gb"),
            threads=0,
        )
