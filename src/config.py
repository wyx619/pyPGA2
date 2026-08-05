"""Validated configuration shared by the command line and annotation pipeline."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


class ConfigurationError(ValueError):
    """Raised when a user-provided PGA2 option is invalid."""


@dataclass(frozen=True, slots=True)
class CoverageRange:
    """Inclusive lower and upper bounds for query coverage filtering."""

    minimum: float = 0.5
    maximum: float = 2.0

    @classmethod
    def parse(cls, value: str) -> CoverageRange:
        try:
            minimum_text, maximum_text = (item.strip() for item in value.split(","))
            minimum = float(minimum_text)
            maximum = float(maximum_text)
        except ValueError as error:
            message = "qcoverage must contain two comma-separated numbers, for example 0.5,2.0"
            raise ConfigurationError(message) from error

        if minimum < 0 or maximum <= 0 or minimum > maximum:
            raise ConfigurationError(
                "qcoverage must satisfy 0 <= minimum <= maximum and maximum > 0"
            )

        return cls(minimum=minimum, maximum=maximum)

    def __str__(self) -> str:
        return f"{self.minimum:g},{self.maximum:g}"


@dataclass(frozen=True, slots=True)
class AnnotationConfig:
    """All public annotation settings after command-line validation."""

    reference_dir: Path
    target_dir: Path
    output_dir: Path
    blast_dir: Path | None = None
    inverted_repeat_minimum: int = 1000
    protein_identity_minimum: float = 40.0
    link_rps12: bool = True
    retain_redundant_cds: bool = False
    qcoverage: CoverageRange = CoverageRange()
    topology: str = "circular"
    warning_prefix: str = "warning"
    threads: int = 1

    def __post_init__(self) -> None:
        if self.inverted_repeat_minimum < 1:
            raise ConfigurationError("ir must be a positive integer")
        if not 0 <= self.protein_identity_minimum <= 100:
            raise ConfigurationError("pidentity must be between 0 and 100")
        if self.topology not in {"circular", "linear"}:
            raise ConfigurationError("form must be either circular or linear")
        if self.threads < 1:
            raise ConfigurationError("threads must be a positive integer")
        if not self.warning_prefix.strip():
            raise ConfigurationError("warning must not be empty")
        warning_path = Path(self.warning_prefix)
        if warning_path.name != self.warning_prefix or self.warning_prefix in {
            ".",
            "..",
        }:
            raise ConfigurationError("warning must be a file-name prefix, not a path")

    @property
    def warning_log_name(self) -> str:
        return f"{self.warning_prefix}.log"

    @property
    def effective_protein_identity_minimum(self) -> float:
        """Return the threshold actually used by the PGA v2 compatibility path.

        ``PGA_v2.pl`` registers ``--pidentity`` but reads the unrelated
        ``percent`` option key, which is never populated.  Its effective
        threshold is therefore always the historical default of 40.  Keep the
        requested value on this configuration for CLI fidelity while placing
        the compatibility rule in one explicit, auditable location.
        """

        return 40.0
