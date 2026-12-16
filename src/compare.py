"""Semantic comparison helpers for the Perl-to-Python migration oracle."""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass
from pathlib import Path

from Bio import BiopythonParserWarning, SeqIO
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from models import FeatureLocation

_FEATURE_LINE = re.compile(r"^     ([A-Za-z][A-Za-z0-9_]*)\s+(.+)$", re.MULTILINE)
_MALFORMED_NESTED_COMPLEMENT = re.compile(
    r"^join\((\d+)\.\.(\d+),complement\((\d+)\.\.(\d+),(\d+)\.\.(\d+)\)\)$"
)


@dataclass(frozen=True, slots=True)
class FeatureSignature:
    feature_type: str
    location: tuple[object, ...]
    qualifiers: tuple[tuple[str, tuple[str, ...]], ...]


@dataclass(frozen=True, slots=True)
class RecordSignature:
    sequence: str
    features: tuple[FeatureSignature, ...]
    topology: str | None
    molecule_type: str | None


def read_legacy_genbank(path: Path) -> SeqRecord:
    """Read a PGA v2 GenBank file and repair its known nested-complement typo.

    Some Perl outputs use ``join(a..b,complement(c..d,e..f))``.  That is not
    valid INSDC location syntax, although its intended three CDS components
    are unambiguous.  The repair is intentionally limited to this exact
    legacy form and is used only as a validation oracle; pyPGA2 still writes
    standards-compliant GenBank through Biopython.
    """
    raw = path.read_text(encoding="utf-8", errors="replace")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonParserWarning)
        record = SeqIO.read(path, "genbank")
    raw_features = [
        (match.group(1), match.group(2).strip())
        for match in _FEATURE_LINE.finditer(raw)
    ]
    for feature, (feature_type, raw_location) in zip(
        record.features, raw_features, strict=True
    ):
        if feature.location is not None or feature.type != feature_type:
            continue
        match = _MALFORMED_NESTED_COMPLEMENT.fullmatch(raw_location)
        if match is None:
            continue
        shared_start, shared_end, first_start, first_end, second_start, second_end = (
            map(int, match.groups())
        )
        feature.location = CompoundLocation(
            [
                SimpleLocation(shared_start - 1, shared_end, strand=1),
                SimpleLocation(second_start - 1, second_end, strand=-1),
                SimpleLocation(first_start - 1, first_end, strand=-1),
            ],
            operator="join",
        )
    return record


def _location_signature(location: FeatureLocation | None) -> tuple[object, ...]:
    if location is None:
        return ("unparseable",)
    if isinstance(location, CompoundLocation):
        return (
            "compound",
            location.operator,
            tuple(
                (int(part.start), int(part.end), part.strand) for part in location.parts
            ),
        )
    return ("simple", int(location.start), int(location.end), location.strand)


def feature_signature(feature: SeqFeature) -> FeatureSignature:
    qualifiers = tuple(
        sorted(
            (key, tuple(str(value) for value in values))
            for key, values in feature.qualifiers.items()
        )
    )
    return FeatureSignature(
        feature.type, _location_signature(feature.location), qualifiers
    )


def record_signature(record: SeqRecord) -> RecordSignature:
    """Normalize a record while ignoring GenBank formatting and volatile metadata."""
    features = tuple(
        sorted((feature_signature(feature) for feature in record.features), key=repr)
    )
    topology = record.annotations.get("topology")
    molecule_type = record.annotations.get("molecule_type")
    return RecordSignature(
        str(record.seq).upper(),
        features,
        str(topology) if topology is not None else None,
        str(molecule_type) if molecule_type is not None else None,
    )


def semantic_differences(expected: SeqRecord, actual: SeqRecord) -> list[str]:
    """Return concise differences suitable for a migration regression report."""
    differences: list[str] = []
    if str(expected.seq).upper() != str(actual.seq).upper():
        differences.append(f"sequence differs ({len(expected)} != {len(actual)} bp)")
    expected_topology = expected.annotations.get("topology")
    actual_topology = actual.annotations.get("topology")
    if expected_topology != actual_topology:
        differences.append(
            f"topology differs ({expected_topology!r} != {actual_topology!r})"
        )
    expected_molecule_type = expected.annotations.get("molecule_type")
    actual_molecule_type = actual.annotations.get("molecule_type")
    if expected_molecule_type != actual_molecule_type:
        differences.append(
            f"molecule_type differs ({expected_molecule_type!r} != {actual_molecule_type!r})"
        )
    expected_features = [feature_signature(feature) for feature in expected.features]
    actual_features = [feature_signature(feature) for feature in actual.features]
    expected_counts: dict[FeatureSignature, int] = {}
    actual_counts: dict[FeatureSignature, int] = {}
    for feature in expected_features:
        expected_counts[feature] = expected_counts.get(feature, 0) + 1
    for feature in actual_features:
        actual_counts[feature] = actual_counts.get(feature, 0) + 1
    for feature in sorted(set(expected_counts) | set(actual_counts), key=repr):
        left = expected_counts.get(feature, 0)
        right = actual_counts.get(feature, 0)
        if left != right:
            differences.append(
                f"{feature.feature_type} {feature.location}: expected {left}, actual {right}"
            )
    return differences
