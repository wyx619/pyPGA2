"""Semantic comparison helpers for the Perl-to-Python migration oracle."""

from __future__ import annotations

from dataclasses import dataclass

from Bio.SeqFeature import CompoundLocation
from Bio.SeqRecord import SeqRecord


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


def _location_signature(location: object) -> tuple[object, ...]:
    if isinstance(location, CompoundLocation):
        return (
            "compound",
            location.operator,
            tuple((int(part.start), int(part.end), part.strand) for part in location.parts),
        )
    return ("simple", int(location.start), int(location.end), location.strand)


def feature_signature(feature: object) -> FeatureSignature:
    qualifiers = tuple(
        sorted((key, tuple(str(value) for value in values)) for key, values in feature.qualifiers.items())
    )
    return FeatureSignature(feature.type, _location_signature(feature.location), qualifiers)


def record_signature(record: SeqRecord) -> RecordSignature:
    """Normalize a record while ignoring GenBank formatting and volatile metadata."""
    features = tuple(sorted((feature_signature(feature) for feature in record.features), key=repr))
    topology = record.annotations.get("topology")
    molecule_type = record.annotations.get("molecule_type")
    return RecordSignature(str(record.seq).upper(), features, topology, molecule_type)


def semantic_differences(expected: SeqRecord, actual: SeqRecord) -> list[str]:
    """Return concise differences suitable for a migration regression report."""
    differences: list[str] = []
    if str(expected.seq).upper() != str(actual.seq).upper():
        differences.append(f"sequence differs ({len(expected)} != {len(actual)} bp)")
    expected_topology = expected.annotations.get("topology")
    actual_topology = actual.annotations.get("topology")
    if expected_topology != actual_topology:
        differences.append(f"topology differs ({expected_topology!r} != {actual_topology!r})")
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
            differences.append(f"{feature.feature_type} {feature.location}: expected {left}, actual {right}")
    return differences

