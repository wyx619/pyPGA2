"""Assemble resolved annotation decisions into a Biopython record."""

from __future__ import annotations

from datetime import UTC, datetime

from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from annotation import ResolvedFeature, resolve_annotations
from config import AnnotationConfig
from hits import MatchedFeature
from ir import InvertedRepeat
from models import AnnotationResult, TargetSequence
from products import PRODUCT_NAMES


def _qualifiers(name: str, product: str | None = None) -> dict[str, list[str]]:
    qualifiers: dict[str, list[str]] = {"gene": [name]}
    if product:
        qualifiers["product"] = [product]
    return qualifiers


def _feature_from_resolution(resolved: ResolvedFeature) -> SeqFeature:
    product = PRODUCT_NAMES.get(resolved.name, resolved.product)
    qualifiers = _qualifiers(
        resolved.name, product if resolved.feature_type != "gene" else None
    )
    if resolved.feature_type != "gene" and product == "":
        qualifiers["product"] = [""]
    if resolved.feature_type == "CDS":
        qualifiers.update({"codon_start": ["1"], "transl_table": ["11"]})
    return SeqFeature(
        location=resolved.location, type=resolved.feature_type, qualifiers=qualifiers
    )


def _repeat_features(repeat: InvertedRepeat, sequence_length: int) -> list[SeqFeature]:
    if repeat.second_start < 1:
        # A negative second start is the internal one-based offset used for a
        # repeat copy that wraps from the end of the circular molecule to 1.
        # GenBank represents that interval as two joined locations.
        wrap_start = sequence_length + repeat.second_start
        second_location: object = CompoundLocation(
            [
                SimpleLocation(0, repeat.second_end, strand=-1),
                SimpleLocation(wrap_start - 1, sequence_length, strand=-1),
            ],
            operator="join",
        )
    else:
        second_location = SimpleLocation(
            repeat.second_start - 1, repeat.second_end, strand=-1
        )
    return [
        SeqFeature(
            location=SimpleLocation(repeat.first_start - 1, repeat.first_end, strand=1),
            type="repeat_region",
            qualifiers={"note": ["inverted repeat B"], "rpt_type": ["inverted"]},
        ),
        SeqFeature(
            location=second_location,
            type="repeat_region",
            qualifiers={"note": ["inverted repeat A"], "rpt_type": ["inverted"]},
        ),
    ]


def _feature_key(
    feature: SeqFeature,
) -> tuple[str, str, tuple[tuple[str, tuple[str, ...]], ...]]:
    qualifiers = tuple(
        sorted((key, tuple(value)) for key, value in feature.qualifiers.items())
    )
    return feature.type, str(feature.location), qualifiers


def _sort_features(features: list[SeqFeature]) -> list[SeqFeature]:
    order = {"gene": 0, "CDS": 1, "tRNA": 2, "rRNA": 3, "repeat_region": 4}
    return sorted(
        features,
        key=lambda feature: (
            int(feature.location.start)
            if feature.location is not None
            else float("inf"),
            order.get(feature.type, 10),
        ),
    )


def _source_feature(target: TargetSequence, length: int) -> SeqFeature:
    qualifiers = {key: list(values) for key, values in target.source_qualifiers.items()}
    organism = target.record.annotations.get("organism", target.name)
    qualifiers.setdefault("organism", [str(organism)])
    qualifiers.setdefault("organelle", ["plastid:chloroplast"])
    qualifiers.setdefault("mol_type", ["genomic DNA"])
    method = "Annotation Method :: PGA-Plastid Genome Annotator"
    notes = qualifiers.setdefault("note", [])
    if method not in notes:
        notes.append(method)
    return SeqFeature(
        location=SimpleLocation(0, length, strand=1),
        type="source",
        qualifiers=qualifiers,
    )


def reconstruct_record(
    target: TargetSequence,
    matches: list[MatchedFeature],
    config: AnnotationConfig,
    *,
    warnings: list[str] | None = None,
    inverted_repeat: InvertedRepeat | None = None,
) -> AnnotationResult:
    """Create a GenBank-ready record from final, resolver-owned locations."""
    record = SeqRecord(
        target.sequence,
        id=target.record.id,
        name=target.record.name,
        description=target.record.description,
    )
    record.annotations = dict(target.record.annotations)
    record.dbxrefs = list(target.record.dbxrefs)
    record.annotations.update(
        {
            "molecule_type": "DNA",
            "topology": config.topology,
            "data_file_division": "PLN",
            "date": datetime.now(UTC).strftime("%d-%b-%Y").upper(),
        }
    )
    record.features.append(_source_feature(target, len(record)))

    resolutions = resolve_annotations(
        target,
        matches,
        config,
        warnings=warnings,
        inverted_repeat=inverted_repeat,
    )
    features: list[SeqFeature] = []
    emitted: set[tuple[str, str, tuple[tuple[str, tuple[str, ...]], ...]]] = set()
    for resolved in resolutions:
        feature = _feature_from_resolution(resolved)
        key = _feature_key(feature)
        if key not in emitted:
            features.append(feature)
            emitted.add(key)
    if inverted_repeat is not None:
        features = _repeat_features(inverted_repeat, len(record)) + features
    record.features.extend(_sort_features(features))
    return AnnotationResult(
        target=target,
        record=record,
        warnings=list(warnings or []),
        hits=[match.hit for match in matches],
        reference_gene_count=len({match.reference.name for match in matches}),
    )
