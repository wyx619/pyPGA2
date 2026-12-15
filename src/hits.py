"""Normalize and filter BLAST hits before feature reconstruction."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass

from config import AnnotationConfig
from models import BlastHit, ReferenceFeature


@dataclass(frozen=True, slots=True)
class MatchedFeature:
    """A reference query and its selected target hit."""

    reference: ReferenceFeature
    hit: BlastHit

    @property
    def coverage(self) -> float:
        return self.hit.coverage(len(self.reference.sequence))


def feature_index(features: list[ReferenceFeature]) -> dict[str, ReferenceFeature]:
    index: dict[str, ReferenceFeature] = {}
    for feature in features:
        existing = index.setdefault(feature.query_id, feature)
        if existing is not feature and existing != feature:
            raise ValueError(f"Duplicate BLAST query identifier: {feature.query_id}")
    return index


def select_best_hits(
    hits: list[BlastHit], features: list[ReferenceFeature]
) -> list[MatchedFeature]:
    """Select the best HSP per generated query and target sequence.

    PGA v2 sorts outfmt-6 rows by query, subject, identity, and alignment length
    before consuming them. This explicit ranking reproduces that stable choice.
    """
    index = feature_index(features)
    grouped: dict[tuple[str, str], list[BlastHit]] = defaultdict(list)
    for hit in hits:
        if hit.query_id in index:
            grouped[(hit.query_id, hit.subject_id)].append(hit)

    matched: list[MatchedFeature] = []
    for (query_id, _subject_id), candidates in sorted(grouped.items()):
        best = min(
            candidates,
            key=lambda hit: (
                -hit.identity,
                -hit.alignment_length,
                hit.evalue,
                -hit.bitscore,
                hit.subject_start,
                hit.subject_end,
            ),
        )
        matched.append(MatchedFeature(reference=index[query_id], hit=best))
    return matched


def _identity_exempt(name: str) -> bool:
    # PGA matches these substrings, including names such as ycf15.
    return "ycf1" in name or "ycf2" in name


def passes_identity_threshold(match: MatchedFeature, config: AnnotationConfig) -> bool:
    """A low-identity ycf CDS survives, but only a passing exon rescues siblings."""
    ref = match.reference
    return (
        not ref.query_kind.startswith("protein")
        or match.hit.identity >= config.effective_protein_identity_minimum
        or (ref.query_kind == "protein_cds" and _identity_exempt(ref.name))
    )


def filter_matches(
    matches: list[MatchedFeature], config: AnnotationConfig
) -> tuple[list[MatchedFeature], list[str]]:
    """Evaluate CDS and exon support independently across all references."""
    supported: dict[tuple[str, str], bool] = {}
    for match in matches:
        ref = match.reference
        # PGA_v2.pl:1000 only emits a whole-CDS query for unspliced CDSs.
        # A synthetic joined query must not veto the nucleotide gene hit.
        if ref.query_kind == "protein_cds" and len(ref.location.parts) > 1:
            continue
        if ref.query_kind in {"protein_cds", "protein_exon"}:
            key = (ref.name, ref.query_kind)
            supported[key] = supported.get(key, False) or passes_identity_threshold(
                match, config
            )

    rejected_genes = {
        name
        for (name, _), passed in supported.items()
        if not passed and not _identity_exempt(name)
    }
    selected: list[MatchedFeature] = []
    for match in matches:
        ref = match.reference
        # One passing exon rescues its siblings. Whole CDS hits must pass individually.
        if ref.query_kind == "protein_exon" and not supported[ref.name, ref.query_kind]:
            continue
        if ref.query_kind == "protein_cds" and not passes_identity_threshold(
            match, config
        ):
            continue
        if ref.query_kind == "nucleotide_gene" and ref.name in rejected_genes:
            continue
        selected.append(match)

    warnings = [
        f"Warning: {name} has not been annotated due to low similarity with reference!"
        for name in sorted(rejected_genes)
    ]
    return selected, warnings
