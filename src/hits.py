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


def passes_identity_threshold(match: MatchedFeature, config: AnnotationConfig) -> bool:
    """Apply PGA's effective protein identity gate and ycf1/ycf2 exceptions."""
    if not match.reference.query_kind.startswith("protein"):
        return True
    if match.reference.name in {"ycf1", "ycf2"}:
        return True
    return match.hit.identity >= config.effective_protein_identity_minimum


def filter_matches(
    matches: list[MatchedFeature], config: AnnotationConfig
) -> tuple[list[MatchedFeature], list[str]]:
    """Filter low-identity protein hits and return compatibility-oriented warnings."""
    selected: list[MatchedFeature] = []
    warnings: list[str] = []
    rejected_genes: set[str] = set()
    for match in matches:
        if passes_identity_threshold(match, config):
            selected.append(match)
        elif match.reference.name not in rejected_genes:
            rejected_genes.add(match.reference.name)
            warnings.append(
                f"Warning: {match.reference.name} has not been annotated due to low similarity with reference!"
            )
    return selected, warnings
