"""Resolve selected BLAST evidence into final annotation decisions.

The legacy program interleaves evidence parsing, coordinate recovery and
GenBank printing.  This module keeps the same biological decision points but
separates them from serialization: one complete locus evidence set produces
one or more final ``ResolvedFeature`` values exactly once.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from enum import Enum, auto
from itertools import pairwise

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SimpleLocation

from coding import (
    CANONICAL_START_CODONS,
    CANONICAL_STOP_CODONS,
    is_complete_cds_sequence,
    recover_complete_cds_location,
    recover_hsp_location,
    recover_nucleotide_location,
    recover_rna_location,
    recover_single_exon_cds_location,
    recover_spliced_cds_parts,
    recover_trna_location,
    recover_two_exon_boundaries,
    rna_anchor_found,
    trna_anchor_found,
)
from config import AnnotationConfig
from hits import MatchedFeature
from ir import InvertedRepeat
from models import FeatureLocation, TargetSequence

_MINIMUM_CDS_LENGTH = 60


class LocusMode(Enum):
    """The topology selected from evidence, rather than a gene-name rule."""

    SINGLE_CDS = auto()
    SPLICED_CDS = auto()
    TRANS_SPLICED_CDS = auto()
    SINGLE_RNA = auto()
    SPLICED_RNA = auto()


@dataclass(frozen=True, slots=True)
class ResolvedFeature:
    """One final biological feature ready for GenBank assembly."""

    name: str
    feature_type: str
    location: FeatureLocation
    product: str | None = None
    repeat_eligible: bool = True


@dataclass(frozen=True, slots=True)
class LocusEvidence:
    """All selected evidence for one locus and its inferred topology."""

    name: str
    matches: tuple[MatchedFeature, ...]
    gene_matches: tuple[MatchedFeature, ...]
    protein_matches: tuple[MatchedFeature, ...]
    rna_matches: tuple[MatchedFeature, ...]
    cds_groups: tuple[tuple[MatchedFeature, ...], ...]
    rna_groups: tuple[tuple[MatchedFeature, ...], ...]

    @classmethod
    def from_matches(cls, name: str, matches: list[MatchedFeature]) -> LocusEvidence:
        ordered = _select_locus_matches(matches)
        return cls(
            name=name,
            matches=ordered,
            gene_matches=tuple(
                match
                for match in ordered
                if match.reference.query_kind == "nucleotide_gene"
            ),
            protein_matches=tuple(
                match
                for match in ordered
                if match.reference.query_kind == "protein_cds"
            ),
            rna_matches=tuple(
                match
                for match in ordered
                if match.reference.query_kind == "nucleotide_rna"
            ),
            cds_groups=_compound_groups(ordered, query_kind="protein_exon"),
            rna_groups=_compound_groups(ordered, query_kind="nucleotide_rna"),
        )

    @property
    def rna_kind(self) -> str | None:
        return next((match.reference.kind for match in self.rna_matches), None)

    @property
    def simple_protein_matches(self) -> tuple[MatchedFeature, ...]:
        return tuple(
            match for match in self.protein_matches if not _has_compound_source(match)
        )

    @property
    def mode(self) -> LocusMode:
        if self.cds_groups:
            return (
                LocusMode.TRANS_SPLICED_CDS
                if self.simple_protein_matches
                else LocusMode.SPLICED_CDS
            )
        if self.rna_groups:
            return LocusMode.SPLICED_RNA
        return (
            LocusMode.SINGLE_RNA if self.rna_kind is not None else LocusMode.SINGLE_CDS
        )

    @property
    def product(self) -> str | None:
        return next(
            (
                match.reference.product
                for match in self.matches
                if match.reference.product
            ),
            None,
        )


def _catalog(matches: list[MatchedFeature]) -> list[LocusEvidence]:
    by_name: dict[str, list[MatchedFeature]] = defaultdict(list)
    for match in matches:
        by_name[match.reference.name].append(match)
    return [
        LocusEvidence.from_matches(name, entries)
        for name, entries in sorted(by_name.items())
    ]


def _has_compound_source(match: MatchedFeature) -> bool:
    source = match.reference.source_feature
    return source is not None and isinstance(source.location, CompoundLocation)


def _consensus_match(
    candidates: list[MatchedFeature], *, in_coding_order: bool
) -> MatchedFeature:
    """Choose the reference anchor and the target interval independently."""
    if len(candidates) == 1:
        return candidates[0]

    # Each reference has one vote, even when its IR copies differ.
    by_record = {}
    for match in sorted(candidates, key=_reference_order):
        by_record[match.reference.record_id] = match
    ranked = sorted(
        by_record.values(),
        key=lambda match: (-match.hit.identity, -match.hit.alignment_length),
    )
    anchor = ranked[0]
    intervals = Counter(
        (match.hit.subject_start, match.hit.subject_end) for match in ranked
    )
    if in_coding_order:
        interval = min(intervals) if anchor.hit.subject_strand == 1 else max(intervals)
    else:
        # Counter preserves the ranking above when support is tied.
        interval = intervals.most_common(1)[0][0]
    hit = next(
        match.hit
        for match in ranked
        if (match.hit.subject_start, match.hit.subject_end) == interval
    )
    return MatchedFeature(anchor.reference, hit)


def _select_locus_matches(matches: list[MatchedFeature]) -> tuple[MatchedFeature, ...]:
    """Reduce competing references to one set of evidence per locus."""
    if len({match.reference.record_id for match in matches}) <= 1:
        return tuple(matches)

    # A simple CDS plus only exon hits can represent a shared exon. When
    # complete CDSs of both types compete, require a record showing both.
    proteins = [m for m in matches if m.reference.query_kind == "protein_cds"]
    simple = {m.reference.record_id for m in proteins if not _has_compound_source(m)}
    compound = {m.reference.record_id for m in proteins if _has_compound_source(m)}
    trans_spliced = bool(simple and (not compound or simple & compound))
    groups: dict[tuple[str, int | None], list[MatchedFeature]] = defaultdict(list)
    for match in matches:
        ref = match.reference
        kind = ref.query_kind
        if trans_spliced and kind == "protein_cds" and not _has_compound_source(match):
            kind = "shared_cds"
        groups[kind, ref.exon_number].append(match)

    # PGA_v2.pl uses coding order only for these three splice layouts.
    name = matches[0].reference.name
    ordered_exons = (name in {"clpP", "ycf3"} and ("protein_exon", 3) in groups) or (
        name in {"rps12", "rps12+2"} and ("protein_exon", 2) in groups
    )
    chosen = {
        key: _consensus_match(
            group, in_coding_order=ordered_exons and key[0] != "shared_cds"
        )
        for key, group in groups.items()
    }
    # Use a common exon layout even when different references supply the
    # strongest sequence for each exon. Keep their individual anchor sequences.
    for kind in ("protein_exon", "nucleotide_rna"):
        keys = [key for key in chosen if key[0] == kind and key[1] is not None]
        if not keys:
            continue
        sources = [chosen[key] for key in keys]
        complete = chosen.get(("protein_cds", None))
        if kind == "protein_exon" and complete and _has_compound_source(complete):
            sources.insert(0, complete)
        layout = max(
            (m.reference.source_feature for m in sources if _has_compound_source(m)),
            key=lambda feature: (
                len(feature.location.parts) if feature and feature.location else 0
            ),
            default=None,
        )
        if layout is not None:
            if kind == "protein_exon" and complete is not None:
                ref = replace(complete.reference, source_feature=layout)
                chosen["protein_cds", None] = MatchedFeature(ref, complete.hit)
            for key in keys:
                match = chosen[key]
                ref = replace(match.reference, source_feature=layout)
                chosen[key] = MatchedFeature(ref, match.hit)
    return tuple(chosen.values())


def _compound_groups(
    matches: tuple[MatchedFeature, ...],
    *,
    query_kind: str,
) -> tuple[tuple[MatchedFeature, ...], ...]:
    """Group exon HSPs by the complete reference feature they belong to."""
    grouped: dict[str, list[MatchedFeature]] = defaultdict(list)
    for match in matches:
        source = match.reference.source_feature
        if (
            match.reference.query_kind == query_kind
            and match.reference.exon_number is not None
            and source is not None
            and isinstance(source.location, CompoundLocation)
        ):
            grouped[str(source.location)].append(match)
    return tuple(
        tuple(sorted(group, key=lambda match: match.reference.exon_number or 0))
        for _location, group in sorted(grouped.items())
    )


def _outer_location(parts: list[SimpleLocation]) -> SimpleLocation:
    starts = [int(part.start) for part in parts]
    ends = [int(part.end) for part in parts]
    strands = {part.strand for part in parts}
    strand = next(iter(strands)) if len(strands) == 1 else None
    return SimpleLocation(min(starts), max(ends), strand=strand)


def _full_nucleotide_query_location(match: MatchedFeature) -> SimpleLocation:
    """Extend a nucleotide HSP to its full query in the reported direction."""
    hit = match.hit
    before = hit.query_start - 1
    after = len(match.reference.sequence) - hit.query_end
    if hit.subject_strand > 0:
        return SimpleLocation(
            hit.subject_start - before - 1, hit.subject_end + after, strand=1
        )
    return SimpleLocation(
        hit.subject_end - after - 1, hit.subject_start + before, strand=-1
    )


def _lost_single_intron(parts: list[SimpleLocation]) -> bool:
    if len(parts) != 2 or parts[0].strand != parts[1].strand:
        return False
    if parts[0].strand == 1:
        return int(parts[1].start) <= int(parts[0].end)
    return int(parts[0].start) <= int(parts[1].end)


def _lost_intron_index(parts: list[SimpleLocation]) -> int | None:
    """Return the first contiguous junction in coding-order parts."""
    for index in range(len(parts) - 1):
        first, second = parts[index], parts[index + 1]
        if first.strand != second.strand or first.strand not in {-1, 1}:
            continue
        if first.strand > 0 and int(second.start) <= int(first.end):
            return index
        if first.strand < 0 and int(first.start) <= int(second.end):
            return index
    return None


def _translated_intron_has_stop(
    sequence: str, first: SimpleLocation, second: SimpleLocation
) -> bool:
    """Apply PGA's negative-strand intron translation check."""
    if first.strand != -1 or second.strand != -1:
        return True
    low, high = int(second.end) + 1, int(first.start) - 1
    if high < low:
        return False
    intron = str(Seq(sequence[low - 1 : high]).reverse_complement())
    return any(
        len(intron[offset : offset + 3]) == 3
        and str(Seq(intron[offset : offset + 3]).translate(table=11)) == "*"
        for offset in range(0, len(intron), 3)
    )


def _location_length(location: FeatureLocation) -> int:
    if isinstance(location, CompoundLocation):
        return sum(int(part.end) - int(part.start) for part in location.parts)
    return int(location.end) - int(location.start)


def _outer_span(parts: list[SimpleLocation]) -> int:
    """Return the genomic span PGA uses when rejecting distant exon pairs."""
    return max(int(part.end) for part in parts) - min(int(part.start) for part in parts)


def _legacy_coverage_length(location: FeatureLocation) -> int:
    """Measure an emitted location as PGA v2's one-based coordinate arithmetic.

    The Perl branches compare ``end - start`` rather than inclusive feature
    length.  Biopython locations are half-open, so their ordinary length is
    one base larger for each simple component.
    """
    if isinstance(location, CompoundLocation):
        return sum(
            max(0, int(part.end) - int(part.start) - 1) for part in location.parts
        )
    return max(0, int(location.end) - int(location.start) - 1)


def _map_location(
    location: FeatureLocation,
    repeat: InvertedRepeat,
    *,
    from_first: bool,
    sequence_length: int,
) -> FeatureLocation:
    """Translate a simple or compound location into the opposite IR copy."""
    if isinstance(location, CompoundLocation):
        return CompoundLocation(
            [
                _map_location(
                    part, repeat, from_first=from_first, sequence_length=sequence_length
                )
                for part in location.parts
            ],
            operator=location.operator,
        )
    mapped_start, mapped_end = repeat.map_interval(
        int(location.start) + 1,
        int(location.end),
        from_first=from_first,
    )
    strand = None if location.strand is None else -location.strand
    start = mapped_start - 1
    end = mapped_end
    if end <= 0:
        start += sequence_length
        end += sequence_length
    elif start < 0:
        return CompoundLocation(
            [
                SimpleLocation(start + sequence_length, sequence_length, strand=strand),
                SimpleLocation(0, end, strand=strand),
            ],
            operator="join",
        )
    return SimpleLocation(start, end, strand=strand)


def _resolution_key(feature: ResolvedFeature) -> tuple[str, str, str, str | None]:
    return feature.name, feature.feature_type, str(feature.location), feature.product


def _reference_order(match: MatchedFeature) -> tuple[str, int, int]:
    source = match.reference.source_feature
    start = (
        int(source.location.start)
        if source is not None and source.location is not None
        else -1
    )
    return match.reference.record_id, match.reference.source_order, start


@dataclass(slots=True)
class AnnotationResolver:
    """Resolve one target through explicit evidence-topology strategies."""

    target: TargetSequence
    config: AnnotationConfig
    warnings: list[str] | None = None
    inverted_repeat: InvertedRepeat | None = None

    def resolve(self, matches: list[MatchedFeature]) -> list[ResolvedFeature]:
        resolved: list[ResolvedFeature] = []
        for evidence in _catalog(matches):
            resolved.extend(self._resolve_locus(evidence))
        return self._expand_repeat_copies(self._deduplicate(resolved))

    def _resolve_locus(self, evidence: LocusEvidence) -> list[ResolvedFeature]:
        match evidence.mode:
            case LocusMode.SINGLE_CDS:
                return self._resolve_single_cds(evidence)
            case LocusMode.SPLICED_CDS:
                return self._resolve_spliced_cds(evidence)
            case LocusMode.TRANS_SPLICED_CDS:
                if self.config.link_rps12:
                    return self._resolve_trans_spliced_cds(evidence)
                return self._resolve_unlinked_trans_spliced_cds(evidence)
            case LocusMode.SPLICED_RNA:
                return self._resolve_spliced_rna(evidence)
            case LocusMode.SINGLE_RNA:
                return self._resolve_single_rna(evidence)
        raise AssertionError(f"Unhandled locus mode: {evidence.mode}")

    def _coverage_in_range(
        self, location: FeatureLocation, reference_length: int
    ) -> bool:
        """Return whether a recovered span passes PGA's strict qcoverage bounds."""
        if reference_length <= 0:
            return False
        ratio = _legacy_coverage_length(location) / reference_length
        return self.config.qcoverage.minimum < ratio < self.config.qcoverage.maximum

    def _accept_with_coverage_warning(
        self,
        location: FeatureLocation,
        reference_length: int,
        *,
        name: str,
        label: str,
        allow_redundant: bool,
    ) -> bool:
        """Diagnose out-of-range coverage before optionally retaining it."""
        in_range = self._coverage_in_range(location, reference_length)
        if not in_range:
            self._coverage_warning(name, location, reference_length, label)
        if in_range:
            return True
        return allow_redundant and self.config.retain_redundant_cds

    def _warning_once(self, message: str) -> None:
        if self.warnings is not None and message not in self.warnings:
            self.warnings.append(message)

    def _coverage_warning(
        self, name: str, location: FeatureLocation, reference_length: int, label: str
    ) -> None:
        if reference_length <= 0:
            return
        ratio = _legacy_coverage_length(location) / reference_length
        if self.config.qcoverage.minimum < ratio < self.config.qcoverage.maximum:
            return
        bound = "less than" if ratio <= self.config.qcoverage.minimum else "more than"
        action = (
            "need to be checked"
            if self.config.retain_redundant_cds
            else "has not been annotated"
        )
        feature_kind = "rRNA" if label.endswith("rRNA") else "PCG"
        boundary = (
            self.config.qcoverage.minimum
            if bound == "less than"
            else self.config.qcoverage.maximum
        )
        self._warning_once(
            f"Warning: {name} ({label}) {action} due to query coverage per annotated "
            f"{feature_kind} {bound} {boundary:g}!"
        )

    def _noncanonical_start_warning(
        self, name: str, location: FeatureLocation, label: str
    ) -> None:
        if location.strand not in {-1, 1}:
            return
        coding = str(location.extract(self.target.sequence)).upper()
        if coding[:3] in CANONICAL_START_CODONS:
            return
        direction = "positive" if location.strand == 1 else "negative"
        self._warning_once(
            f"Warning: {name} ({direction} {label}) has non-canonical start codon!"
        )

    def _resolve_single_cds(self, evidence: LocusEvidence) -> list[ResolvedFeature]:
        resolved: list[ResolvedFeature] = []
        for match in evidence.protein_matches:
            location = recover_single_exon_cds_location(
                self.target, match, warn=self._warning_once
            )
            if location is None:
                continue
            reference_length = len(match.reference.nucleotide_sequence or "")
            if _location_length(location) < min(_MINIMUM_CDS_LENGTH, reference_length):
                direction = "positive" if location.strand == 1 else "negative"
                self._warning_once(
                    f"Warning: {evidence.name} ({direction} no-intron PCG) has not been annotated due to short length!"
                )
                continue
            direction = "positive" if location.strand == 1 else "negative"
            if not self._accept_with_coverage_warning(
                location,
                reference_length,
                name=evidence.name,
                label=f"{direction} no-intron PCG",
                allow_redundant=True,
            ):
                continue
            self._noncanonical_start_warning(evidence.name, location, "no-intron PCG")
            repeat_eligible = is_complete_cds_sequence(
                location.extract(self.target.sequence)
            )
            resolved.extend(
                (
                    ResolvedFeature(
                        evidence.name, "gene", location, repeat_eligible=repeat_eligible
                    ),
                    ResolvedFeature(
                        evidence.name,
                        "CDS",
                        location,
                        evidence.product,
                        repeat_eligible,
                    ),
                )
            )
        return resolved

    def _resolve_spliced_cds(self, evidence: LocusEvidence) -> list[ResolvedFeature]:
        resolved: list[ResolvedFeature] = []
        for group in evidence.cds_groups:
            resolved.extend(self._resolve_cds_group(evidence, group))
        return resolved

    def _resolve_cds_group(
        self,
        evidence: LocusEvidence,
        exon_matches: tuple[MatchedFeature, ...],
    ) -> list[ResolvedFeature]:
        complete_match = next(
            (
                match
                for match in evidence.protein_matches
                if match.reference.source_feature is not None
                and exon_matches[0].reference.source_feature is not None
                and str(match.reference.source_feature.location)
                == str(exon_matches[0].reference.source_feature.location)
            ),
            None,
        )
        if complete_match is not None and complete_match.hit.alignment_length < 15:
            self._warning_once(
                f"Warning: {evidence.name} has not been annotated due to low similarity with reference!"
            )
            return []
        source = exon_matches[0].reference.source_feature
        gene_match = next(iter(evidence.gene_matches), None)
        if len(exon_matches) == 3:
            first, middle, last = exon_matches
            if abs(first.hit.subject_start - last.hit.subject_end) > 3000:
                location = recover_hsp_location(middle)
                if (
                    source
                    and source.location
                    and first.hit.query_start == 1
                    and location.strand == -1
                ):
                    shift = (-len(source.location.parts[0])) % 3
                    location = SimpleLocation(
                        location.start, location.end + shift, strand=-1
                    )
                direction = (
                    "positive"
                    if first.hit.subject_start < last.hit.subject_end
                    else "negative"
                )
                self._warning_once(
                    f"Warning: {evidence.name} ({direction} two-intron PCG) must be checked!"
                )
                return [
                    ResolvedFeature(evidence.name, "gene", location),
                    ResolvedFeature(evidence.name, "CDS", location, evidence.product),
                ]
        if (
            source is not None
            and source.location is not None
            and len(source.location.parts) == 2
            and len(exon_matches) == 2
        ):
            first, second = exon_matches
            if abs(second.hit.subject_end - first.hit.subject_start) >= 4000:
                direction = "positive" if first.hit.subject_strand == 1 else "negative"
                self._warning_once(
                    f"Warning: {evidence.name} ({direction} one-intron PCG) "
                    "has not been annotated due to two far exons!"
                )
                return []
            if (
                gene_match is not None
                and first.hit.subject_strand == second.hit.subject_strand
                and first.reference.nucleotide_sequence
                and evidence.name not in {"petB", "petD", "rpl16"}
            ):
                observed = [recover_hsp_location(m) for m in exon_matches]
                coding = CompoundLocation(observed).extract(self.target.sequence)
                phase = len(first.reference.nucleotide_sequence) % 3
                recovered = None
                if (
                    first.hit.query_start == 1
                    and is_complete_cds_sequence(coding)
                    and not phase
                    and _outer_span(observed) > len(coding)
                ):
                    recovered = observed
                elif (
                    first.hit.query_start > 1
                    or gene_match.hit.query_start > 1
                    or (
                        first.hit.subject_start == gene_match.hit.subject_start
                        and abs(second.hit.subject_end - gene_match.hit.subject_end)
                        == 1
                        and not is_complete_cds_sequence(coding)
                    )
                ):
                    recovered = recover_two_exon_boundaries(
                        self.target, first, second, first.reference.nucleotide_sequence
                    )
                if recovered:
                    outer = _outer_location(recovered)
                    return [
                        ResolvedFeature(evidence.name, "gene", outer),
                        ResolvedFeature(
                            evidence.name,
                            "CDS",
                            outer
                            if _lost_single_intron(recovered)
                            else CompoundLocation(recovered),
                            evidence.product,
                        ),
                    ]
        if (
            source is not None
            and isinstance(source.location, CompoundLocation)
            and len(source.location.parts) == 2
            and {match.reference.exon_number for match in exon_matches} == {2}
            and int(source.location.parts[0].end) - int(source.location.parts[0].start)
            >= _MINIMUM_CDS_LENGTH
            and complete_match is not None
            and complete_match.hit.query_start > 1
        ):
            # The leading exon is absent and the only complete-CDS HSP begins
            # within the reference.  It cannot witness a start boundary, so
            # PGA rejects this partial two-exon reconstruction.
            return []
        if (
            len(exon_matches) >= 2
            and source is not None
            and isinstance(source.location, CompoundLocation)
        ):
            observed_numbers = {match.reference.exon_number for match in exon_matches}
            missing = [
                index
                for index, part in enumerate(source.location.parts, start=1)
                if index not in observed_numbers
                and int(part.end) - int(part.start) >= 60
            ]
            if missing:
                missing_number = min(missing)
                preceding = [
                    match
                    for match in exon_matches
                    if match.reference.exon_number is not None
                    and match.reference.exon_number < missing_number
                ]
                if preceding:
                    retained = max(
                        preceding,
                        key=lambda match: (
                            match.reference.exon_number or 0,
                            match.hit.alignment_length,
                            match.hit.identity,
                        ),
                    )
                else:
                    retained = min(
                        exon_matches,
                        key=lambda match: (
                            match.reference.exon_number or 0,
                            -match.hit.alignment_length,
                            -match.hit.identity,
                        ),
                    )
                location = recover_hsp_location(retained)
                # PGA's negative missing-first-exon branch carries the
                # one-based terminal edge one base beyond a mixed-direction
                # protein HSP.  This is phase/topology behavior, not a locus
                # name exception.
                if (
                    missing_number == 1
                    and len(source.location.parts) >= 3
                    and len({match.hit.subject_strand for match in exon_matches}) > 1
                    and location.strand == -1
                ):
                    location = SimpleLocation(
                        int(location.start), int(location.end) + 1, strand=-1
                    )
                return [
                    ResolvedFeature(evidence.name, "gene", location),
                    ResolvedFeature(evidence.name, "CDS", location, evidence.product),
                ]
        missing_first_parts = self._recover_missing_first_exon_parts(
            evidence, exon_matches, gene_match
        )
        if missing_first_parts is not None:
            assert source is not None and source.location is not None
            outer = _outer_location(missing_first_parts)
            first, second = missing_first_parts
            gap = int(second.start) - int(first.end)
            phase = len(source.location.parts[0]) % 3
            offset = int(first.end) - phase
            joined = (
                outer.strand == 1
                and gap >= 0
                and gap % 3 == 0
                and "*"
                not in self.target.sequence[offset : offset + gap].translate(table=11)
            )
            if joined:
                self._warning_once(
                    f"Warning: {evidence.name} (positive one-intron PCG) lost intron!"
                )
            return [
                ResolvedFeature(evidence.name, "gene", outer),
                ResolvedFeature(
                    evidence.name,
                    "CDS",
                    outer
                    if joined
                    else CompoundLocation(missing_first_parts, operator="join"),
                    evidence.product,
                ),
            ]
        missing_first_residual = self._missing_first_exon_residual(
            evidence, exon_matches, gene_match
        )
        if missing_first_residual is not None:
            return [
                ResolvedFeature(evidence.name, "gene", missing_first_residual),
                ResolvedFeature(
                    evidence.name, "CDS", missing_first_residual, evidence.product
                ),
            ]
        outer_hint = (
            recover_nucleotide_location(self.target, gene_match)
            if gene_match is not None
            else None
        )
        if outer_hint is None and complete_match is not None:
            outer_hint = recover_complete_cds_location(self.target, complete_match)
        if outer_hint is None:
            exon_hsp_locations = [recover_hsp_location(match) for match in exon_matches]
            if exon_hsp_locations and all(
                location.strand in {-1, 1} for location in exon_hsp_locations
            ):
                outer_hint = _outer_location(exon_hsp_locations)
        parts = recover_spliced_cds_parts(
            self.target,
            list(exon_matches),
            outer_location=outer_hint,
            complete_match=complete_match,
        )
        if not parts:
            return []
        outer = _outer_location(parts)
        if (
            len(parts) == 3
            and complete_match is not None
            and self._all_junctions_contiguous(parts)
            and (
                complete_location := recover_complete_cds_location(
                    self.target, complete_match
                )
            )
            is not None
        ):
            repeat_eligible = is_complete_cds_sequence(
                complete_location.extract(self.target.sequence)
            )
            return [
                ResolvedFeature(
                    evidence.name,
                    "gene",
                    complete_location,
                    repeat_eligible=repeat_eligible,
                ),
                ResolvedFeature(
                    evidence.name,
                    "CDS",
                    complete_location,
                    evidence.product,
                    repeat_eligible,
                ),
            ]
        if _outer_span(parts) >= 4_000:
            direction = "positive" if outer.strand == 1 else "negative"
            intron_word = "one-intron" if len(parts) == 2 else "two-intron"
            self._warning_once(
                f"Warning: {evidence.name} ({direction} {intron_word} PCG) "
                "has not been annotated due to two far exons!"
            )
            # For a rejected three-exon reconstruction PGA keeps the middle
            # exon as a stand-alone remnant.  A partial complete-CDS HSP is
            # considered only when no such exon evidence exists.
            remnant = self._distant_three_exon_remnant(exon_matches)
            if remnant is not None:
                return [
                    ResolvedFeature(evidence.name, "gene", remnant),
                    ResolvedFeature(evidence.name, "CDS", remnant, evidence.product),
                ]
            if (
                source is not None
                and isinstance(source.location, CompoundLocation)
                and len(exon_matches) < len(source.location.parts)
            ):
                return []
            fallback = recover_complete_cds_location(self.target, complete_match)
            if fallback is None:
                return []
            reference_length = (
                len(
                    complete_match.reference.nucleotide_sequence
                    or complete_match.reference.sequence
                )
                if complete_match
                else 0
            )
            if not self._accept_with_coverage_warning(
                fallback,
                reference_length,
                name=evidence.name,
                label=f"{direction} no-intron PCG",
                allow_redundant=True,
            ):
                return []
            repeat_eligible = is_complete_cds_sequence(
                fallback.extract(self.target.sequence)
            )
            return [
                ResolvedFeature(
                    evidence.name, "gene", fallback, repeat_eligible=repeat_eligible
                ),
                ResolvedFeature(
                    evidence.name, "CDS", fallback, evidence.product, repeat_eligible
                ),
            ]
        lost_index = _lost_intron_index(parts)
        if len(parts) == 3 and lost_index is None:
            for index in range(2):
                first, second = parts[index], parts[index + 1]
                if (
                    first.strand == second.strand == -1
                    and not _translated_intron_has_stop(
                        str(self.target.sequence).upper(), first, second
                    )
                ):
                    lost_index = index
                    break
        if len(parts) == 3 and lost_index is not None:
            # PGA merges only the contiguous pair; the remaining exon is
            # retained as a second component of the recovered CDS.
            pair = _outer_location(parts[lost_index : lost_index + 2])
            retained = [pair, parts[2]] if lost_index == 0 else [parts[0], pair]
            outer = _outer_location(retained)
            direction = "positive" if outer.strand == 1 else "negative"
            self._warning_once(
                f"Warning: {evidence.name} ({direction} two-intron PCG) lost intron {lost_index + 1}!"
            )
            return [
                ResolvedFeature(evidence.name, "gene", outer),
                ResolvedFeature(
                    evidence.name,
                    "CDS",
                    CompoundLocation(retained, operator="join"),
                    evidence.product,
                ),
            ]
        lost_intron = _lost_single_intron(parts)
        cds_location: FeatureLocation = (
            outer if lost_intron else CompoundLocation(parts, operator="join")
        )
        reference_length = (
            _location_length(source.location)
            if source is not None and source.location is not None
            else 0
        )
        direction = "positive" if outer.strand == 1 else "negative"
        intron_word = "one-intron" if len(parts) == 2 else "two-intron"
        if not self._accept_with_coverage_warning(
            cds_location,
            reference_length,
            name=evidence.name,
            label=f"{direction} {intron_word} PCG",
            allow_redundant=True,
        ):
            return []
        if complete_match is not None:
            self._noncanonical_start_warning(
                evidence.name, cds_location, f"{intron_word} PCG"
            )
        repeat_eligible = is_complete_cds_sequence(
            cds_location.extract(self.target.sequence)
        )
        if lost_intron and self.warnings is not None:
            direction = "positive" if outer.strand == 1 else "negative"
            self.warnings.append(
                f"Warning: {evidence.name} ({direction} one-intron PCG) lost intron!"
            )
        return [
            ResolvedFeature(
                evidence.name, "gene", outer, repeat_eligible=repeat_eligible
            ),
            ResolvedFeature(
                evidence.name, "CDS", cds_location, evidence.product, repeat_eligible
            ),
        ]

    @staticmethod
    def _all_junctions_contiguous(parts: list[SimpleLocation]) -> bool:
        """Return whether every reference intron collapsed in target space."""
        if len(parts) < 2 or any(part.strand not in {-1, 1} for part in parts):
            return False
        if len({part.strand for part in parts}) != 1:
            return False
        if parts[0].strand == 1:
            return all(
                int(second.start) <= int(first.end) for first, second in pairwise(parts)
            )
        return all(
            int(first.start) <= int(second.end) for first, second in pairwise(parts)
        )

    def _recover_missing_first_exon_parts(
        self,
        evidence: LocusEvidence,
        exon_matches: tuple[MatchedFeature, ...],
        gene_match: MatchedFeature | None,
    ) -> list[SimpleLocation] | None:
        """Port PGA's positive two-exon fallback when exon 1 has no protein HSP.

        PGA retains this short partial CDS instead of locally aligning the
        absent exon.  Its boundaries come from two independent witnesses: the
        nearest in-frame start codon before the nucleotide-gene HSP and the
        first in-frame stop codon after the exon-2 protein HSP.  The splice
        edge is then shifted by the reference first-exon phase.
        """
        source = exon_matches[0].reference.source_feature
        if (
            gene_match is None
            or source is None
            or not isinstance(source.location, CompoundLocation)
            or len(source.location.parts) != 2
            or {match.reference.exon_number for match in exon_matches} != {2}
        ):
            return None
        first_length = int(source.location.parts[0].end) - int(
            source.location.parts[0].start
        )
        if not 0 < first_length < _MINIMUM_CDS_LENGTH:
            return None
        if evidence.name in {"rpl16", "petB", "petD"}:
            return None
        reference = gene_match.reference.nucleotide_sequence
        if reference and len(reference) >= first_length:
            recovered = recover_two_exon_boundaries(
                self.target, gene_match, exon_matches[0], reference[:first_length]
            )
            if recovered or evidence.protein_matches:
                return recovered
        gene_location = recover_hsp_location(gene_match)
        second_location = recover_hsp_location(exon_matches[0])
        if gene_location.strand != second_location.strand or gene_location.strand != 1:
            return None

        sequence = str(self.target.sequence).upper()
        # The Perl scan is framed by the gene HSP start, then walks left to
        # its nearest canonical start codon.  Coordinates here are zero-based
        # half-open, unlike the one-based positions in PGA_v2.pl.
        start: int | None = None
        lower_bound = max(0, int(gene_location.start) - 9_000)
        for position in range(int(gene_location.start), lower_bound - 1, -3):
            if sequence[position : position + 3] in CANONICAL_START_CODONS:
                start = position
                break
        if start is None:
            return None

        stop_end: int | None = None
        for position in range(int(second_location.start), len(sequence) - 2, 3):
            if sequence[position : position + 3] in CANONICAL_STOP_CODONS:
                stop_end = position + 3
                break
        if stop_end is None:
            return None

        phase = first_length % 3
        second_start = int(second_location.start) - ((3 - phase) % 3)
        first_end = int(gene_location.start) + first_length + 1
        if not (start < first_end <= second_start < stop_end <= len(sequence)):
            return None
        return [
            SimpleLocation(start, first_end, strand=1),
            SimpleLocation(second_start, stop_end, strand=1),
        ]

    def _missing_first_exon_residual(
        self,
        evidence: LocusEvidence,
        exon_matches: tuple[MatchedFeature, ...],
        gene_match: MatchedFeature | None,
    ) -> SimpleLocation | None:
        """Recover PGA's single residual for a missing short first exon."""
        source = exon_matches[0].reference.source_feature
        if (
            gene_match is None
            or source is None
            or not isinstance(source.location, CompoundLocation)
            or len(source.location.parts) != 2
            or {match.reference.exon_number for match in exon_matches} != {2}
        ):
            return None
        first_length = int(source.location.parts[0].end) - int(
            source.location.parts[0].start
        )
        if first_length >= 60:
            return None
        complete = next(
            (
                match
                for match in evidence.protein_matches
                if match.reference.source_feature is not None
                and str(match.reference.source_feature.location) == str(source.location)
            ),
            None,
        )
        if complete is None or complete.reference.nucleotide_sequence is None:
            return None
        observed = exon_matches[0]
        gene_location = recover_hsp_location(gene_match)
        observed_location = recover_hsp_location(observed)
        if gene_location.strand != 1 or observed_location.strand != 1:
            return None
        first_reference = str(
            complete.reference.nucleotide_sequence[:first_length]
        ).upper()
        sequence = str(self.target.sequence).upper()
        anchor_window = sequence[
            max(0, int(gene_location.start) - 9_000) : int(gene_location.start) + 60
        ]
        if first_reference in anchor_window:
            return None
        phase = first_length % 3
        if phase == 0:
            return None
        start = int(gene_location.start) if phase == 1 else int(observed_location.start)
        scan_start = int(observed_location.start)
        if start != scan_start:
            scan_start = max(scan_start, start + ((3 - phase) % 3))
        limit = min(len(sequence), int(gene_location.end))
        for position in range(scan_start, limit - 2, 3):
            if sequence[position : position + 3] in {"TAA", "TAG", "TGA"}:
                return SimpleLocation(start, position + 3, strand=1)
        return None

    def _distant_three_exon_remnant(
        self,
        exon_matches: tuple[MatchedFeature, ...],
    ) -> SimpleLocation | None:
        """Recover PGA's middle-exon remnant for a rejected three-exon CDS."""
        source = exon_matches[0].reference.source_feature
        if (
            source is None
            or not isinstance(source.location, CompoundLocation)
            or len(source.location.parts) != 3
        ):
            return None
        middle = next(
            (match for match in exon_matches if match.reference.exon_number == 2), None
        )
        if middle is None:
            return None
        location = recover_hsp_location(middle)
        if location.strand == 1:
            start = int(location.start) - (middle.hit.query_start - 1) * 3
            if start < 0:
                return None
            return SimpleLocation(start, int(location.end), strand=1)
        if location.strand == -1:
            return SimpleLocation(int(location.start), int(location.end) + 1, strand=-1)
        return None

    def _shared_exon_match(self, evidence: LocusEvidence) -> MatchedFeature | None:
        """Use the independent short CDS HSP as the trans-spliced shared exon."""
        candidates = [
            match
            for match in evidence.simple_protein_matches
            if match.reference.nucleotide_sequence is not None
        ]
        if not candidates:
            return None
        return min(
            candidates,
            key=lambda match: (
                len(match.reference.nucleotide_sequence or match.reference.sequence),
                -match.hit.identity,
                match.hit.subject_interval,
            ),
        )

    def _resolve_trans_spliced_cds(
        self, evidence: LocusEvidence
    ) -> list[ResolvedFeature]:
        shared_match = self._shared_exon_match(evidence)
        if shared_match is None:
            return []
        shared_exon = recover_hsp_location(shared_match)
        shared_reference_length = len(
            shared_match.reference.nucleotide_sequence
            or shared_match.reference.sequence
        )
        direction = "positive" if shared_exon.strand == 1 else "negative"
        if not self._accept_with_coverage_warning(
            shared_exon,
            shared_reference_length,
            name=evidence.name,
            label=f"{direction} no-intron PCG",
            allow_redundant=True,
        ):
            return []
        resolved: list[ResolvedFeature] = []
        for group in evidence.cds_groups:
            if len(group) < 2 or len({m.hit.subject_strand for m in group}) > 1:
                return [
                    ResolvedFeature(evidence.name, "gene", shared_exon),
                    ResolvedFeature(
                        evidence.name, "CDS", shared_exon, evidence.product
                    ),
                ]
            parts = recover_spliced_cds_parts(self.target, list(group))
            if not parts:
                continue
            # PGA's forward shared exon may join the observed complement tail
            # directly.  The inverse orientation requires an IR witness;
            # otherwise it is independent evidence rather than a transcript.
            if (
                any(part.strand != shared_exon.strand for part in parts)
                and shared_exon.strand == -1
                and self.inverted_repeat is None
            ):
                continue
            first = group[0]
            if first.hit.query_start > 1:
                # PGA uses a three-residue anchor around the tail's coding start.
                edge = first.hit.subject_start
                strand = first.hit.subject_strand
                offset = edge - 31 if strand > 0 else edge - 30
                window = self.target.sequence[offset : offset + 60]
                if strand < 0:
                    window = window.reverse_complement()
                peptide = str(window.translate(table=11))
                for shift in range(min(7, len(first.reference.sequence) - 2)):
                    motif = str(first.reference.sequence[shift : shift + 3])
                    index = peptide.find(motif)
                    if index < 0:
                        continue
                    boundary = edge + strand * (index - shift - 10) * 3
                    if strand > 0 and 1 <= boundary <= parts[0].end:
                        parts[0] = SimpleLocation(boundary - 1, parts[0].end, strand=1)
                    elif strand < 0 and parts[0].start < boundary <= len(
                        self.target.sequence
                    ):
                        parts[0] = SimpleLocation(parts[0].start, boundary, strand=-1)
                    break
            tail_outer = _outer_location(parts)
            mapped = self._mapped_tail(parts, tail_outer)
            # PGA sorts segments by genomic position before linking the short first segment.
            if (
                min([tail_outer.start] + [p.start for p in mapped or []])
                < shared_exon.start
            ):
                continue
            tail_parts = [tail_outer] if _lost_single_intron(parts) else parts
            resolved.extend(
                (
                    ResolvedFeature(
                        evidence.name,
                        "gene",
                        CompoundLocation([shared_exon, tail_outer], operator="join"),
                    ),
                    ResolvedFeature(
                        evidence.name,
                        "CDS",
                        CompoundLocation([shared_exon, *tail_parts], operator="join"),
                        evidence.product,
                        True,
                    ),
                )
            )
            if mapped is None:
                continue
            mapped_outer = _outer_location(mapped)
            mapped_parts = [mapped_outer] if _lost_single_intron(mapped) else mapped
            resolved.extend(
                (
                    ResolvedFeature(
                        evidence.name,
                        "gene",
                        CompoundLocation([shared_exon, mapped_outer], operator="join"),
                    ),
                    ResolvedFeature(
                        evidence.name,
                        "CDS",
                        CompoundLocation([shared_exon, *mapped_parts], operator="join"),
                        evidence.product,
                        True,
                    ),
                )
            )
        return resolved

    def _resolve_unlinked_trans_spliced_cds(
        self, evidence: LocusEvidence
    ) -> list[ResolvedFeature]:
        """Emit the legacy ``link=N`` representation of trans-spliced evidence.

        PGA writes the short shared CDS HSP as an independent feature and each
        compound tail as its own gene/CDS pair, then only renames the emitted
        fragments.  It does not run those fragments through the normal CDS
        coverage or start-codon diagnostics.  This strategy is selected from
        evidence topology, not from a gene-name exception.
        """

        resolved: list[ResolvedFeature] = []
        shared_match = self._shared_exon_match(evidence)
        if shared_match is not None:
            shared_exon = recover_hsp_location(shared_match)
            resolved.extend(
                (
                    ResolvedFeature(
                        evidence.name, "gene", shared_exon, repeat_eligible=False
                    ),
                    ResolvedFeature(
                        evidence.name,
                        "CDS",
                        shared_exon,
                        evidence.product,
                        repeat_eligible=False,
                    ),
                )
            )
        for group in evidence.cds_groups:
            parts = recover_spliced_cds_parts(self.target, list(group))
            if not parts:
                continue
            outer = _outer_location(parts)
            resolved.extend(
                (
                    ResolvedFeature(evidence.name, "gene", outer),
                    ResolvedFeature(
                        evidence.name,
                        "CDS",
                        CompoundLocation(parts, operator="join"),
                        evidence.product,
                    ),
                )
            )
        return resolved

    def _mapped_tail(
        self,
        parts: list[SimpleLocation],
        outer: SimpleLocation,
    ) -> list[SimpleLocation] | None:
        start, end = int(outer.start) + 1, int(outer.end)
        sequence = str(self.target.sequence).upper()
        genomic = sequence[int(outer.start) : int(outer.end)]
        reverse_copy = str(Seq(genomic).reverse_complement())
        cursor = 0
        while reverse_copy:
            position = sequence.find(reverse_copy, cursor)
            if position < 0:
                break
            cursor = position + 1
            candidate_start, candidate_end = position, position + len(reverse_copy)
            if candidate_end <= int(outer.start) or candidate_start >= int(outer.end):
                return [
                    SimpleLocation(
                        candidate_start + int(outer.end) - int(part.end),
                        candidate_start + int(outer.end) - int(part.start),
                        strand=-part.strand if part.strand is not None else None,
                    )
                    for part in parts
                ]
        if self.inverted_repeat is None:
            return None
        if self.inverted_repeat.contains_first(start, end):
            mapped = [
                _map_location(
                    part,
                    self.inverted_repeat,
                    from_first=True,
                    sequence_length=len(self.target.sequence),
                )
                for part in parts
            ]
        elif self.inverted_repeat.contains_second(start, end):
            mapped = [
                _map_location(
                    part,
                    self.inverted_repeat,
                    from_first=False,
                    sequence_length=len(self.target.sequence),
                )
                for part in parts
            ]
        else:
            return None
        simple_parts = [part for part in mapped if isinstance(part, SimpleLocation)]
        if len(simple_parts) != len(mapped):
            return None
        span = _outer_location(simple_parts)
        return (
            simple_parts
            if sequence[int(span.start) : int(span.end)] == reverse_copy
            else None
        )

    def _resolve_spliced_rna(self, evidence: LocusEvidence) -> list[ResolvedFeature]:
        resolved: list[ResolvedFeature] = []
        for group in evidence.rna_groups:
            if len(group) < 2:
                continue
            parts = [_full_nucleotide_query_location(match) for match in group]
            outer = _outer_location(parts)
            gene_match = next(iter(evidence.gene_matches), None)
            gene_location = (
                recover_hsp_location(gene_match) if gene_match is not None else None
            )
            inconsistent_parts = (
                gene_location is not None
                and gene_location.strand in {-1, 1}
                and any(part.strand != gene_location.strand for part in parts)
            )
            exon_outside_gene = gene_location is not None and any(
                int(part.start) < int(gene_location.start)
                or int(part.end) > int(gene_location.end)
                for part in parts
            )
            partial_gene_boundary_witness = (
                gene_match is not None
                and gene_match.hit.query_start > 1
                and gene_match.hit.alignment_length < 500
            )
            if _outer_span(parts) >= 3_000 and not inconsistent_parts:
                # Same-strand exon HSPs separated by several kilobases are
                # unrelated evidence in PGA's intron-containing tRNA path.
                continue
            missing_anchor = (
                evidence.rna_kind == "tRNA"
                and gene_location == outer
                and len(group) == 2
                and any(not trna_anchor_found(self.target, match) for match in group)
            )
            if (
                missing_anchor
                or inconsistent_parts
                or (exon_outside_gene and partial_gene_boundary_witness)
            ):
                fallback = self._spliced_rna_boundary_fallback(gene_location)
                if fallback is not None:
                    fallback_outer, fallback_parts = fallback
                    direction = "positive" if fallback_outer.strand == 1 else "negative"
                    self._warning_once(
                        f"Warning: {evidence.name} ({direction} one-intron tRNA) "
                        "must be checked due to non-identical boundary with reference!"
                    )
                    resolved.extend(
                        (
                            ResolvedFeature(evidence.name, "gene", fallback_outer),
                            ResolvedFeature(
                                evidence.name,
                                evidence.rna_kind or "tRNA",
                                CompoundLocation(fallback_parts, operator="join"),
                                evidence.product,
                            ),
                        )
                    )
                    continue
                direction = "positive" if outer.strand == 1 else "negative"
                self._warning_once(
                    f"Warning: {evidence.name} ({direction} one-intron tRNA) "
                    "has not been annotated due to two far exons!"
                )
                continue
            location = CompoundLocation(parts, operator="join")
            resolved.extend(
                (
                    ResolvedFeature(evidence.name, "gene", outer),
                    ResolvedFeature(
                        evidence.name,
                        evidence.rna_kind or "tRNA",
                        location,
                        evidence.product,
                    ),
                )
            )
        return resolved

    @staticmethod
    def _spliced_rna_boundary_fallback(
        gene_location: SimpleLocation | None,
    ) -> tuple[SimpleLocation, list[SimpleLocation]] | None:
        """Port PGA's two-terminal-fragment fallback for inconsistent tRNA HSPs."""
        if gene_location is None or gene_location.strand not in {-1, 1}:
            return None
        start, end = int(gene_location.start), int(gene_location.end)
        if end - start < 70:
            return None
        if gene_location.strand > 0:
            parts = [
                SimpleLocation(start, start + 38, strand=1),
                SimpleLocation(end - 38, end, strand=1),
            ]
        else:
            parts = [
                SimpleLocation(end - 38, end, strand=-1),
                SimpleLocation(start, start + 38, strand=-1),
            ]
        return gene_location, parts

    def _resolve_single_rna(self, evidence: LocusEvidence) -> list[ResolvedFeature]:
        kind = evidence.rna_kind
        if kind is None:
            return []
        anchors = evidence.gene_matches or evidence.rna_matches
        reference_match = max(evidence.rna_matches or anchors, key=_reference_order)
        reference = (
            reference_match.reference.nucleotide_sequence
            or reference_match.reference.sequence
        )
        resolved: list[ResolvedFeature] = []
        for anchor in anchors:
            location = (
                recover_rna_location(self.target, anchor, reference=reference)
                if kind == "rRNA"
                else recover_trna_location(self.target, anchor, reference=reference)
            )
            span = abs(int(location.end) - int(location.start))
            anchored = (
                rna_anchor_found(self.target, anchor, reference)
                if kind == "rRNA"
                else trna_anchor_found(self.target, anchor, reference)
            )
            if kind == "rRNA":
                direction = "positive" if location.strand == 1 else "negative"
                if not self._accept_with_coverage_warning(
                    location,
                    len(reference),
                    name=evidence.name,
                    label=f"{direction} rRNA",
                    allow_redundant=True,
                ):
                    continue
                if not anchored:
                    direction = "positive" if location.strand == 1 else "negative"
                    self._warning_once(
                        f"Warning: {evidence.name} ({direction} rRNA) must be checked due to non-identical boundary with reference!"
                    )
            if kind == "tRNA" and span < 70:
                direction = "positive" if location.strand == 1 else "negative"
                self._warning_once(
                    f"Warning: {evidence.name} ({direction} no-intron tRNA) has not been annotated due to short length!"
                )
                continue
            if kind == "tRNA" and not anchored:
                direction = "positive" if location.strand == 1 else "negative"
                self._warning_once(
                    f"Warning: {evidence.name} ({direction} no-intron tRNA) must be checked due to non-identical boundary with reference!"
                )
            resolved.extend(
                (
                    ResolvedFeature(evidence.name, "gene", location),
                    ResolvedFeature(evidence.name, kind, location, evidence.product),
                )
            )
        return resolved

    def _expand_repeat_copies(
        self, features: list[ResolvedFeature]
    ) -> list[ResolvedFeature]:
        """Reproduce PGA's forward/reverse-complement exact-copy scan."""
        sequence = str(self.target.sequence).upper()
        reverse_complement = str(Seq(sequence).reverse_complement())
        sequence_length = len(sequence)
        expanded = list(features)
        known = {_resolution_key(feature) for feature in expanded}
        for feature in features:
            if not feature.repeat_eligible:
                continue
            location = feature.location
            if location.strand not in {-1, 1}:
                continue
            length = int(location.end) - int(location.start)
            if length <= 0 or int(location.end) > sequence_length:
                continue
            genomic_string = sequence[int(location.start) : int(location.end)]
            outer_start = int(location.start)
            outer_end = int(location.end)
            for haystack, reverse in ((sequence, False), (reverse_complement, True)):
                cursor = 0
                while True:
                    position = haystack.find(genomic_string, cursor)
                    if position < 0 or position >= sequence_length - length:
                        break
                    cursor = position + 1
                    if not reverse and position == outer_start:
                        continue
                    candidate_start = (
                        position if not reverse else sequence_length - position - length
                    )
                    candidate_end = (
                        position + length if not reverse else sequence_length - position
                    )
                    candidate_strand = -location.strand if reverse else location.strand
                    if not (
                        candidate_end <= outer_start or candidate_start >= outer_end
                    ):
                        continue
                    mapped = self._copy_location(
                        location,
                        candidate_start,
                        candidate_end,
                        candidate_strand,
                        outer_start,
                        outer_end,
                    )
                    duplicate = ResolvedFeature(
                        feature.name,
                        feature.feature_type,
                        mapped,
                        feature.product,
                        feature.repeat_eligible,
                    )
                    if _resolution_key(duplicate) not in known:
                        expanded.append(duplicate)
                        known.add(_resolution_key(duplicate))
        return expanded

    @staticmethod
    def _copy_location(
        location: FeatureLocation,
        candidate_start: int,
        candidate_end: int,
        candidate_strand: int,
        outer_start: int,
        outer_end: int,
    ) -> FeatureLocation:
        if not isinstance(location, CompoundLocation):
            return SimpleLocation(
                candidate_start, candidate_end, strand=candidate_strand
            )
        flip = candidate_strand != location.strand
        parts: list[SimpleLocation] = []
        for part in location.parts:
            if flip:
                start = candidate_start + (outer_end - int(part.end))
                end = candidate_start + (outer_end - int(part.start))
            else:
                start = candidate_start + (int(part.start) - outer_start)
                end = candidate_start + (int(part.end) - outer_start)
            parts.append(SimpleLocation(start, end, strand=candidate_strand))
        return CompoundLocation(parts, operator=location.operator)

    @staticmethod
    def _deduplicate(features: list[ResolvedFeature]) -> list[ResolvedFeature]:
        deduplicated: list[ResolvedFeature] = []
        known: set[tuple[str, str, str, str | None]] = set()
        for feature in features:
            key = _resolution_key(feature)
            if key not in known:
                deduplicated.append(feature)
                known.add(key)
        return deduplicated


def resolve_annotations(
    target: TargetSequence,
    matches: list[MatchedFeature],
    config: AnnotationConfig,
    *,
    warnings: list[str] | None = None,
    inverted_repeat: InvertedRepeat | None = None,
) -> list[ResolvedFeature]:
    """Resolve all selected evidence before GenBank assembly begins."""
    return AnnotationResolver(target, config, warnings, inverted_repeat).resolve(
        matches
    )
