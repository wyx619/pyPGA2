"""Extract reference features and BLAST query sequences from GenBank records."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Iterable
from dataclasses import replace
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqFeature import (
    AfterPosition,
    BeforePosition,
    CompoundLocation,
    SeqFeature,
    SimpleLocation,
)
from Bio.SeqRecord import SeqRecord

from models import FeatureKind, ReferenceFeature
from pga_io import discover_genbank_files, read_genbank


def _qualifier(feature: SeqFeature, key: str) -> str | None:
    values = feature.qualifiers.get(key, [])
    if not values:
        return None
    value = values[0]
    return str(value).strip() or None


def _gene_name(feature: SeqFeature) -> str | None:
    return (
        _qualifier(feature, "gene")
        or _qualifier(feature, "locus_tag")
        or _qualifier(feature, "label")
    )


def _feature_kind(feature: SeqFeature) -> FeatureKind | None:
    if feature.type in {"gene", "CDS", "tRNA", "rRNA"}:
        return feature.type  # type: ignore[return-value]
    return None


def _protein_sequence(feature: SeqFeature, record: SeqRecord) -> Seq:
    nucleotide = feature.extract(record.seq).upper()
    return _translate_legacy(nucleotide)


def _translate_legacy(nucleotide: Seq, *, offset: int = 0) -> Seq:
    """Translate with PGA's exon phase and incomplete-codon behavior.

    The Perl implementation advances through every remaining base in steps of
    three and emits ``X`` for an incomplete terminal codon. Biopython requires
    complete codons, so pad only for translation while retaining the original
    nucleotide coordinates.
    """
    coding = nucleotide[offset:].upper()
    remainder = len(coding) % 3
    if remainder:
        coding += Seq("N" * (3 - remainder))
    return coding.translate(table=11, to_stop=False)


def _protein_exon_sequence(nucleotide: Seq, exon_number: int) -> Seq:
    # PGA shifts only exon 2 by its own phase before translating. Exons 1 and
    # 3 start at their first base, including a terminal X for partial codons.
    offset = len(nucleotide) % 3 if exon_number == 2 else 0
    return _translate_legacy(nucleotide, offset=offset)


def _exon_parts(feature: SeqFeature) -> list[SimpleLocation]:
    location = feature.location
    if isinstance(location, CompoundLocation):
        return list(location.parts)
    return [location] if location is not None else []


def _split_linked_rps12(entries: list[SeqFeature]) -> list[SeqFeature]:
    """Recover the shared exon and each two-exon tail of linked rps12 CDSs."""
    shared = None
    tails = []
    for entry in entries:
        parts = _exon_parts(entry)
        if len(parts) != 3:
            return []
        # PGA classifies the three segments by end - start, not their order
        # in the GenBank join (which can differ between repeat copies).
        short, first, long = sorted(parts, key=len)
        if not (len(short) - 1 < 50 < len(first) - 1 < 200 < len(long) - 1):
            return []
        if shared is not None and first != shared.location:
            return []
        if shared is None:
            shared = SeqFeature(first, type="CDS", qualifiers=entry.qualifiers)
        tails.append(
            SeqFeature(
                CompoundLocation([long, short]), type="CDS", qualifiers=entry.qualifiers
            )
        )
    return [shared, *tails] if shared is not None else []


def _logical_features(record: SeqRecord) -> list[SeqFeature]:
    """Merge origin fragments and separate shared trans-spliced CDS segments."""
    candidates: dict[tuple[str, str], list[SeqFeature]] = defaultdict(list)
    for feature in record.features:
        name = _gene_name(feature)
        if name and _feature_kind(feature) is not None and feature.location is not None:
            candidates[(feature.type, name)].append(feature)

    merged_for: dict[int, list[SeqFeature]] = {}
    consumed: set[int] = set()
    for key, entries in candidates.items():
        if key == ("CDS", "rps12") and (split := _split_linked_rps12(entries)):
            merged_for[record.features.index(entries[0])] = split
            consumed.update(id(entry) for entry in entries)
            continue
        start_edge = next(
            (
                feature
                for feature in entries
                if feature.location is not None
                and len(feature.location.parts) == 1
                and isinstance(feature.location.parts[0].start, BeforePosition)
                and int(feature.location.parts[0].start) == 0
            ),
            None,
        )
        end_edge = next(
            (
                feature
                for feature in entries
                if feature.location is not None
                and len(feature.location.parts) == 1
                and isinstance(feature.location.parts[0].end, AfterPosition)
                and int(feature.location.parts[0].end) == len(record)
            ),
            None,
        )
        if start_edge is None or end_edge is None:
            continue
        assert start_edge.location is not None and end_edge.location is not None
        strand = start_edge.location.strand
        if strand != end_edge.location.strand or strand not in {-1, 1}:
            continue
        ordered = (
            [end_edge.location, start_edge.location]
            if strand > 0
            else [start_edge.location, end_edge.location]
        )
        merged = SeqFeature(
            location=CompoundLocation(ordered, operator="join"),
            type=start_edge.type,
            qualifiers=dict(start_edge.qualifiers),
        )
        first_index = min(
            record.features.index(start_edge), record.features.index(end_edge)
        )
        merged_for[first_index] = [merged]
        consumed.update({id(start_edge), id(end_edge)})

    logical: list[SeqFeature] = []
    for index, feature in enumerate(record.features):
        if index in merged_for:
            logical.extend(merged_for[index])
        if id(feature) not in consumed:
            logical.append(feature)
    return logical


def extract_reference_features(records: Iterable[SeqRecord]) -> list[ReferenceFeature]:
    """Create query entries corresponding to PGA's four query FASTA groups."""
    features: list[ReferenceFeature] = []
    used_ids: set[str] = set()
    for record in records:
        record_id = record.id
        if record_id is None:
            raise ValueError("Reference record has no identifier")
        # Different reference files can carry the same accession. Keep their
        # votes independent without changing the source GenBank records.
        suffix = 2
        while record_id in used_ids:
            record_id = f"{record.id}_{suffix}"
            suffix += 1
        used_ids.add(record_id)
        for feature in _logical_features(record):
            kind = _feature_kind(feature)
            name = _gene_name(feature)
            if kind is None or not name or feature.location is None:
                continue
            sequence = feature.extract(record.seq).upper()
            if not sequence:
                continue
            # A terminal partial feature can contain fewer bases than BLAST's
            # useful nucleotide seed length. The legacy script effectively
            # ignores those fragments while retaining the substantial copy.
            if kind in {"gene", "tRNA", "rRNA"} and len(sequence) < 20:
                continue
            product = _qualifier(feature, "product")

            if kind in {"tRNA", "rRNA"}:
                parts = _exon_parts(feature)
                wraps_origin = (
                    len(parts) > 1
                    and any(int(part.start) == 0 for part in parts)
                    and any(int(part.end) == len(record) for part in parts)
                )
                if kind == "tRNA" and len(parts) > 1 and not wraps_origin:
                    # PGA sends each intron-containing tRNA exon to blastn. A
                    # spliced whole-tRNA query would return only one HSP under
                    # max_hsps=1 and loses the other exon entirely.
                    for exon_number, part in enumerate(parts, start=1):
                        exon_sequence = part.extract(record.seq).upper()
                        if exon_sequence:
                            features.append(
                                ReferenceFeature(
                                    name=name,
                                    kind=kind,
                                    record_id=record_id,
                                    location=part,
                                    sequence=exon_sequence,
                                    query_kind="nucleotide_rna",
                                    product=product,
                                    nucleotide_sequence=exon_sequence,
                                    exon_number=exon_number,
                                    source_feature=feature,
                                )
                            )
                else:
                    features.append(
                        ReferenceFeature(
                            name=name,
                            kind=kind,
                            record_id=record_id,
                            location=feature.location,
                            sequence=sequence,
                            query_kind="nucleotide_rna",
                            product=product,
                            nucleotide_sequence=sequence,
                            source_feature=feature,
                        )
                    )
                continue

            if kind == "gene":
                features.append(
                    ReferenceFeature(
                        name=name,
                        kind=kind,
                        record_id=record_id,
                        location=feature.location,
                        sequence=sequence,
                        query_kind="nucleotide_gene",
                        product=product,
                        nucleotide_sequence=sequence,
                        source_feature=feature,
                    )
                )
                continue

            protein = _protein_sequence(feature, record)
            if protein:
                features.append(
                    ReferenceFeature(
                        name=name,
                        kind=kind,
                        record_id=record_id,
                        location=feature.location,
                        sequence=protein,
                        query_kind="protein_cds",
                        product=product,
                        nucleotide_sequence=sequence,
                        source_feature=feature,
                    )
                )

            parts = _exon_parts(feature)
            if len(parts) > 1:
                for exon_number, part in enumerate(parts, start=1):
                    exon_sequence = part.extract(record.seq).upper()
                    exon_protein = _protein_exon_sequence(exon_sequence, exon_number)
                    if exon_protein:
                        features.append(
                            ReferenceFeature(
                                name=name,
                                kind=kind,
                                record_id=record_id,
                                location=part,
                                sequence=exon_protein,
                                query_kind="protein_exon",
                                product=product,
                                nucleotide_sequence=exon_sequence,
                                exon_number=exon_number,
                                source_feature=feature,
                            )
                        )
    return [
        replace(feature, source_order=index) for index, feature in enumerate(features)
    ]


def load_reference_features(reference_dir: Path) -> list[ReferenceFeature]:
    all_features = extract_reference_features(
        record
        for path in discover_genbank_files(reference_dir)
        for record in read_genbank(path)
    )
    if not all_features:
        raise ValueError(
            f"No supported gene/CDS/tRNA/rRNA features found in {reference_dir}"
        )
    return all_features


def unique_reference_features(
    features: list[ReferenceFeature],
) -> list[ReferenceFeature]:
    """Prefer one stable query per logical reference key and query class."""
    selected: dict[tuple[str, str, str, str], ReferenceFeature] = {}
    for feature in features:
        # Identical queries from different references each carry a coordinate vote.
        key = (
            feature.record_id,
            feature.reference_key,
            feature.query_kind,
            str(feature.sequence),
        )
        selected.setdefault(key, feature)
    return sorted(
        selected.values(),
        key=lambda item: (item.query_kind, item.reference_key, item.record_id),
    )


def group_reference_features(
    features: list[ReferenceFeature],
) -> dict[str, list[ReferenceFeature]]:
    groups: dict[str, list[ReferenceFeature]] = defaultdict(list)
    for feature in unique_reference_features(features):
        groups[feature.query_kind].append(feature)
    return dict(groups)
