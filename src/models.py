"""Domain models used to keep parsing and annotation logic independent of I/O."""

from __future__ import annotations

from dataclasses import dataclass, field
from hashlib import sha1
from pathlib import Path
from typing import Literal

from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

FeatureLocation = SimpleLocation | CompoundLocation
FeatureKind = Literal["gene", "CDS", "tRNA", "rRNA"]
QueryKind = Literal["nucleotide_rna", "nucleotide_gene", "protein_cds", "protein_exon"]


@dataclass(frozen=True, slots=True)
class ReferenceFeature:
    """A reference feature plus the sequence used for one BLAST query."""

    name: str
    kind: FeatureKind
    record_id: str
    location: FeatureLocation
    sequence: Seq
    query_kind: QueryKind
    product: str | None = None
    exon_number: int | None = None
    nucleotide_sequence: Seq | None = field(default=None, repr=False, compare=False)
    source_feature: SeqFeature | None = field(default=None, repr=False, compare=False)
    source_order: int = field(default=0, repr=False, compare=False)

    @property
    def query_id(self) -> str:
        """A stable, BLAST-safe identifier unique within a reference collection."""
        location_key = str(self.location).encode("utf-8")
        location_digest = sha1(location_key, usedforsecurity=False).hexdigest()[:10]
        exon = "whole" if self.exon_number is None else f"exon{self.exon_number}"
        return f"{self.name}__{self.query_kind}__{self.record_id}__{exon}__{location_digest}"

    @property
    def reference_key(self) -> str:
        return (
            self.name if self.exon_number is None else f"{self.name}-{self.exon_number}"
        )


@dataclass(frozen=True, slots=True)
class BlastHit:
    """One tabular BLAST hit (outfmt 6 columns)."""

    query_id: str
    subject_id: str
    identity: float
    alignment_length: int
    mismatches: int
    gap_opens: int
    query_start: int
    query_end: int
    subject_start: int
    subject_end: int
    evalue: float
    bitscore: float

    @property
    def query_coverage(self) -> float:
        """Alignment length divided by the query length is filled by the caller."""
        raise AttributeError(
            "query_coverage needs a query length; use coverage(query_length)"
        )

    def coverage(self, query_length: int) -> float:
        if query_length <= 0:
            return 0.0
        return self.alignment_length / query_length

    @property
    def subject_strand(self) -> int:
        return 1 if self.subject_start <= self.subject_end else -1

    @property
    def subject_interval(self) -> tuple[int, int]:
        return min(self.subject_start, self.subject_end), max(
            self.subject_start, self.subject_end
        )


@dataclass(slots=True)
class TargetSequence:
    """A normalized target sequence, its source path, and retained provenance."""

    path: Path
    record: SeqRecord
    source_qualifiers: dict[str, list[str]] = field(default_factory=dict)

    @property
    def name(self) -> str:
        if self.record.id is None:
            raise ValueError("Target record has no identifier")
        return self.record.id

    @property
    def sequence(self) -> Seq:
        seq = self.record.seq
        if seq is None:
            raise ValueError("Target record has no sequence")
        return seq if isinstance(seq, Seq) else Seq(seq)


@dataclass(slots=True)
class AnnotationResult:
    """Result of annotating one target sequence."""

    target: TargetSequence
    record: SeqRecord
    warnings: list[str] = field(default_factory=list)
    hits: list[BlastHit] = field(default_factory=list)
    reference_gene_count: int = 0
