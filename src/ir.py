"""Inverted-repeat discovery and coordinate mapping."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from blast import BlastRunner, parse_outfmt6
from pga_io import write_fasta


@dataclass(frozen=True, slots=True)
class InvertedRepeat:
    """The two plastome repeat copies in one-based inclusive coordinates."""

    first_start: int
    first_end: int
    second_start: int
    second_end: int

    @property
    def length(self) -> int:
        return self.first_end - self.first_start + 1

    def contains_first(self, start: int, end: int) -> bool:
        return self.first_start <= start and end <= self.first_end

    def contains_second(self, start: int, end: int) -> bool:
        return self.second_start <= start and end <= self.second_end

    def map_coordinate(self, coordinate: int, *, from_first: bool) -> int:
        if from_first:
            return coordinate + (self.second_start - self.first_start)
        return coordinate - (self.second_start - self.first_start)

    def map_interval(
        self, start: int, end: int, *, from_first: bool
    ) -> tuple[int, int]:
        """Map one-based inclusive coordinates across the inverted copies."""
        if from_first:
            source_start = self.first_start
            destination_end = self.second_end
        else:
            source_start = self.second_start
            destination_end = self.first_end
        offset_start = start - source_start
        offset_end = end - source_start
        return destination_end - offset_end, destination_end - offset_start


def find_inverted_repeat(
    record: SeqRecord,
    runner: BlastRunner,
    work_dir: Path,
    *,
    minimum_length: int,
    identity: float = 99.0,
) -> InvertedRepeat | None:
    """Reproduce PGA's doubled-sequence self-BLAST IR selection rule."""
    sequence = str(record.seq).upper()
    if not sequence:
        return None
    doubled = SeqRecord(Seq(sequence + sequence), id=record.id, description=record.id)
    doubled_path = work_dir / "ir_doubled.fasta"
    database_prefix = work_dir / "ir_doubled"
    output_path = work_dir / "ir.blast.tsv"
    write_fasta(doubled, doubled_path)
    runner.make_database(
        doubled_path, database_prefix, log_path=work_dir / "makeblastdb.ir.log"
    )
    runner._run(
        [
            str(runner.paths.blastn),
            "-task",
            "blastn",
            "-query",
            str(doubled_path),
            "-db",
            str(database_prefix),
            "-outfmt",
            "6",
            "-perc_identity",
            str(identity),
            "-out",
            str(output_path),
        ],
        log_path=work_dir / "screen.log",
    )

    candidates = {}
    for hit in parse_outfmt6(output_path):
        if (
            hit.alignment_length >= minimum_length
            and hit.alignment_length not in {len(sequence), len(sequence) * 2}
            and hit.query_end <= len(sequence)
            and hit.subject_end <= len(sequence)
            and hit.query_start < hit.subject_start
        ):
            candidates[hit.alignment_length] = hit
    if not candidates:
        return None

    hit = candidates[max(candidates)]
    first_start, first_end = hit.query_start, hit.query_end
    second_start, second_end = hit.subject_start, hit.subject_end
    if second_start > len(sequence):
        second_start -= len(sequence)
        second_end -= len(sequence)
    return InvertedRepeat(
        first_start,
        first_end,
        min(second_start, second_end),
        max(second_start, second_end),
    )
