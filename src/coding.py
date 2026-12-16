"""Recover coding feature boundaries from nucleotide and protein evidence."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from functools import cache

from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, SimpleLocation

from hits import MatchedFeature
from models import FeatureLocation, ReferenceFeature, TargetSequence

CANONICAL_START_CODONS = frozenset({"ATG", "GTG"})
CANONICAL_STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})
_CDS_RECOVERY_WINDOW = 9_000
_CDS_TERMINAL_ANCHOR_LENGTH = 4
_CDS_TERMINAL_ANCHOR_SEARCH = 21
_RNA_ANCHOR_COUNT = 31
_RNA_ANCHOR_LENGTH = 9
_RNA_ANCHOR_WINDOW = 900


@cache
def _alignment_engine() -> PairwiseAligner:
    """Return the shared immutable alignment policy used for boundary recovery."""
    aligner = PairwiseAligner(mode="local")
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -8
    aligner.extend_gap_score = -1
    return aligner


def _fallback_hit_location(match: MatchedFeature) -> SimpleLocation:
    start, end = match.hit.subject_interval
    return SimpleLocation(start - 1, end, strand=match.hit.subject_strand)


def recover_hsp_location(match: MatchedFeature) -> SimpleLocation:
    """Place a selected HSP without introducing a second alignment policy."""
    return _fallback_hit_location(match)


def _aligned_target_span(
    target: TargetSequence,
    match: MatchedFeature,
    reference: Seq,
    *,
    padding: int,
) -> SimpleLocation:
    """Align a reference nucleotide query in a bounded target window."""
    sequence = str(target.sequence).upper()
    low, high = match.hit.subject_interval
    window_start = max(1, low - padding)
    window_end = min(len(sequence), high + padding)
    window = Seq(sequence[window_start - 1 : window_end])
    if match.hit.subject_strand < 0:
        window = window.reverse_complement()
    alignments = _alignment_engine().align(str(reference).upper(), str(window))
    # Local alignment can have many equally scoring placements in repetitive
    # sequence. Anchor the placement to the reported HSP so that an arbitrary
    # first placement at the edge of the search window cannot move a feature.
    hsp_start = (
        (low - window_start) if match.hit.subject_strand > 0 else (window_end - high)
    )
    hsp_end = (
        (high - window_start + 1)
        if match.hit.subject_strand > 0
        else (window_end - low + 1)
    )
    best_alignment = None
    best_key: tuple[int, int, int] | None = None
    for index, candidate in enumerate(alignments):
        target_span = candidate.aligned[1]
        if len(target_span) == 0:
            continue
        candidate_start = int(target_span[0][0])
        candidate_end = int(target_span[-1][1])
        overlap = max(0, min(candidate_end, hsp_end) - max(candidate_start, hsp_start))
        distance = max(0, hsp_start - candidate_end, candidate_start - hsp_end)
        key = (overlap, -distance, -index)
        if best_key is None or key > best_key:
            best_key = key
            best_alignment = candidate
        # A full HSP overlap is the best possible anchor; stop before walking
        # potentially enormous sets of equivalent repetitive alignments.
        if overlap >= hsp_end - hsp_start:
            break
        if index >= 1_023:
            break
    if best_alignment is None:
        return _fallback_hit_location(match)
    target_span = best_alignment.aligned[1]
    if len(target_span) == 0:
        return _fallback_hit_location(match)
    start, end = int(target_span[0][0]), int(target_span[-1][1])
    if match.hit.subject_strand > 0:
        return SimpleLocation(
            window_start - 1 + start, window_start - 1 + end, strand=1
        )
    return SimpleLocation(window_end - end, window_end - start, strand=-1)


def recover_nucleotide_location(
    target: TargetSequence, match: MatchedFeature
) -> SimpleLocation:
    """Recover a full nucleotide-query boundary around its best HSP."""
    reference = match.reference.nucleotide_sequence or match.reference.sequence
    padding = min(2_000, max(100, len(reference)))
    return _aligned_target_span(target, match, reference, padding=padding)


def _slice_window(sequence: str, offset: int, length: int) -> str:
    """Match Perl's bounded ``substr`` behavior for non-wrapping windows."""
    start = max(0, offset)
    return sequence[start : start + length]


def _circular_slice(sequence: str, offset: int, length: int) -> str:
    """Return a circular window using Perl's explicit origin-wrap logic."""
    if not sequence or length <= 0:
        return ""
    offset %= len(sequence)
    repeated = sequence + sequence
    return repeated[offset : offset + length]


def _tail_slice(sequence: str, distance: int, length: int) -> str:
    """Match Perl ``substr($sequence, -$distance, $length)``."""
    start = len(sequence) - distance
    return sequence[start : start + length]


def _trailing_anchor(sequence: str, offset: int, length: int) -> str:
    """Match Perl ``substr($sequence, -$offset, $length)`` at offset ``length``."""
    end = -offset + length
    return sequence[-offset:] if end == 0 else sequence[-offset:end]


def _rna_anchor_location(
    target: TargetSequence, match: MatchedFeature, reference: Seq
) -> FeatureLocation | None:
    """Recover an rRNA boundary using PGA's terminal 9-mer anchor scan."""
    sequence = str(target.sequence).upper()
    query = str(reference).upper()
    if len(sequence) < _RNA_ANCHOR_WINDOW or len(query) < _RNA_ANCHOR_LENGTH:
        return None
    hit = match.hit
    if hit.subject_strand > 0:
        start, end = hit.subject_start, hit.subject_end
        left_window = (
            _slice_window(sequence, start - 801, _RNA_ANCHOR_WINDOW)
            if start >= 801
            else sequence[:_RNA_ANCHOR_WINDOW]
        )
        right_window = _slice_window(sequence, end - 100, _RNA_ANCHOR_WINDOW)
        start_new: int | None = None
        for offset in range(_RNA_ANCHOR_COUNT):
            motif = query[offset : offset + _RNA_ANCHOR_LENGTH]
            for distance in range(_RNA_ANCHOR_LENGTH, _RNA_ANCHOR_WINDOW):
                repeat = _tail_slice(left_window, distance, _RNA_ANCHOR_LENGTH)
                if repeat == motif:
                    start_new = start + 100 - distance - offset
                    break
            if start_new is not None:
                break
        end_new: int | None = None
        for offset in range(_RNA_ANCHOR_LENGTH, _RNA_ANCHOR_COUNT):
            motif = _trailing_anchor(query, offset, _RNA_ANCHOR_LENGTH)
            for position in range(_RNA_ANCHOR_WINDOW):
                if right_window[position : position + _RNA_ANCHOR_LENGTH] == motif:
                    end_new = (
                        end
                        - 100
                        + position
                        + _RNA_ANCHOR_LENGTH
                        + (offset - _RNA_ANCHOR_LENGTH)
                    )
                    break
            if end_new is not None:
                break
        if start_new is None or end_new is None:
            return None
        if start_new > end_new:
            return CompoundLocation(
                [
                    SimpleLocation(start_new - 1, len(sequence), strand=1),
                    SimpleLocation(0, end_new, strand=1),
                ],
                operator="join",
            )
        return SimpleLocation(start_new - 1, end_new, strand=1)

    start, end = hit.subject_start, hit.subject_end
    left_window = _slice_window(sequence, start - 100, _RNA_ANCHOR_WINDOW)
    right_window = (
        _slice_window(sequence, end - 801, _RNA_ANCHOR_WINDOW)
        if end >= 801
        else sequence[:_RNA_ANCHOR_WINDOW]
    )
    left_oriented = str(Seq(left_window).reverse_complement())
    right_oriented = str(Seq(right_window).reverse_complement())
    start_new = None
    for offset in range(_RNA_ANCHOR_COUNT):
        motif = query[offset : offset + _RNA_ANCHOR_LENGTH]
        for distance in range(_RNA_ANCHOR_LENGTH, _RNA_ANCHOR_WINDOW):
            repeat = _tail_slice(left_oriented, distance, _RNA_ANCHOR_LENGTH)
            if repeat == motif:
                start_new = start - 100 + distance + offset
                break
        if start_new is not None:
            break
    end_new = None
    for offset in range(_RNA_ANCHOR_LENGTH, _RNA_ANCHOR_COUNT):
        motif = _trailing_anchor(query, offset, _RNA_ANCHOR_LENGTH)
        for position in range(_RNA_ANCHOR_WINDOW):
            if right_oriented[position : position + _RNA_ANCHOR_LENGTH] == motif:
                end_new = (
                    end
                    + 100
                    - (position + _RNA_ANCHOR_LENGTH)
                    - (offset - _RNA_ANCHOR_LENGTH)
                )
                break
        if end_new is not None:
            break
    if start_new is None or end_new is None:
        return None
    if end_new > start_new:
        return CompoundLocation(
            [
                SimpleLocation(0, start_new, strand=-1),
                SimpleLocation(end_new - 1, len(sequence), strand=-1),
            ],
            operator="join",
        )
    return SimpleLocation(end_new - 1, start_new, strand=-1)


def recover_rna_location(
    target: TargetSequence,
    match: MatchedFeature,
    *,
    reference: Seq | None = None,
) -> FeatureLocation:
    """Recover an rRNA with PGA's anchor rule, falling back to its HSP."""
    reference = (
        reference or match.reference.nucleotide_sequence or match.reference.sequence
    )
    anchored = _rna_anchor_location(target, match, reference)
    if anchored is not None:
        return anchored
    return _fallback_hit_location(match)


def rna_anchor_found(
    target: TargetSequence, match: MatchedFeature, reference: Seq | None = None
) -> bool:
    """Report whether the legacy rRNA anchor scan found both termini."""
    reference = (
        reference or match.reference.nucleotide_sequence or match.reference.sequence
    )
    return _rna_anchor_location(target, match, reference) is not None


def _trna_anchor_location(
    target: TargetSequence, match: MatchedFeature, reference: Seq
) -> FeatureLocation | None:
    """Recover a tRNA boundary with PGA's 60 bp two-terminal-anchor rule."""
    sequence = str(target.sequence).upper()
    query = str(reference).upper()
    if len(query) < _RNA_ANCHOR_LENGTH:
        return None
    length = len(sequence)
    start, end = match.hit.subject_start, match.hit.subject_end
    if match.hit.subject_strand > 0:
        left_window = (
            _circular_slice(sequence, start - 31, 60)
            if start < 31
            else _slice_window(sequence, start - 31, 60)
        )
        right_window = (
            _circular_slice(sequence, end - 30, 60)
            if end > length - 30
            else _slice_window(sequence, end - 30, 60)
        )
        start_new: int | None = None
        for offset in range(31):
            motif = query[offset : offset + _RNA_ANCHOR_LENGTH]
            for distance in range(_RNA_ANCHOR_LENGTH, 60):
                if _tail_slice(left_window, distance, _RNA_ANCHOR_LENGTH) == motif:
                    start_new = start + 30 - distance - offset
                    break
            if start_new is not None:
                break
        end_new: int | None = None
        for offset in range(_RNA_ANCHOR_LENGTH, 31):
            motif = _trailing_anchor(query, offset, _RNA_ANCHOR_LENGTH)
            for position in range(60):
                if right_window[position : position + _RNA_ANCHOR_LENGTH] == motif:
                    end_new = (
                        end
                        - 30
                        + position
                        + _RNA_ANCHOR_LENGTH
                        + (offset - _RNA_ANCHOR_LENGTH)
                    )
                    break
            if end_new is not None:
                break
        if start_new is None or end_new is None:
            return None
        start_new = ((start_new - 1) % length) + 1
        end_new = ((end_new - 1) % length) + 1
        if start_new > end_new:
            return CompoundLocation(
                [
                    SimpleLocation(start_new - 1, length, strand=1),
                    SimpleLocation(0, end_new, strand=1),
                ],
                operator="join",
            )
        return SimpleLocation(start_new - 1, end_new, strand=1)

    left_window = (
        _circular_slice(sequence, start - 30, 60)
        if start > length - 30
        else _slice_window(sequence, start - 30, 60)
    )
    right_window = (
        _circular_slice(sequence, end - 31, 60)
        if end < 31
        else _slice_window(sequence, end - 31, 60)
    )
    left_oriented = str(Seq(left_window).reverse_complement())
    right_oriented = str(Seq(right_window).reverse_complement())
    start_new = None
    for offset in range(31):
        motif = query[offset : offset + _RNA_ANCHOR_LENGTH]
        for distance in range(_RNA_ANCHOR_LENGTH, 60):
            if _tail_slice(left_oriented, distance, _RNA_ANCHOR_LENGTH) == motif:
                start_new = start - 30 + distance + offset
                break
        if start_new is not None:
            break
    end_new = None
    for offset in range(_RNA_ANCHOR_LENGTH, 31):
        motif = _trailing_anchor(query, offset, _RNA_ANCHOR_LENGTH)
        for position in range(60):
            if right_oriented[position : position + _RNA_ANCHOR_LENGTH] == motif:
                end_new = (
                    end
                    + 30
                    - (position + _RNA_ANCHOR_LENGTH)
                    - (offset - _RNA_ANCHOR_LENGTH)
                )
                break
        if end_new is not None:
            break
    if start_new is None or end_new is None:
        return None
    start_new = ((start_new - 1) % length) + 1
    end_new = ((end_new - 1) % length) + 1
    if end_new > start_new:
        return CompoundLocation(
            [
                SimpleLocation(0, start_new, strand=-1),
                SimpleLocation(end_new - 1, length, strand=-1),
            ],
            operator="join",
        )
    return SimpleLocation(end_new - 1, start_new, strand=-1)


def recover_trna_location(
    target: TargetSequence,
    match: MatchedFeature,
    *,
    reference: Seq | None = None,
) -> FeatureLocation:
    """Recover a tRNA with PGA's 60 bp anchor rule, or retain its HSP."""
    reference = (
        reference or match.reference.nucleotide_sequence or match.reference.sequence
    )
    anchored = _trna_anchor_location(target, match, reference)
    return anchored if anchored is not None else _fallback_hit_location(match)


def trna_anchor_found(
    target: TargetSequence, match: MatchedFeature, reference: Seq | None = None
) -> bool:
    """Report whether the legacy tRNA anchor scan found both termini."""
    reference = (
        reference or match.reference.nucleotide_sequence or match.reference.sequence
    )
    return _trna_anchor_location(target, match, reference) is not None


def recover_exon_location(
    target: TargetSequence,
    match: MatchedFeature | None,
    *,
    reference: ReferenceFeature | _MissingExon,
    outer_location: SimpleLocation | None = None,
) -> SimpleLocation:
    """Align one reference exon or place a missing terminal short exon."""
    reference_sequence = reference.nucleotide_sequence or reference.sequence
    if match is not None:
        # A complete in-frame exon HSP already supplies both nucleotide
        # boundaries.  Re-aligning it locally can trim a terminal mismatch,
        # whereas PGA retains the original TBLASTN span.
        if (
            match.reference.query_kind == "protein_exon"
            and len(reference_sequence) % 3 == 0
            and match.hit.query_start == 1
            and match.hit.query_end == len(match.reference.sequence)
        ):
            return _fallback_hit_location(match)
        padding = min(600, max(100, len(reference_sequence)))
        return _aligned_target_span(target, match, reference_sequence, padding=padding)
    if outer_location is None or outer_location.strand not in {-1, 1}:
        raise ValueError("missing exon recovery needs an oriented outer location")
    length = len(reference_sequence)
    exon_number = reference.exon_number
    if exon_number is None:
        raise ValueError("missing exon recovery needs an exon number")
    if outer_location.strand > 0:
        if exon_number == 1:
            return SimpleLocation(
                int(outer_location.start), int(outer_location.start) + length, strand=1
            )
        return SimpleLocation(
            int(outer_location.end) - length + 1, int(outer_location.end) + 1, strand=1
        )
    if exon_number == 1:
        # Locations use a zero-based, half-open interval.  The outer end is
        # already exclusive, so subtracting one here would drop a base.
        return SimpleLocation(
            int(outer_location.end) - length, int(outer_location.end), strand=-1
        )
    return SimpleLocation(
        int(outer_location.start), int(outer_location.start) + length, strand=-1
    )


@dataclass(frozen=True, slots=True)
class _MissingExon:
    """Reference-shaped placeholder for a short exon absent from BLAST output."""

    exon_number: int
    sequence: Seq
    nucleotide_sequence: Seq


def _legacy_translate(sequence: str, *, start: int = 0, stop: int | None = None) -> str:
    """Translate using PGA's incomplete-codon convention.

    PGA advances in codon-sized steps even when a terminal slice has fewer
    than three bases, recording that slice as ``X``.  Keeping this behavior in
    one place lets the splice recovery use the same phase arithmetic on both
    reference and target windows.
    """
    end = len(sequence) if stop is None else min(len(sequence), max(start, stop))
    amino_acids: list[str] = []
    for offset in range(max(0, start), end, 3):
        codon = sequence[offset : offset + 3]
        if len(codon) != 3:
            amino_acids.append("X")
            continue
        try:
            amino_acids.append(str(Seq(codon).translate(table=11)))
        except ValueError:
            amino_acids.append("X")
    return "".join(amino_acids)


def _legacy_substr(sequence: str, offset: int, length: int) -> str:
    """Provide the bounded slice semantics used by Perl's ``substr``."""
    if length <= 0:
        return ""
    start = offset if offset >= 0 else len(sequence) + offset
    return sequence[max(0, start) : max(0, start) + length]


def _reverse_complement(sequence: str) -> str:
    return str(Seq(sequence).reverse_complement())


def _anchor_limit(length: int) -> int:
    return 21 if length / 3 >= 22 else int(length / 3)


def _legacy_two_exon_reference_peptides(
    first: Seq, second: Seq
) -> tuple[str, str, int]:
    """Build the phase-specific reference peptides used at a splice junction."""
    first_sequence = str(first).upper()
    second_sequence = str(second).upper()
    first_phase = len(first_sequence) % 3
    first_stop = (
        len(first_sequence) if first_phase == 0 else len(first_sequence) - first_phase
    )
    first_peptide = _legacy_translate(first_sequence, stop=first_stop)

    if first_phase == 0:
        second_peptide = _legacy_translate(
            second_sequence, stop=len(second_sequence) - 3
        )
    elif first_phase == 1:
        second_peptide = _legacy_translate(
            second_sequence, start=2, stop=len(second_sequence) - 3
        )
    elif len(second_sequence) % 3 == 0:
        second_peptide = _legacy_translate(second_sequence)
    elif len(second_sequence) % 3 == 1:
        second_peptide = _legacy_translate(second_sequence, start=1)
    else:
        # PGA v2 has no phase-2 branch for this combination. Preserve its
        # fallback behavior instead of inventing an unsupported anchor.
        second_peptide = ""
    return first_peptide, second_peptide, first_phase


def _negative_hsp_sequence(sequence: str, match: MatchedFeature) -> str:
    """Return one negative-strand HSP in coding orientation."""
    low, high = match.hit.subject_interval
    return _reverse_complement(sequence[low - 1 : high])


def _has_nonstandard_negative_orf(
    sequence: str, first: MatchedFeature, second: MatchedFeature
) -> bool:
    coding = _negative_hsp_sequence(sequence, first) + _negative_hsp_sequence(
        sequence, second
    )
    if len(coding) < 3 or len(coding) % 3:
        return True
    if (
        coding[:3] not in CANONICAL_START_CODONS
        or coding[-3:] not in CANONICAL_STOP_CODONS
    ):
        return True
    return "*" in _legacy_translate(coding, stop=len(coding) - 3)


def _negative_outer_boundaries(
    sequence: str,
    *,
    first_high: int,
    first_low: int,
    second_high: int,
    fallback_start: bool = False,
) -> tuple[int, int] | None:
    """Recover noncanonical negative-strand CDS termini with PGA's ORF scan."""
    sequence_length = len(sequence)
    start_left = first_high - 60
    if sequence_length - first_high >= 9_000:
        start_right = first_high + 9_000
    else:
        start_right = first_high + (int((sequence_length - first_high) / 3) - 1) * 3
    if start_right <= start_left:
        return None

    if second_high >= 9_000:
        end_left = second_high - 9_000
    else:
        end_left = second_high - (int(second_high / 3) - 1) * 3
    if second_high <= end_left:
        return None

    upstream = _legacy_translate(
        _reverse_complement(
            _legacy_substr(sequence, start_left, start_right - start_left)
        ),
        stop=start_right - start_left - 3,
    )
    downstream = _legacy_translate(
        _reverse_complement(_legacy_substr(sequence, end_left, second_high - end_left)),
        stop=second_high - end_left - 3,
    )

    stops = [
        index
        for index, amino_acid in enumerate(upstream)
        if amino_acid == "*" and index < 3_000
    ]
    maximum_stop = 3_000 + (first_high - first_low + 1) / 3
    right_stop = next(
        (index for index in reversed(stops) if index < maximum_stop), None
    )
    if right_stop is None:
        return None
    right_start = next(
        (
            index
            for index, amino_acid in enumerate(upstream)
            if amino_acid == "M" and index <= 3_060 and index > right_stop
        ),
        None,
    )
    left_stop = next(
        (index for index, amino_acid in enumerate(downstream) if amino_acid == "*"),
        None,
    )
    if left_stop is None or (right_start is None and not fallback_start):
        return None
    high = first_high if right_start is None else start_right - right_start * 3
    return high, (second_high + 1) - (left_stop * 3 + 3)


def _negative_junction_boundaries(
    sequence: str,
    *,
    first_low: int,
    second_high: int,
    first_reference: str,
    second_reference: str,
    first_reference_length: int,
    second_reference_length: int,
    phase: int,
) -> tuple[int, int]:
    """Recover a two-exon junction with PGA's phase-aware four-aa anchors."""
    phase_start_shift = (-phase) % 3
    recovered_first_low = first_low - phase
    recovered_second_high = second_high + phase_start_shift
    intron_triplets = int((first_low - second_high) / 3) * 3
    window_length = intron_triplets + 120
    if window_length <= 0:
        return recovered_first_low, recovered_second_high

    first_window = _legacy_substr(
        sequence, first_low - intron_triplets - 61, window_length
    )
    second_window = _legacy_substr(sequence, second_high - 60, window_length)
    first_translation = _legacy_translate(_reverse_complement(first_window))
    second_translation = _legacy_translate(_reverse_complement(second_window))
    window_codon_count = (len(first_window) + 2) // 3

    for trailing_offset in range(4, _anchor_limit(first_reference_length)):
        motif_start = len(first_reference) - trailing_offset
        motif = first_reference[motif_start : motif_start + 4]
        for target_offset in range(window_codon_count):
            if first_translation[target_offset : target_offset + 4] == motif:
                recovered_first_low = (
                    first_low
                    + 60
                    - (target_offset + 4) * 3
                    - (trailing_offset - 4) * 3
                    - phase
                )
                break
        else:
            continue
        break

    second_window_codon_count = (len(second_window) + 2) // 3
    for leading_offset in range(_anchor_limit(second_reference_length)):
        motif = second_reference[leading_offset : leading_offset + 4]
        for target_distance in range(4, second_window_codon_count):
            target_offset = len(second_translation) - target_distance
            if (
                target_offset >= 0
                and second_translation[target_offset : target_offset + 4] == motif
            ):
                recovered_second_high = (
                    second_high
                    + -60
                    + target_distance * 3
                    + leading_offset * 3
                    + phase_start_shift
                )
                break
        else:
            continue
        break
    return recovered_first_low, recovered_second_high


@dataclass(slots=True)
class _SplicedCdsRecovery:
    """Recover a compound CDS from ordered exon evidence.

    The reference location supplies the exon topology and its reading-frame
    contract.  HSPs supply target evidence.  Recovery is deliberately staged:
    place every exon, apply the legacy ORF search where it is applicable, then
    enforce the reference phase at the terminal boundary.  The stages are
    independent of gene names and work for any number of exons.
    """

    target: TargetSequence
    source_parts: tuple[SimpleLocation, ...]
    matches_by_number: dict[int, MatchedFeature]
    outer_location: SimpleLocation | None
    complete_cds_location: SimpleLocation | None = None
    complete_match: MatchedFeature | None = None

    def recover(self) -> list[SimpleLocation]:
        if len(self.source_parts) == 3 and len(self.matches_by_number) == 3:
            first, middle, last = (self.matches_by_number[i].hit for i in (1, 2, 3))
            if (
                first.subject_strand
                == middle.subject_strand
                == last.subject_strand
                == -1
            ):
                phase = (
                    first.subject_start
                    - first.subject_end
                    + middle.subject_start
                    - middle.subject_end
                    + 2
                ) % 3
                # PGA_v2.pl:15898-15920: a nonpositive one-based window
                # start makes Perl substr read from the end of the record.
                if (
                    last.subject_start < 9002
                    and last.subject_start % 3 - (-phase) % 3 <= 0
                    and last.query_end
                    < len(self.matches_by_number[3].reference.sequence)
                ):
                    return []
        phase_two = self._recover_negative_three_exon_phase_two()
        negative_three_exon_orf = self._recover_negative_three_exon_orf()
        if phase_two is not None and negative_three_exon_orf is not None:
            mixed = [phase_two[0], phase_two[1], negative_three_exon_orf[2]]
            if self._is_complete_cds(mixed):
                return mixed
        if phase_two is not None and self._is_complete_cds(phase_two):
            return phase_two
        parts = self._recover_exons_independently()
        if (
            len(parts) == 3
            and len(self.matches_by_number) == 3
            and all(p.strand == 1 for p in parts)
        ):
            last = self.matches_by_number[3].hit
            start = last.subject_start - 1
            if last.subject_strand == 1 and start == parts[2].start:
                window = str(self.target.sequence[start : start + 9000]).upper()
                stop = _first_stop(_legacy_translate(window))
                if stop is not None:
                    parts[2] = SimpleLocation(start, start + 3 * (stop + 1), strand=1)
        if negative_three_exon_orf is not None:
            return negative_three_exon_orf
        recovered = self._recover_negative_two_exon_orf()
        if recovered is not None:
            parts = recovered
        return parts

    def _is_complete_cds(self, parts: list[SimpleLocation]) -> bool:
        """Accept the fast phase branch only when it preserves a complete ORF."""
        coding = "".join(
            str(part.extract(self.target.sequence)) for part in parts
        ).upper()
        return _is_complete_cds(coding)

    def _recover_negative_three_exon_phase_two(self) -> list[SimpleLocation] | None:
        """Port PGA's negative three-exon ``exon1 % 3 == 2`` branch.

        In this standard path PGA derives the three exon boundaries from the
        selected TBLASTN spans and phase arithmetic.  Re-aligning the short
        terminal exon locally is not equivalent in repetitive sequence.
        """
        if len(self.source_parts) != 3 or len(self.matches_by_number) != 3:
            return None
        first, second, third = (
            self.matches_by_number.get(number) for number in (1, 2, 3)
        )
        if first is None or second is None or third is None:
            return None
        if any(match.hit.subject_strand != -1 for match in (first, second, third)):
            return None
        first_reference = (
            first.reference.nucleotide_sequence or first.reference.sequence
        )
        if len(first_reference) % 3 != 2:
            return None
        if not (
            first.hit.query_start
            == second.hit.query_start
            == third.hit.query_start
            == 1
            and first.hit.query_end == len(first.reference.sequence) - 1
            and second.hit.query_end == len(second.reference.sequence)
        ):
            return None
        first_hsp = _fallback_hit_location(first)
        second_hsp = _fallback_hit_location(second)
        third_hsp = _fallback_hit_location(third)
        if int(first_hsp.start) < 2 or int(third_hsp.start) < 3:
            return None
        return [
            SimpleLocation(int(first_hsp.start) - 2, int(first_hsp.end), strand=-1),
            SimpleLocation(int(second_hsp.start), int(second_hsp.end) + 1, strand=-1),
            SimpleLocation(int(third_hsp.start) - 3, int(third_hsp.end), strand=-1),
        ]

    def _recover_negative_three_exon_orf(self) -> list[SimpleLocation] | None:
        """Port PGA's stop-boundary recovery for negative three-exon CDSs."""
        if len(self.source_parts) != 3 or len(self.matches_by_number) != 3:
            return None
        first, second, third = (
            self.matches_by_number.get(number) for number in (1, 2, 3)
        )
        if first is None or second is None or third is None:
            return None
        if any(match.hit.subject_strand != -1 for match in (first, second, third)):
            return None
        first_high, first_low = first.hit.subject_start, first.hit.subject_end
        third_high = third.hit.subject_start
        if first_high <= first_low or third_high >= first_low:
            return None
        sequence = str(self.target.sequence).upper()
        outer = _negative_outer_boundaries(
            sequence,
            first_high=first_high,
            first_low=first_low,
            second_high=third_high,
            fallback_start=True,
        )
        if outer is None:
            return None
        coding_start, coding_end = outer
        first_hsp = _fallback_hit_location(first)
        second_hsp = _fallback_hit_location(second)
        third_hsp = _fallback_hit_location(third)
        if not (
            int(first_hsp.start) <= coding_start <= int(first_hsp.end)
            and coding_end <= int(third_hsp.end)
        ):
            return None
        return [
            SimpleLocation(int(first_hsp.start), coding_start, strand=-1),
            second_hsp,
            SimpleLocation(coding_end - 1, int(third_hsp.end), strand=-1),
        ]

    def _recover_exons_independently(self) -> list[SimpleLocation]:
        parts: list[SimpleLocation] = []
        for number, source_part in enumerate(self.source_parts, start=1):
            match = self.matches_by_number.get(number)
            if match is not None:
                parts.append(
                    recover_exon_location(
                        self.target,
                        match,
                        reference=match.reference,
                        outer_location=self.outer_location,
                    )
                )
                continue
            length = int(source_part.end) - int(source_part.start)
            missing = _MissingExon(number, Seq("N" * length), Seq("N" * length))
            parts.append(
                recover_exon_location(
                    self.target,
                    None,
                    reference=missing,
                    outer_location=self.outer_location,
                )
            )
        # Apply frame normalization before the complete-CDS witness.  The
        # witness is the authoritative terminal boundary and must not be
        # shortened again by the phase correction.
        return self._restore_negative_phase_one_terminal(
            self._preserve_short_terminal_hsp_boundary(
                self._restore_negative_missing_first_terminal_stop(
                    self._restore_negative_missing_short_first_exon(
                        self._restore_positive_terminal_stop_after_hsp(
                            self._restore_positive_first_start_from_partial_complete_hsp(
                                self._restore_terminal_boundary(
                                    self._preserve_hsp_five_prime_boundary(
                                        self._restore_reference_phase(parts)
                                    )
                                )
                            )
                        )
                    )
                )
            )
        )

    def _restore_negative_phase_one_terminal(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Port PGA's negative two-exon ``exon1 % 3 == 1`` terminal anchor.

        In this branch the Perl code derives the terminal coding coordinate
        from the full nucleotide-gene HSP (``$end``), while using the protein
        HSP only for the splice-side boundary.  A local nucleotide alignment
        may otherwise drift into a nearby repeat beyond that endpoint.
        """
        if (
            len(parts) != 2
            or len(self.source_parts) != 2
            or self.outer_location is None
        ):
            return parts
        first_match = self.matches_by_number.get(1)
        terminal_match = self.matches_by_number.get(2)
        terminal = parts[-1]
        if first_match is None or terminal_match is None:
            return parts
        if (
            terminal.strand != -1
            or self.outer_location.strand != -1
            or first_match.hit.subject_strand != -1
            or terminal_match.hit.subject_strand != -1
            or (int(self.source_parts[0].end) - int(self.source_parts[0].start)) % 3
            != 1
            or terminal_match.hit.query_start <= 1
        ):
            return parts
        hsp = _fallback_hit_location(terminal_match)
        anchor = int(self.outer_location.start)
        if int(hsp.start) != anchor or not int(terminal.start) < anchor < int(
            terminal.end
        ):
            return parts
        corrected = SimpleLocation(anchor, int(terminal.end), strand=-1)
        return [parts[0], corrected]

    def _preserve_hsp_five_prime_boundary(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Keep the initial coding edge reported by the exon protein HSP.

        PGA uses the exon HSP as the outer coding boundary and applies its
        phase-aware anchors only at splice junctions. A nucleotide realignment
        can otherwise extend that boundary into an unrelated upstream repeat.
        """
        if not parts:
            return parts
        initial = parts[0]
        match = self.matches_by_number.get(1)
        if match is None or initial.strand not in {-1, 1}:
            return parts
        hsp = _fallback_hit_location(match)
        if (
            hsp.strand != initial.strand
            or hsp.end <= initial.start
            or initial.end <= hsp.start
        ):
            return parts
        if initial.strand > 0 and int(initial.start) < int(hsp.start):
            corrected = SimpleLocation(int(hsp.start), int(initial.end), strand=1)
            return [corrected, *parts[1:]]
        if initial.strand < 0 and int(initial.end) > int(hsp.end):
            corrected = SimpleLocation(int(initial.start), int(hsp.end), strand=-1)
            return [corrected, *parts[1:]]
        return parts

    def _preserve_short_terminal_hsp_boundary(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Keep the splice-side edge of a short negative terminal exon.

        Local nucleotide alignment around a 20--30 bp terminal exon can slide
        into an upstream repeat.  PGA keeps the TBLASTN HSP's low genomic edge
        as the splice anchor and only resolves the coding terminus separately.
        """
        if len(parts) != 2 or len(self.source_parts) != 2:
            return parts
        match = self.matches_by_number.get(2)
        terminal = parts[-1]
        if match is None or terminal.strand != -1:
            return parts
        reference = match.reference.nucleotide_sequence or match.reference.sequence
        if len(reference) >= 60 or match.hit.query_start != 1:
            return parts
        hsp = _fallback_hit_location(match)
        if int(terminal.start) < int(hsp.start) <= int(terminal.end):
            corrected = SimpleLocation(int(hsp.start), int(terminal.end), strand=-1)
            return [parts[0], corrected]
        return parts

    def _restore_positive_terminal_stop_after_hsp(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Use the stop codon directly following a partial positive exon HSP."""
        if len(parts) != len(self.source_parts) or not parts:
            return parts
        match = self.matches_by_number.get(len(parts))
        terminal = parts[-1]
        if match is None or terminal.strand != 1 or match.hit.query_start != 1:
            return parts
        if match.hit.query_end >= len(match.reference.sequence):
            return parts
        hsp = _fallback_hit_location(match)
        sequence = str(self.target.sequence).upper()
        stop_end = int(hsp.end) + 3
        if (
            stop_end <= len(sequence)
            and sequence[int(hsp.end) : stop_end] in CANONICAL_STOP_CODONS
        ):
            corrected = SimpleLocation(int(terminal.start), stop_end, strand=1)
            return [*parts[:-1], corrected]
        return parts

    def _restore_negative_missing_first_terminal_stop(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Extend a complete negative exon-2 HSP to its in-frame stop codon."""
        if (
            len(parts) != 2
            or len(self.source_parts) != 2
            or 1 in self.matches_by_number
        ):
            return parts
        match = self.matches_by_number.get(2)
        terminal = parts[-1]
        if match is None or terminal.strand != -1:
            return parts
        first_length = int(self.source_parts[0].end) - int(self.source_parts[0].start)
        if (
            first_length >= 60
            or match.hit.query_start != 1
            or match.hit.query_end < len(match.reference.sequence) - 4
        ):
            return parts
        hsp = _fallback_hit_location(match)
        if int(terminal.start) >= int(hsp.start):
            return parts
        sequence = str(self.target.sequence).upper()
        for position in range(int(hsp.start) - 3, max(-1, int(hsp.start) - 61), -3):
            if (
                position >= 0
                and _reverse_complement(sequence[position : position + 3])
                in CANONICAL_STOP_CODONS
            ):
                corrected = SimpleLocation(position, int(terminal.end), strand=-1)
                return [parts[0], corrected]
        return parts

    def _restore_negative_missing_short_first_exon(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Locate a missing short negative first exon by its reference sequence."""
        if (
            len(parts) != 2
            or len(self.source_parts) != 2
            or 1 in self.matches_by_number
        ):
            return parts
        terminal_match = self.matches_by_number.get(2)
        if (
            terminal_match is None
            or self.complete_match is None
            or parts[0].strand != -1
        ):
            return parts
        first_length = int(self.source_parts[0].end) - int(self.source_parts[0].start)
        complete_sequence = self.complete_match.reference.nucleotide_sequence
        if not 0 < first_length < 60 or complete_sequence is None:
            return parts
        first_reference = str(complete_sequence[:first_length]).upper()
        if len(first_reference) != first_length:
            return parts
        hsp = _fallback_hit_location(terminal_match)
        sequence = str(self.target.sequence).upper()
        search_start = max(0, int(hsp.end) - 60)
        search_end = min(len(sequence), int(hsp.end) + 9_000)
        candidate = sequence.find(
            _reverse_complement(first_reference), search_start, search_end
        )
        if candidate < 0:
            return parts
        corrected = SimpleLocation(candidate, candidate + first_length, strand=-1)
        return [corrected, parts[1]]

    def _restore_positive_first_start_from_partial_complete_hsp(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Port PGA's upstream start scan for a conflicting partial CDS HSP."""
        if len(parts) != 2 or self.complete_match is None:
            return parts
        first = self.matches_by_number.get(1)
        initial = parts[0]
        if first is None or initial.strand != 1:
            return parts
        if (
            (int(self.source_parts[0].end) - int(self.source_parts[0].start)) % 3
            or first.hit.query_start != 1
            or first.hit.query_end != len(first.reference.sequence)
            or self.complete_match.hit.query_start < len(first.reference.sequence) - 2
        ):
            return parts
        hsp = _fallback_hit_location(first)
        if int(initial.start) != int(hsp.start):
            return parts
        sequence = str(self.target.sequence).upper()
        search_start = max(0, int(hsp.start) - 60)
        candidate = max(
            (
                position
                for position in range(search_start, int(hsp.start))
                if sequence[position : position + 3] in CANONICAL_START_CODONS
            ),
            default=None,
        )
        if candidate is None or not any(
            sequence[position : position + 3] in CANONICAL_STOP_CODONS
            for position in range(max(0, candidate - 60), candidate, 3)
        ):
            return parts
        corrected = SimpleLocation(candidate, int(initial.end), strand=1)
        return [corrected, *parts[1:]]

    def _restore_terminal_boundary(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Use complete-CDS evidence for a missing terminal edge when it is tighter."""
        complete = self.complete_cds_location
        if not parts:
            return parts
        terminal_index = len(parts) - 1
        terminal = parts[terminal_index]
        strand = terminal.strand
        if strand not in {-1, 1}:
            return parts
        if complete is not None and complete.strand != strand:
            return parts
        if (
            complete is not None
            and strand > 0
            and int(terminal.start) <= int(complete.end) < int(terminal.end)
        ):
            corrected = SimpleLocation(int(terminal.start), int(complete.end), strand=1)
            return [*parts[:terminal_index], corrected, *parts[terminal_index + 1 :]]
        if (
            complete is not None
            and strand > 0
            and int(terminal.end) < int(complete.end) <= int(terminal.end) + 60
        ):
            corrected = SimpleLocation(int(terminal.start), int(complete.end), strand=1)
            return [*parts[:terminal_index], corrected, *parts[terminal_index + 1 :]]
        has_complete_exon_evidence = len(parts) == 2 and {1, 2}.issubset(
            self.matches_by_number
        )
        first_match = self.matches_by_number.get(1)
        terminal_match = self.matches_by_number.get(terminal_index + 1)
        partial_complete_witness = (
            complete is not None
            and self.complete_match is not None
            and first_match is not None
            and terminal_match is not None
            and self.complete_match.hit.query_start == 1
            and self.complete_match.hit.query_end == len(first_match.reference.sequence)
            and terminal_match.hit.query_start == 1
            and terminal_match.hit.query_end < len(terminal_match.reference.sequence)
        )
        # An in-frame terminal stop already closes the assembled CDS. A second
        # stop just outside it must not extend the last exon by another codon.
        if (
            (complete is None or partial_complete_witness)
            and has_complete_exon_evidence
            and self._is_complete_cds(parts)
        ):
            return parts
        if (
            (complete is None or partial_complete_witness)
            and has_complete_exon_evidence
            and strand > 0
        ):
            sequence = str(self.target.sequence).upper()
            for extension in range(3, 61, 3):
                if int(terminal.end) + extension > len(sequence):
                    break
                codon = sequence[
                    int(terminal.end) + extension - 3 : int(terminal.end) + extension
                ]
                if codon in CANONICAL_STOP_CODONS:
                    corrected = SimpleLocation(
                        int(terminal.start), int(terminal.end) + extension, strand=1
                    )
                    return [
                        *parts[:terminal_index],
                        corrected,
                        *parts[terminal_index + 1 :],
                    ]
        if (
            complete is not None
            and strand < 0
            and int(terminal.start) < int(complete.start) <= int(terminal.end)
        ):
            corrected = SimpleLocation(
                int(complete.start), int(terminal.end), strand=-1
            )
            return [*parts[:terminal_index], corrected, *parts[terminal_index + 1 :]]
        if (
            (complete is None or partial_complete_witness)
            and has_complete_exon_evidence
            and strand < 0
        ):
            sequence = str(self.target.sequence).upper()
            for extension in range(3, 61, 3):
                if int(terminal.start) - extension < 0:
                    break
                codon = _reverse_complement(
                    sequence[
                        int(terminal.start) - extension : int(terminal.start)
                        - extension
                        + 3
                    ]
                )
                if codon in CANONICAL_STOP_CODONS:
                    corrected = SimpleLocation(
                        int(terminal.start) - extension, int(terminal.end), strand=-1
                    )
                    return [
                        *parts[:terminal_index],
                        corrected,
                        *parts[terminal_index + 1 :],
                    ]
        return parts

    def _restore_reference_phase(
        self, parts: list[SimpleLocation]
    ) -> list[SimpleLocation]:
        """Trim only the coding terminus needed to preserve the source frame.

        Exon-local alignments can include one or two unmatched terminal bases.
        PGA resolves that ambiguity in its phase-specific junction scans.  The
        equivalent invariant is that the recovered CDS retains the reference
        CDS length modulo three.  The final part is the coding terminus because
        ``source_parts`` and ``parts`` are both in coding order.
        """
        if not parts or len(parts) != len(self.source_parts):
            return parts
        expected_phase = (
            sum(int(part.end) - int(part.start) for part in self.source_parts) % 3
        )
        observed_phase = sum(int(part.end) - int(part.start) for part in parts) % 3
        excess = (observed_phase - expected_phase) % 3
        if excess == 0:
            return parts
        # A protein-exon HSP can carry a partial codon only at its coding
        # terminal edge.  Preserve a synthetic/missing terminal exon and trim
        # the last independently recovered HSP instead.  This is the common
        # phase invariant behind PGA's separate one- and two-intron branches.
        for index in range(len(parts) - 1, -1, -1):
            if index + 1 not in self.matches_by_number:
                continue
            terminal = parts[index]
            terminal_length = int(terminal.end) - int(terminal.start)
            if terminal_length <= excess or terminal.strand not in {-1, 1}:
                continue
            if terminal.strand > 0:
                corrected = SimpleLocation(
                    int(terminal.start), int(terminal.end) - excess, strand=1
                )
            else:
                corrected = SimpleLocation(
                    int(terminal.start) + excess, int(terminal.end), strand=-1
                )
            return [*parts[:index], corrected, *parts[index + 1 :]]
        return parts

    def _recover_negative_two_exon_orf(self) -> list[SimpleLocation] | None:
        if len(self.source_parts) != 2:
            return None
        first = self.matches_by_number.get(1)
        second = self.matches_by_number.get(2)
        if first is None or second is None:
            return None
        if first.hit.subject_strand != -1 or second.hit.subject_strand != -1:
            return None

        first_high, first_low = first.hit.subject_start, first.hit.subject_end
        second_high, second_low = second.hit.subject_start, second.hit.subject_end
        if (
            first_high <= first_low
            or second_high <= second_low
            or first_low <= second_high
        ):
            return None

        sequence = str(self.target.sequence).upper()
        if not _has_nonstandard_negative_orf(sequence, first, second):
            return None
        first_sequence = first.reference.nucleotide_sequence or first.reference.sequence
        second_sequence = (
            second.reference.nucleotide_sequence or second.reference.sequence
        )
        first_reference, second_reference, phase = _legacy_two_exon_reference_peptides(
            first_sequence, second_sequence
        )
        outer = _negative_outer_boundaries(
            sequence,
            first_high=first_high,
            first_low=first_low,
            second_high=second_high,
        )
        if outer is None:
            return None
        coding_start, coding_end = outer
        recovered_first_low, recovered_second_high = _negative_junction_boundaries(
            sequence,
            first_low=first_low,
            second_high=second_high,
            first_reference=first_reference,
            second_reference=second_reference,
            first_reference_length=len(first_sequence),
            second_reference_length=len(second_sequence),
            phase=phase,
        )
        sequence_length = len(sequence)
        if not (
            1 <= recovered_first_low <= coding_start <= sequence_length
            and 1 <= coding_end <= recovered_second_high <= sequence_length
        ):
            return None
        return [
            SimpleLocation(recovered_first_low - 1, coding_start, strand=-1),
            SimpleLocation(coding_end - 1, recovered_second_high, strand=-1),
        ]


def recover_two_exon_boundaries(
    target: TargetSequence,
    first: MatchedFeature,
    second: MatchedFeature,
    first_sequence: Seq,
) -> list[SimpleLocation] | None:
    """Apply PGA's noncanonical two-exon scan in reverse coordinates on either strand."""
    strand = first.hit.subject_strand
    if strand != second.hit.subject_strand:
        return None
    sequence = str(target.sequence).upper()
    size = len(sequence)
    start, junction = first.hit.subject_start, second.hit.subject_start
    if strand == 1:
        sequence = _reverse_complement(sequence)
        start, junction = size + 1 - start, size + 1 - junction
    # PGA_v2.pl:4679 substitutes the gene HSP for a missing exon 1.
    length = (
        len(first_sequence)
        if first.reference.kind == "gene"
        else abs(first.hit.subject_end - first.hit.subject_start) + 1
    )
    low = start - length + 1
    if not 1 <= junction < low <= start <= size or start - junction >= 4000:
        return None
    terminal = second.reference.nucleotide_sequence
    if not terminal:
        return None
    left, right, phase = _legacy_two_exon_reference_peptides(first_sequence, terminal)
    outer = _negative_outer_boundaries(
        sequence,
        first_high=start,
        first_low=low,
        second_high=junction,
        fallback_start=True,
    )
    if outer is None:
        return None
    high, end = outer
    splice1, splice2 = _negative_junction_boundaries(
        sequence,
        first_low=low,
        second_high=junction,
        first_reference=left,
        second_reference=right,
        first_reference_length=len(first_sequence),
        second_reference_length=len(terminal),
        phase=phase,
    )
    if not 1 <= end <= splice2 < splice1 <= high <= size:
        return None
    if strand == 1:
        return [
            SimpleLocation(size - high, size - splice1 + 1, strand=1),
            SimpleLocation(size - splice2, size - end + 1, strand=1),
        ]
    return [
        SimpleLocation(splice1 - 1, high, strand=-1),
        SimpleLocation(end - 1, splice2, strand=-1),
    ]


def recover_spliced_cds_parts(
    target: TargetSequence,
    exon_matches: list[MatchedFeature],
    *,
    outer_location: SimpleLocation | None = None,
    complete_match: MatchedFeature | None = None,
) -> list[SimpleLocation]:
    """Recover a compound CDS through one phase-aware evidence model.

    The caller supplies the selected exon HSPs and may provide the complete
    protein-CDS HSP as a terminal-boundary witness. This function owns both
    the normal per-exon fallback and PGA's noncanonical negative-strand ORF path.
    Keeping these alternatives together prevents individual genes from
    acquiring their own coordinate patches.
    """
    source = exon_matches[0].reference.source_feature
    if (
        source is None
        or source.location is None
        or not isinstance(source.location, CompoundLocation)
    ):
        return [_fallback_hit_location(match) for match in exon_matches]
    source_parts = tuple(source.location.parts)
    matches_by_number = {
        match.reference.exon_number: match
        for match in exon_matches
        if match.reference.exon_number is not None
    }
    if outer_location is None and matches_by_number:
        hsp_locations = [_fallback_hit_location(match) for match in exon_matches]
        strands = {location.strand for location in hsp_locations}
        if len(strands) == 1 and next(iter(strands)) in {-1, 1}:
            outer_location = SimpleLocation(
                min(int(location.start) for location in hsp_locations),
                max(int(location.end) for location in hsp_locations),
                strand=next(iter(strands)),
            )
    complete_location = (
        recover_complete_cds_location(target, complete_match)
        if complete_match is not None
        else None
    )
    return _SplicedCdsRecovery(
        target,
        source_parts,
        matches_by_number,
        outer_location,
        complete_location,
        complete_match,
    ).recover()


def _is_complete_cds(sequence: str) -> bool:
    """Return whether a coding-orientation span is a complete CDS."""
    if len(sequence) < 6 or len(sequence) % 3:
        return False
    if (
        sequence[:3] not in CANONICAL_START_CODONS
        or sequence[-3:] not in CANONICAL_STOP_CODONS
    ):
        return False
    return "*" not in _legacy_translate(sequence, stop=len(sequence) - 3)


def is_complete_cds_sequence(sequence: str | Seq) -> bool:
    """Expose the legacy canonical-CDS predicate to repeat planning."""
    return _is_complete_cds(str(sequence).upper())


def _translated_without_terminal_codon(sequence: str) -> str:
    """Translate a bounded Perl window while omitting its last codon."""
    return _legacy_translate(sequence, stop=len(sequence) - 3)


def _last_stop_before_start(translation: str, window_length: int) -> int | None:
    """Return PGA's last upstream stop index in one translated window."""
    stops = [
        index
        for index, amino_acid in enumerate(translation)
        if amino_acid == "*" and index < window_length // 3
    ]
    return stops[-1] if stops else None


def _first_start_after(
    stop: int | None, translation: str, window_length: int
) -> int | None:
    """Return PGA's first methionine after the selected upstream stop."""
    if stop is None:
        return None
    return next(
        (
            index
            for index, amino_acid in enumerate(translation)
            if amino_acid == "M" and index <= window_length // 3 and index > stop
        ),
        None,
    )


def _first_stop(translation: str) -> int | None:
    return next(
        (index for index, amino_acid in enumerate(translation) if amino_acid == "*"),
        None,
    )


def _terminal_anchor_start(
    translation: str, reference_protein: str, *, direction: int, origin: int
) -> int | None:
    """Apply PGA's four-amino-acid rescue when the upstream start is absent.

    ``direction`` is ``-1`` for the forward branch and ``1`` for the reverse
    branch.  ``origin`` is the legacy coordinate used by the corresponding
    Perl formula.  Keeping that formula here avoids introducing a competing
    ORF-ranking policy.
    """
    if len(reference_protein) < _CDS_TERMINAL_ANCHOR_LENGTH:
        return None
    for reference_offset in range(
        min(_CDS_TERMINAL_ANCHOR_SEARCH, len(reference_protein) - 3)
    ):
        anchor = reference_protein[
            reference_offset : reference_offset + _CDS_TERMINAL_ANCHOR_LENGTH
        ]
        # PGA bounds this scan by the nucleotide window divided by three.
        # The translation already includes one residue per (partial) codon.
        for distance in range(_CDS_TERMINAL_ANCHOR_LENGTH, len(translation)):
            target_start = len(translation) - distance
            if (
                translation[target_start : target_start + _CDS_TERMINAL_ANCHOR_LENGTH]
                == anchor
            ):
                return origin + direction * (distance + reference_offset) * 3
    return None


def _one_based_location(
    *,
    sequence_length: int,
    low: int,
    high: int,
    strand: int,
) -> SimpleLocation | None:
    """Convert a validated inclusive PGA span into a Biopython location."""
    if not 1 <= low <= high <= sequence_length:
        return None
    return SimpleLocation(low - 1, high, strand=strand)


@dataclass(frozen=True, slots=True)
class _LegacySingleExonCdsRecovery:
    """Direct, auditable port of PGA v2's no-intron protein-CDS branch.

    PGA pairs a nucleotide gene HSP with a protein HSP, but the emitted coding
    interval is determined by the latter.  A canonical protein HSP is emitted
    unchanged.  Otherwise the original fixed terminal windows select the
    upstream stop/start and downstream stop.  Coordinates stay 1-based and
    inclusive throughout this object, exactly as they are in ``PGA_v2.pl``.
    """

    target: TargetSequence
    match: MatchedFeature
    warn: Callable[[str], None] | None = None

    def _internal_stop(self) -> None:
        if self.warn is not None:
            direction = "positive" if self.match.hit.subject_strand == 1 else "negative"
            self.warn(
                f"Warning: {self.match.reference.name} ({direction} no-intron PCG) "
                "has not been annotated due to internal stop codon!"
            )

    @property
    def sequence(self) -> str:
        return str(self.target.sequence).upper()

    @property
    def reference_protein(self) -> str:
        reference_nucleotide = self.match.reference.nucleotide_sequence
        if reference_nucleotide:
            # PGA derives this anchor from the reference CDS nucleotide query,
            # including its terminal codon.
            return _legacy_translate(str(reference_nucleotide).upper())
        return str(self.match.reference.sequence).upper()

    def recover(self) -> SimpleLocation | None:
        low, high = self.match.hit.subject_interval
        hsp = self.sequence[low - 1 : high]
        coding_hsp = (
            hsp if self.match.hit.subject_strand > 0 else _reverse_complement(hsp)
        )
        if _is_complete_cds(coding_hsp):
            return _one_based_location(
                sequence_length=len(self.sequence),
                low=low,
                high=high,
                strand=self.match.hit.subject_strand,
            )
        if self.match.hit.subject_strand > 0:
            return self._recover_forward()
        return self._recover_reverse()

    def _recover_forward(self) -> SimpleLocation | None:
        start2 = self.match.hit.subject_start
        end2 = self.match.hit.subject_end
        if start2 > end2:
            return None
        gene_length = end2 - start2 + 1
        sequence_length = len(self.sequence)

        if start2 >= _CDS_RECOVERY_WINDOW:
            start_left = start2 - _CDS_RECOVERY_WINDOW
        elif start2 > 30:
            start_left = start2 - (start2 // 3 - 1) * 3
        else:
            start_left = {1: 1, 2: 2, 0: 3}[start2 % 3]
        start_right = start2 + (60 if gene_length >= 60 else gene_length // 3 * 3)
        end_left = end2 - gene_length // 3 * 3
        if sequence_length - end2 >= _CDS_RECOVERY_WINDOW:
            end_right = end2 + _CDS_RECOVERY_WINDOW
        else:
            end_right = end2 + ((sequence_length - end2) // 3 - 1) * 3

        upstream = _translated_without_terminal_codon(
            _legacy_substr(self.sequence, start_left - 1, start_right - start_left)
        )
        downstream = _translated_without_terminal_codon(
            _legacy_substr(self.sequence, end_left, end_right - end_left)
        )
        upstream_stop = _last_stop_before_start(upstream, start_right - start_left)
        start = _first_start_after(upstream_stop, upstream, start_right - start_left)
        stop = _first_stop(downstream)
        if stop is None:
            return None
        end = end_left + stop * 3 + 3

        if start is not None:
            recovered_start = start_left + start * 3
        else:
            # This is the short four-aa terminal scan in PGA's positive
            # fallback.  Perl intentionally uses a tiny local window here.
            anchor_base = start_left + (upstream_stop or 0) * 3
            if start2 >= 61:
                anchor_window = _legacy_substr(
                    self.sequence,
                    anchor_base,
                    len(str(start2 - anchor_base)) + 60,
                )
                anchor_origin = start2 + 60
            else:
                anchor_window = _legacy_substr(self.sequence, 0, 120)
                anchor_origin = 121
            recovered_start = _terminal_anchor_start(
                _legacy_translate(anchor_window),
                self.reference_protein,
                direction=-1,
                origin=anchor_origin,
            )
            if recovered_start is None:
                recovered_start = start2
            if recovered_start <= start_left + (upstream_stop or 0) * 3:
                self._internal_stop()
                return None

        return _one_based_location(
            sequence_length=sequence_length,
            low=recovered_start,
            high=end,
            strand=1,
        )

    def _recover_reverse(self) -> SimpleLocation | None:
        start2 = self.match.hit.subject_start
        end2 = self.match.hit.subject_end
        if start2 < end2:
            return None
        gene_length = start2 - end2 + 1
        sequence_length = len(self.sequence)

        start_left = start2 - (60 if gene_length >= 60 else gene_length // 3 * 3)
        if sequence_length - start2 >= _CDS_RECOVERY_WINDOW:
            start_right = start2 + _CDS_RECOVERY_WINDOW
        else:
            start_right = start2 + ((sequence_length - start2) // 3 - 1) * 3
        if end2 >= _CDS_RECOVERY_WINDOW:
            end_left = end2 - _CDS_RECOVERY_WINDOW
        elif end2 > 30:
            end_left = end2 - (end2 // 3 - 1) * 3
        else:
            end_left = {1: 1, 2: 2, 0: 3}[end2 % 3]
        end_right = end2 + gene_length // 3 * 3

        upstream = _translated_without_terminal_codon(
            _reverse_complement(
                _legacy_substr(self.sequence, start_left, start_right - start_left)
            )
        )
        downstream = _legacy_translate(
            _reverse_complement(
                _legacy_substr(self.sequence, end_left - 1, end_right - end_left)
            )
        )
        upstream_stop = _last_stop_before_start(upstream, start_right - start_left)
        start = _first_start_after(upstream_stop, upstream, start_right - start_left)
        stop = _first_stop(downstream)
        if stop is None:
            return None
        low = end_right - (stop * 3 + 3)

        if start is not None:
            high = start_right - start * 3
        else:
            # Mirror the positive fallback using the exact reverse-branch
            # coordinate formula from PGA v2.
            anchor_base = start_right - (upstream_stop or 0) * 3
            anchor_window = _legacy_substr(
                self.sequence,
                start2 - 60,
                60 + len(str(anchor_base - start2)),
            )
            high = _terminal_anchor_start(
                _legacy_translate(_reverse_complement(anchor_window)),
                self.reference_protein,
                direction=1,
                origin=start2 - 60,
            )
            if high is None:
                high = start2
            if high >= start_right - (upstream_stop or 0) * 3:
                self._internal_stop()
                return None

        return _one_based_location(
            sequence_length=sequence_length,
            low=low,
            high=high,
            strand=-1,
        )


def recover_single_exon_cds_location(
    target: TargetSequence,
    match: MatchedFeature,
    *,
    warn: Callable[[str], None] | None = None,
) -> SimpleLocation | None:
    """Recover one non-compound CDS directly from its TBLASTN HSP."""
    source_feature = match.reference.source_feature
    if match.reference.query_kind != "protein_cds":
        return None
    if source_feature is not None and isinstance(
        source_feature.location, CompoundLocation
    ):
        return None
    return _LegacySingleExonCdsRecovery(target, match, warn).recover()


def recover_complete_cds_location(
    target: TargetSequence, match: MatchedFeature | None
) -> SimpleLocation | None:
    """Recover a complete protein-CDS span even when its reference is compound."""
    if match is None or match.reference.query_kind != "protein_cds":
        return None
    return _LegacySingleExonCdsRecovery(target, match).recover()
