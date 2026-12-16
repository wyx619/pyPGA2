"""File discovery and sequence I/O helpers."""

from __future__ import annotations

import re
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from models import TargetSequence

GENBANK_SUFFIXES = frozenset({".gb", ".gbf", ".gbk", ".genbank"})
FASTA_SUFFIXES = frozenset({".fa", ".fas", ".fasta", ".fsa"})
TARGET_SUFFIXES = FASTA_SUFFIXES | GENBANK_SUFFIXES
_GENBANK_METADATA_KEYS = frozenset(
    {
        "accession",
        "keywords",
        "source",
        "organism",
        "taxonomy",
        "db_source",
        "references",
        "comment",
        "structured_comment",
        "segment",
    }
)


class InputError(ValueError):
    """Raised when an input file cannot be interpreted as a sequence file."""


def discover_files(directory: Path, suffixes: frozenset[str]) -> list[Path]:
    """Return matching direct children in deterministic path order.

    An input directory defines one annotation batch. Ignoring nested folders
    keeps archived targets and earlier output directories out of a new run.
    """
    if not directory.exists():
        raise InputError(f"Input directory does not exist: {directory}")
    if not directory.is_dir():
        raise InputError(f"Input path is not a directory: {directory}")
    return sorted(
        (
            path
            for path in directory.iterdir()
            if path.is_file() and path.suffix.lower() in suffixes
        ),
        key=lambda path: path.as_posix().casefold(),
    )


def discover_genbank_files(directory: Path) -> list[Path]:
    return discover_files(directory, GENBANK_SUFFIXES)


def discover_fasta_files(directory: Path) -> list[Path]:
    return discover_files(directory, FASTA_SUFFIXES)


def discover_target_files(directory: Path) -> list[Path]:
    return discover_files(directory, TARGET_SUFFIXES)


def read_genbank(path: Path) -> list[SeqRecord]:
    try:
        records = list(SeqIO.parse(path, "genbank"))
    except Exception as error:  # Biopython exposes several parser exception types.
        raise InputError(f"Unable to parse GenBank file {path}: {error}") from error
    if not records:
        raise InputError(f"GenBank file contains no records: {path}")
    return records


def normalize_identifier(value: str, fallback: str = "sequence") -> str:
    """Make an identifier safe for GenBank names and output file names."""
    value = value.strip() or fallback
    value = re.sub(r"[\s\\/:*?\"<>|]+", "_", value)
    value = value.strip("._") or fallback
    return value


def _validated_sequence(record: SeqRecord, path: Path) -> Seq:
    sequence = "".join(str(record.seq).split()).upper()
    if not sequence:
        raise InputError(f"Sequence record has an empty sequence: {path}")
    if any(base not in "ACGTURYKMSWBDHVN-" for base in sequence):
        raise InputError(f"Sequence record contains invalid nucleotide symbols: {path}")
    return Seq(sequence)


def _source_qualifiers(record: SeqRecord) -> dict[str, list[str]]:
    source = next(
        (feature for feature in record.features if feature.type == "source"), None
    )
    if source is None:
        return {}
    return {
        key: [str(value) for value in values]
        for key, values in source.qualifiers.items()
    }


def _genbank_target(record: SeqRecord, path: Path, fallback: str) -> TargetSequence:
    identifier = normalize_identifier(record.id or "", fallback)
    normalized = SeqRecord(
        _validated_sequence(record, path),
        id=identifier,
        name=identifier,
        description=record.description,
    )
    normalized.annotations = {
        key: value
        for key, value in record.annotations.items()
        if key in _GENBANK_METADATA_KEYS
    }
    accessions = record.annotations.get("accessions")
    if isinstance(accessions, (list, tuple)) and accessions:
        normalized.annotations["accession"] = str(accessions[0])
    normalized.dbxrefs = list(record.dbxrefs)
    return TargetSequence(
        path=path, record=normalized, source_qualifiers=_source_qualifiers(record)
    )


def read_targets(path: Path) -> list[TargetSequence]:
    """Read legacy FASTA targets and reannotation-ready GenBank targets.

    FASTA retains PGA v2's file-oriented behavior: only the final record from
    a multi-record file is used and the file stem supplies its output name.
    Each GenBank record is an independent reannotation target. Its old feature
    table is discarded, while meaningful record metadata and source qualifiers
    are retained for the new output record.
    """
    targets: list[TargetSequence] = []
    for target_path in discover_target_files(path):
        if target_path.suffix.lower() in FASTA_SUFFIXES:
            try:
                records = list(SeqIO.parse(target_path, "fasta"))
            except Exception as error:
                raise InputError(
                    f"Unable to parse FASTA file {target_path}: {error}"
                ) from error
            if not records:
                raise InputError(f"FASTA file contains no records: {target_path}")
            identifier = normalize_identifier(target_path.stem)
            normalized = SeqRecord(
                _validated_sequence(records[-1], target_path),
                id=identifier,
                name=identifier,
                description="",
            )
            targets.append(TargetSequence(path=target_path, record=normalized))
            continue

        for index, record in enumerate(read_genbank(target_path), start=1):
            targets.append(
                _genbank_target(record, target_path, f"{target_path.stem}_{index}")
            )
    if not targets:
        raise InputError(f"No FASTA or GenBank files found in target directory: {path}")
    return targets


def write_fasta(record: SeqRecord, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(record, path, "fasta")
