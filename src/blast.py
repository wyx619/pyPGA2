"""Safe, deterministic wrappers around the BLAST+ executables shipped with PGA2."""

from __future__ import annotations

import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from models import BlastHit, ReferenceFeature

QUERY_GROUP_ORDER = (
    "nucleotide_rna",
    "nucleotide_gene",
    "protein_cds",
    "protein_exon",
)


def _candidate_names(name: str) -> tuple[str, ...]:
    return (f"{name}.exe", name) if os.name == "nt" else (name, f"{name}.exe")


def _directory_candidate(directory: Path, name: str) -> Path:
    candidates = tuple(directory / candidate for candidate in _candidate_names(name))
    return next(
        (candidate for candidate in candidates if candidate.is_file()), candidates[0]
    )


def _resolve_executable(name: str, directory: Path | None) -> Path:
    if directory is not None:
        return _directory_candidate(directory, name)

    for candidate in _candidate_names(name):
        discovered = shutil.which(candidate)
        if discovered:
            return Path(discovered)
    return Path(_candidate_names(name)[0])


class BlastError(RuntimeError):
    """Raised when a BLAST+ executable cannot complete successfully."""


@dataclass(frozen=True, slots=True)
class BlastPaths:
    makeblastdb: Path
    blastn: Path
    tblastn: Path

    @classmethod
    def from_directory(cls, directory: Path) -> BlastPaths:
        """Build paths from a directory while supporting Windows and POSIX names."""
        return cls(
            makeblastdb=_directory_candidate(directory, "makeblastdb"),
            blastn=_directory_candidate(directory, "blastn"),
            tblastn=_directory_candidate(directory, "tblastn"),
        )

    @classmethod
    def resolve(
        cls,
        *,
        directory: Path | None = None,
    ) -> BlastPaths:
        """Resolve BLAST+ from an explicit directory or the process PATH."""
        resolved = {
            "makeblastdb": _resolve_executable("makeblastdb", directory),
            "blastn": _resolve_executable("blastn", directory),
            "tblastn": _resolve_executable("tblastn", directory),
        }
        paths = cls(**resolved)
        paths.validate()
        return paths

    @property
    def directory(self) -> Path | None:
        directories = {
            path.parent for path in (self.makeblastdb, self.blastn, self.tblastn)
        }
        return next(iter(directories)) if len(directories) == 1 else None

    def validate(self) -> None:
        missing = [
            str(path)
            for path in (self.makeblastdb, self.blastn, self.tblastn)
            if not path.is_file()
        ]
        if missing:
            names = ", ".join(missing)
            raise BlastError(
                f"Missing BLAST+ executable(s): {names}. Install BLAST+ and add it to PATH, "
                "or pass --blast-dir."
            )


@dataclass(frozen=True, slots=True)
class BlastRun:
    program: str
    query_path: Path
    output_path: Path


def parse_outfmt6(path: Path) -> list[BlastHit]:
    """Parse the twelve standard BLAST outfmt 6 columns."""
    hits: list[BlastHit] = []
    if not path.exists():
        raise BlastError(f"BLAST output was not created: {path}")
    for line_number, raw_line in enumerate(
        path.read_text(encoding="utf-8", errors="replace").splitlines(), start=1
    ):
        line = raw_line.strip()
        if not line:
            continue
        fields = line.split()
        if len(fields) != 12:
            raise BlastError(
                f"Invalid BLAST outfmt 6 row at {path}:{line_number}: expected 12 columns"
            )
        try:
            hits.append(
                BlastHit(
                    query_id=fields[0],
                    subject_id=fields[1],
                    identity=float(fields[2]),
                    alignment_length=int(fields[3]),
                    mismatches=int(fields[4]),
                    gap_opens=int(fields[5]),
                    query_start=int(fields[6]),
                    query_end=int(fields[7]),
                    subject_start=int(fields[8]),
                    subject_end=int(fields[9]),
                    evalue=float(fields[10]),
                    bitscore=float(fields[11]),
                )
            )
        except ValueError as error:
            raise BlastError(
                f"Invalid numeric value in BLAST output at {path}:{line_number}"
            ) from error
    return hits


class BlastRunner:
    """Run BLAST+ without shell interpolation and retain useful diagnostics."""

    def __init__(
        self, paths: BlastPaths, *, timeout_seconds: float | None = None
    ) -> None:
        self.paths = paths
        self.timeout_seconds = timeout_seconds
        self.paths.validate()

    def _run(self, command: list[str], *, log_path: Path | None = None) -> None:
        try:
            completed = subprocess.run(
                command,
                check=False,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=self.timeout_seconds,
            )
        except OSError as error:
            raise BlastError(
                f"Unable to start BLAST+ command {command[0]}: {error}"
            ) from error
        except subprocess.TimeoutExpired as error:
            raise BlastError(
                f"BLAST+ command timed out: {' '.join(command)}"
            ) from error

        if log_path is not None:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            with log_path.open("a", encoding="utf-8") as log_file:
                log_file.write(f"$ {' '.join(command)}\n")
                log_file.write(completed.stdout)
                log_file.write(completed.stderr)
                if completed.stdout or completed.stderr:
                    log_file.write("\n")
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout).strip()
            raise BlastError(
                f"BLAST+ command failed ({completed.returncode}): {detail}"
            )

    def make_database(
        self, fasta_path: Path, database_prefix: Path, *, log_path: Path | None = None
    ) -> None:
        database_prefix.parent.mkdir(parents=True, exist_ok=True)
        self._run(
            [
                str(self.paths.makeblastdb),
                "-in",
                str(fasta_path),
                "-dbtype",
                "nucl",
                "-parse_seqids",
                "-out",
                str(database_prefix),
            ],
            log_path=log_path,
        )

    def search(
        self,
        *,
        query_path: Path,
        database_prefix: Path,
        output_path: Path,
        protein: bool,
        log_path: Path | None = None,
    ) -> BlastRun:
        program = self.paths.tblastn if protein else self.paths.blastn
        task = "tblastn" if protein else "blastn"
        self._run(
            [
                str(program),
                "-task",
                task,
                "-query",
                str(query_path),
                "-db",
                str(database_prefix),
                "-outfmt",
                "6",
                "-max_hsps",
                "1",
                "-max_target_seqs",
                "1",
                "-out",
                str(output_path),
            ],
            log_path=log_path,
        )
        return BlastRun(program=task, query_path=query_path, output_path=output_path)

    def annotate_queries(
        self,
        *,
        target_fasta: Path,
        query_groups: dict[str, list[ReferenceFeature]],
        work_dir: Path,
        log_path: Path | None = None,
    ) -> list[BlastHit]:
        """Build one target DB and execute all query groups for one target."""
        database_prefix = self.build_target_database(target_fasta, work_dir)
        all_hits: list[BlastHit] = []
        for group_name in QUERY_GROUP_ORDER:
            all_hits.extend(
                self.search_query_group(
                    group_name=group_name,
                    features=query_groups.get(group_name, []),
                    database_prefix=database_prefix,
                    work_dir=work_dir,
                    log_path=log_path,
                )
            )
        return all_hits

    def build_target_database(self, target_fasta: Path, work_dir: Path) -> Path:
        """Build the nucleotide database shared by a target's four query groups."""
        work_dir.mkdir(parents=True, exist_ok=True)
        database_prefix = work_dir / "target"
        self.make_database(
            target_fasta, database_prefix, log_path=work_dir / "makeblastdb.log"
        )
        return database_prefix

    def search_query_group(
        self,
        *,
        group_name: str,
        features: list[ReferenceFeature],
        database_prefix: Path,
        work_dir: Path,
        log_path: Path | None = None,
    ) -> list[BlastHit]:
        """Search one independently runnable reference query group."""
        if not features:
            return []
        query_path = work_dir / f"{group_name}.fasta"
        query_path.write_text(
            "".join(
                f">{feature.query_id}\n{feature.sequence}\n" for feature in features
            ),
            encoding="ascii",
        )
        output_path = work_dir / f"{group_name}.blast.tsv"
        self.search(
            query_path=query_path,
            database_prefix=database_prefix,
            output_path=output_path,
            protein=group_name.startswith("protein"),
            log_path=log_path,
        )
        return parse_outfmt6(output_path)
