"""Controlled creation of annotation output directories."""

from __future__ import annotations

import shutil
from pathlib import Path
from uuid import uuid4


class OutputError(RuntimeError):
    """Raised when an output location is unsafe to use."""


def validate_output_directory(path: Path, *, overwrite: bool = True) -> Path:
    """Validate an output path without creating, deleting, or replacing anything."""
    resolved = path.expanduser().resolve()
    if resolved == resolved.parent:
        raise OutputError(f"Output directory must not be a filesystem root: {path}")
    if path.exists():
        if path.is_symlink():
            raise OutputError(f"Output directory must not be a symbolic link: {path}")
        if not path.is_dir():
            raise OutputError(f"Output path is not a directory: {path}")
    return resolved


def prepare_output_directory(path: Path, *, overwrite: bool = True) -> Path:
    """Create an empty output directory, requiring explicit replacement approval."""
    validate_output_directory(path, overwrite=overwrite)
    if path.exists():
        shutil.rmtree(path)
    path.mkdir(parents=True, exist_ok=False)
    return path


def replace_output_directory(staged_directory: Path, path: Path, *, overwrite: bool = True) -> Path:
    """Publish a completed staged directory, restoring old output if publishing fails."""
    destination = validate_output_directory(path, overwrite=overwrite)
    staged = staged_directory.resolve()
    if not staged.is_dir():
        raise OutputError(f"Staged output directory does not exist: {staged_directory}")
    if staged == destination:
        raise OutputError("Staged output directory must differ from the destination")

    backup: Path | None = None
    if destination.exists():
        backup = destination.with_name(f".{destination.name}.pga2-backup-{uuid4().hex}")
        destination.replace(backup)
    try:
        staged.replace(destination)
    except OSError:
        if backup is not None and backup.exists() and not destination.exists():
            backup.replace(destination)
        raise
    if backup is not None:
        shutil.rmtree(backup)
    return destination

