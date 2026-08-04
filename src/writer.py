"""Output helpers for annotated records and run diagnostics."""

from __future__ import annotations

from collections.abc import Collection
from pathlib import Path

from Bio import SeqIO

from models import AnnotationResult


def write_annotation(result: AnnotationResult, output_path: Path) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)
    SeqIO.write(result.record, output_path, "genbank")


def _annotated_gene_names(result: AnnotationResult) -> set[str]:
    names: set[str] = set()
    for feature in result.record.features:
        if feature.type != "gene":
            continue
        values = feature.qualifiers.get("gene", [])
        if values:
            names.add(str(values[0]))
    return names


def write_warnings(
    result: AnnotationResult,
    output_path: Path,
    *,
    reference_gene_names: Collection[str] | None = None,
    append: bool = False,
) -> None:
    """Write PGA-compatible run warnings and per-target gene inventory totals."""
    output_path.parent.mkdir(parents=True, exist_ok=True)
    mode = "a" if append else "w"
    with output_path.open(mode, encoding="utf-8", newline="\n") as handle:
        handle.write(f"{result.target.name}\n")
        for warning in result.warnings:
            handle.write(f"{warning.rstrip()}\n")
        if reference_gene_names is None:
            handle.write(
                f"Total number of genes annotated in the target plastome: {result.reference_gene_count}.\n"
            )
            return

        reference_names = list(
            dict.fromkeys(name for name in reference_gene_names if name)
        )
        annotated_names = _annotated_gene_names(result)
        missing_names = [
            name for name in reference_names if name not in annotated_names
        ]
        handle.write(
            f"Total number of genes in the reference plastome(s): {len(reference_names)}.\n"
        )
        handle.write(
            f"Total number of genes annotated in the target plastome: {len(annotated_names)}.\n"
        )
        handle.write(
            "All gene names from the reference plastome(s) that were not annotated in the target plastome:\n"
        )
        handle.write("".join(f"{name}\t" for name in missing_names))
        handle.write("\n\n")
