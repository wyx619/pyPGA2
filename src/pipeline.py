"""Orchestration entry points for the Python annotation engine."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

from blast import BlastPaths, BlastRunner
from config import AnnotationConfig
from hits import filter_matches, select_best_hits
from ir import find_inverted_repeat
from models import AnnotationResult, ReferenceFeature, TargetSequence
from output import OutputError, replace_output_directory, validate_output_directory
from pga_io import read_targets, write_fasta
from reconstruct import reconstruct_record
from reference import group_reference_features, load_reference_features
from writer import write_annotation, write_warnings


@dataclass(frozen=True, slots=True)
class PreflightReport:
    reference_feature_count: int
    target_count: int
    query_group_counts: dict[str, int]


def _load_inputs(
    config: AnnotationConfig,
) -> tuple[
    list[ReferenceFeature], list[TargetSequence], dict[str, list[ReferenceFeature]]
]:
    """Load and validate every immutable input shared by preflight and annotation."""
    features = load_reference_features(config.reference_dir)
    targets = read_targets(config.target_dir)
    BlastPaths.resolve(directory=config.blast_dir)
    groups = group_reference_features(features)
    return features, targets, groups


def preflight(config: AnnotationConfig) -> PreflightReport:
    """Validate all immutable inputs before an annotation run can mutate output."""
    features, targets, groups = _load_inputs(config)
    return PreflightReport(
        reference_feature_count=len(features),
        target_count=len(targets),
        query_group_counts={
            name: len(entries) for name, entries in sorted(groups.items())
        },
    )


def _paths_overlap(first: Path, second: Path) -> bool:
    return (
        first == second or first.is_relative_to(second) or second.is_relative_to(first)
    )


def _validate_output_scope(config: AnnotationConfig) -> Path:
    """Reject an output location that could delete or contaminate an input tree."""
    output = validate_output_directory(config.output_dir)
    for label, input_path in (
        ("reference", config.reference_dir),
        ("target", config.target_dir),
    ):
        resolved_input = input_path.expanduser().resolve()
        if _paths_overlap(output, resolved_input):
            raise OutputError(
                f"Output directory must not overlap the {label} directory: {config.output_dir}"
            )
    return output


def _output_stems(targets: Iterable[TargetSequence]) -> list[str]:
    """Produce Windows-safe, collision-free output stems in input order."""
    stems: list[str] = []
    used: set[str] = set()
    for target in targets:
        candidate = target.name
        suffix = 2
        while candidate.casefold() in used:
            candidate = f"{target.name}_{suffix}"
            suffix += 1
        used.add(candidate.casefold())
        stems.append(candidate)
    return stems


def annotate(config: AnnotationConfig) -> list[AnnotationResult]:
    """Run the Python annotation pipeline and publish complete results atomically.

    Inputs and the destination are validated before BLAST runs. Results are first
    written under a sibling temporary directory; the destination changes only
    after every target has been reconstructed and serialized successfully.
    """
    _features, targets, query_groups = _load_inputs(config)
    output = _validate_output_scope(config)
    output_parent = output.parent
    output_parent.mkdir(parents=True, exist_ok=True)
    query_features = [
        feature for entries in query_groups.values() for feature in entries
    ]
    # PGA builds its missing-name report from two query tables: RNA names
    # first, then protein-coding names, preserving each table's first row.
    reference_gene_names = list(
        dict.fromkeys(
            feature.name for feature in _features if feature.kind in {"tRNA", "rRNA"}
        )
    ) + list(
        dict.fromkeys(
            feature.name for feature in _features if feature.kind in {"gene", "CDS"}
        )
    )
    output_stems = _output_stems(targets)
    results: list[AnnotationResult] = []

    with TemporaryDirectory(
        prefix=f".{output.name}.pga2-", dir=output_parent
    ) as temporary_directory:
        workspace = Path(temporary_directory)
        staged_output = workspace / "output"
        staged_output.mkdir()
        runner = BlastRunner(BlastPaths.resolve(directory=config.blast_dir))
        for target, output_stem in zip(targets, output_stems, strict=True):
            target_workspace = workspace / "targets" / output_stem
            target_fasta = target_workspace / "target.fasta"
            write_fasta(target.record, target_fasta)
            hits = runner.annotate_queries(
                target_fasta=target_fasta,
                query_groups=query_groups,
                work_dir=target_workspace / "blast",
                log_path=target_workspace / "screen.log",
            )
            inverted_repeat = find_inverted_repeat(
                target.record,
                runner,
                target_workspace / "ir",
                minimum_length=config.inverted_repeat_minimum,
            )
            matches = select_best_hits(hits, query_features)
            filtered_matches, warnings = filter_matches(matches, config)
            result = reconstruct_record(
                target,
                filtered_matches,
                config,
                warnings=warnings,
                inverted_repeat=inverted_repeat,
            )
            result.reference_gene_count = len(reference_gene_names)
            write_annotation(result, staged_output / f"{output_stem}.gb")
            write_warnings(
                result,
                staged_output / config.warning_log_name,
                reference_gene_names=reference_gene_names,
                append=bool(results),
            )
            results.append(result)

        replace_output_directory(staged_output, output)
    return results
