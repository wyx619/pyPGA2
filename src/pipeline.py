"""Orchestration entry points for the Python annotation engine."""

from __future__ import annotations

import os
from collections.abc import Iterable
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

from blast import QUERY_GROUP_ORDER, BlastPaths, BlastRunner
from config import AnnotationConfig
from hits import filter_matches, select_best_hits
from ir import InvertedRepeat, find_inverted_repeat
from models import AnnotationResult, BlastHit, ReferenceFeature, TargetSequence
from output import OutputError, replace_output_directory, validate_output_directory
from pga_io import read_targets, write_fasta
from reconstruct import reconstruct_record
from reference import group_reference_features, load_reference_features
from writer import write_annotation, write_warnings

SINGLE_TARGET_BLAST_WORKERS = 4
LOGICAL_PROCESSOR_COUNT = max(1, os.cpu_count() or 1)


@dataclass(frozen=True, slots=True)
class PreflightReport:
    reference_feature_count: int
    target_count: int
    query_group_counts: dict[str, int]


@dataclass(frozen=True, slots=True)
class ExecutionPlan:
    """Fixed CPU allocation for target-level and per-target BLAST concurrency."""

    logical_processors: int
    requested_target_workers: int
    target_workers: int
    blast_workers_per_target: int

    @property
    def target_workers_were_limited(self) -> bool:
        return self.target_workers < self.requested_target_workers


def execution_plan(config: AnnotationConfig) -> ExecutionPlan:
    """Allocate four BLAST slots to each active target when the CPU permits it."""
    if LOGICAL_PROCESSOR_COUNT >= SINGLE_TARGET_BLAST_WORKERS:
        blast_workers_per_target = SINGLE_TARGET_BLAST_WORKERS
    else:
        blast_workers_per_target = 1
    maximum_target_workers = max(1, LOGICAL_PROCESSOR_COUNT // blast_workers_per_target)
    return ExecutionPlan(
        logical_processors=LOGICAL_PROCESSOR_COUNT,
        requested_target_workers=config.threads,
        target_workers=min(config.threads, maximum_target_workers),
        blast_workers_per_target=blast_workers_per_target,
    )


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


def _annotate_target(
    target: TargetSequence,
    output_stem: str,
    *,
    runner: BlastRunner,
    query_groups: dict[str, list[ReferenceFeature]],
    query_features: list[ReferenceFeature],
    config: AnnotationConfig,
    workspace: Path,
    blast_workers: int,
) -> AnnotationResult:
    """Annotate one target, using at most four independent BLAST processes."""
    target_workspace = workspace / "targets" / output_stem
    target_fasta = target_workspace / "target.fasta"
    write_fasta(target.record, target_fasta)
    hits, inverted_repeat = _find_target_evidence(
        target=target,
        target_fasta=target_fasta,
        runner=runner,
        query_groups=query_groups,
        config=config,
        workspace=target_workspace,
        blast_workers=blast_workers,
    )
    matches = select_best_hits(hits, query_features)
    filtered_matches, warnings = filter_matches(matches, config)
    return reconstruct_record(
        target,
        filtered_matches,
        config,
        warnings=warnings,
        inverted_repeat=inverted_repeat,
    )


def _find_target_evidence(
    *,
    target: TargetSequence,
    target_fasta: Path,
    runner: BlastRunner,
    query_groups: dict[str, list[ReferenceFeature]],
    config: AnnotationConfig,
    workspace: Path,
    blast_workers: int,
) -> tuple[list[BlastHit], InvertedRepeat | None]:
    """Run the four query tables and IR discovery without exceeding one target's budget."""
    blast_workspace = workspace / "blast"
    database_prefix = runner.build_target_database(target_fasta, blast_workspace)

    def search_group(group_name: str) -> list[BlastHit]:
        return runner.search_query_group(
            group_name=group_name,
            features=query_groups.get(group_name, []),
            database_prefix=database_prefix,
            work_dir=blast_workspace,
        )

    def search_inverted_repeat() -> InvertedRepeat | None:
        return find_inverted_repeat(
            target.record,
            runner,
            workspace / "ir",
            minimum_length=config.inverted_repeat_minimum,
        )

    group_names = [name for name in QUERY_GROUP_ORDER if query_groups.get(name)]
    if blast_workers == 1:
        grouped_hits = {name: search_group(name) for name in group_names}
        inverted_repeat = search_inverted_repeat()
    else:
        grouped_hits: dict[str, list[BlastHit]] = {}
        with ThreadPoolExecutor(
            max_workers=blast_workers, thread_name_prefix="pga2-blast"
        ) as executor:
            futures = {
                executor.submit(search_group, group_name): group_name
                for group_name in group_names
            }
            ir_future = executor.submit(search_inverted_repeat)
            try:
                for future in as_completed(futures):
                    grouped_hits[futures[future]] = future.result()
                inverted_repeat = ir_future.result()
            except Exception:
                for future in (*futures, ir_future):
                    future.cancel()
                raise

    hits = [hit for group_name in group_names for hit in grouped_hits[group_name]]
    return hits, inverted_repeat


def _annotate_targets(
    targets: list[TargetSequence],
    output_stems: list[str],
    *,
    runner: BlastRunner,
    query_groups: dict[str, list[ReferenceFeature]],
    query_features: list[ReferenceFeature],
    config: AnnotationConfig,
    workspace: Path,
    plan: ExecutionPlan,
) -> list[AnnotationResult]:
    """Run independent targets concurrently while preserving input result order."""
    target_jobs = list(zip(targets, output_stems, strict=True))
    if plan.target_workers == 1 or len(target_jobs) == 1:
        return [
            _annotate_target(
                target,
                output_stem,
                runner=runner,
                query_groups=query_groups,
                query_features=query_features,
                config=config,
                workspace=workspace,
                blast_workers=plan.blast_workers_per_target,
            )
            for target, output_stem in target_jobs
        ]

    results: list[AnnotationResult | None] = [None] * len(target_jobs)
    worker_count = min(plan.target_workers, len(target_jobs))
    with ThreadPoolExecutor(
        max_workers=worker_count, thread_name_prefix="pga2-target"
    ) as executor:
        futures = {
            executor.submit(
                _annotate_target,
                target,
                output_stem,
                runner=runner,
                query_groups=query_groups,
                query_features=query_features,
                config=config,
                workspace=workspace,
                blast_workers=plan.blast_workers_per_target,
            ): index
            for index, (target, output_stem) in enumerate(target_jobs)
        }
        try:
            for future in as_completed(futures):
                results[futures[future]] = future.result()
        except Exception:
            for future in futures:
                future.cancel()
            raise

    if any(result is None for result in results):
        raise RuntimeError("Target annotation completed without a result")
    return [result for result in results if result is not None]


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
    plan = execution_plan(config)
    with TemporaryDirectory(
        prefix=f".{output.name}.pga2-", dir=output_parent
    ) as temporary_directory:
        workspace = Path(temporary_directory)
        staged_output = workspace / "output"
        staged_output.mkdir()
        runner = BlastRunner(BlastPaths.resolve(directory=config.blast_dir))
        results = _annotate_targets(
            targets,
            output_stems,
            runner=runner,
            query_groups=query_groups,
            query_features=query_features,
            config=config,
            workspace=workspace,
            plan=plan,
        )
        for index, (result, output_stem) in enumerate(
            zip(results, output_stems, strict=True)
        ):
            result.reference_gene_count = len(reference_gene_names)
            write_annotation(result, staged_output / f"{output_stem}.gb")
            write_warnings(
                result,
                staged_output / config.warning_log_name,
                reference_gene_names=reference_gene_names,
                append=bool(index),
            )

        replace_output_directory(staged_output, output)
    return results
