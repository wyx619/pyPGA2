"""Run the Perl oracle and Python implementation on the same isolated inputs.

This module is intentionally kept under ``tests``: it is a migration tool, not
part of the production annotation API.  The Perl program writes temporary
files beside its inputs, so every side of a comparison receives its own copy
of the reference and target trees.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import warnings
from dataclasses import dataclass, replace
from pathlib import Path
from tempfile import TemporaryDirectory

import click
from Bio import BiopythonParserWarning, SeqIO
from rich.console import Console

from compare import semantic_differences
from config import AnnotationConfig, CoverageRange
from pipeline import annotate

PROJECT_DIR = Path(__file__).resolve().parents[1]
CONSOLE = Console()
_MISSING_GENES_HEADER = (
    "All gene names from the reference plastome(s) that were not annotated "
    "in the target plastome:"
)


@dataclass(frozen=True, slots=True)
class ParityOptions:
    """Legacy PGA options represented in a form both runners can consume."""

    inverted_repeat_minimum: int = 1000
    protein_identity_minimum: int = 40
    link_rps12: bool = True
    retain_redundant_cds: bool = False
    qcoverage: str = "0.5,2.0"
    topology: str = "circular"
    warning_prefix: str = "warning"

    @property
    def link_flag(self) -> str:
        return "Y" if self.link_rps12 else "N"

    @property
    def redundancy_flag(self) -> str:
        return "Y" if self.retain_redundant_cds else "N"


DEFAULT_OPTIONS = ParityOptions()


@dataclass(frozen=True, slots=True)
class ParityReport:
    """Normalized result of one Perl/Python comparison."""

    options: ParityOptions
    records: tuple[str, ...]
    feature_differences: dict[str, tuple[str, ...]]
    warning_differences: tuple[str, ...]
    perl_stdout: str
    perl_stderr: str

    @property
    def passed(self) -> bool:
        return not self.feature_differences and not self.warning_differences


class ParityError(RuntimeError):
    """Raised when the legacy oracle cannot complete a comparison."""


def default_matrix() -> tuple[ParityOptions, ...]:
    """Return a compact matrix covering every public compatibility switch.

    The cases are intentionally one-dimensional variations from the legacy
    defaults.  This makes a failure attributable to one option while still
    exercising the full option surface; callers can add Cartesian products
    when investigating a specific interaction.
    """

    default = ParityOptions()
    return (
        default,
        replace(default, link_rps12=False),
        replace(default, retain_redundant_cds=True),
        replace(default, qcoverage="0.25,1.5"),
        replace(default, protein_identity_minimum=80),
        replace(default, inverted_repeat_minimum=500),
        replace(default, topology="linear"),
    )


def interaction_matrix() -> tuple[ParityOptions, ...]:
    """Return targeted combinations likely to expose option interactions."""

    default = ParityOptions()
    return (
        replace(default, link_rps12=False, retain_redundant_cds=True),
        replace(default, retain_redundant_cds=True, qcoverage="0.25,1.5"),
        replace(default, retain_redundant_cds=True, topology="linear"),
        replace(default, link_rps12=False, topology="linear"),
        replace(default, link_rps12=False, inverted_repeat_minimum=500),
        replace(default, retain_redundant_cds=True, protein_identity_minimum=80),
    )


def _copy_inputs(reference: Path, target: Path, destination: Path) -> tuple[Path, Path]:
    destination.mkdir(parents=True, exist_ok=True)
    reference_copy = destination / "reference"
    target_copy = destination / "target"
    shutil.copytree(reference, reference_copy)
    shutil.copytree(target, target_copy)
    return reference_copy, target_copy


def _oracle_environment(blast_dir: Path) -> dict[str, str]:
    environment = os.environ.copy()
    environment["BLASTDB"] = str(blast_dir)
    environment["BLASTMAT"] = str(blast_dir)
    environment["PATH"] = str(blast_dir) + os.pathsep + environment.get("PATH", "")
    return environment


def _run_perl(
    *,
    reference: Path,
    target: Path,
    output: Path,
    blast_dir: Path,
    options: ParityOptions,
) -> subprocess.CompletedProcess[str]:
    configured_perl = os.environ.get("PGA2_PERL_EXE")
    perl_path = Path(configured_perl) if configured_perl else None
    if perl_path is None:
        discovered_perl = shutil.which("perl.exe") or shutil.which("perl")
        perl_path = Path(discovered_perl) if discovered_perl else None
    if perl_path is None or not perl_path.is_file():
        raise ParityError(
            "Perl executable not found; set PGA2_PERL_EXE or add Perl to PATH"
        )
    script_path = PROJECT_DIR / "validation" / "PGA_v2.pl"
    if not script_path.is_file():
        raise ParityError(f"Perl oracle not found: {script_path}")

    command = [
        str(perl_path),
        str(script_path),
        "--reference",
        str(reference),
        "--target",
        str(target),
        "--ir",
        str(options.inverted_repeat_minimum),
        "--pidentity",
        str(options.protein_identity_minimum),
        "--link",
        options.link_flag,
        "--redundancy",
        options.redundancy_flag,
        "--qcoverage",
        options.qcoverage,
        "--out",
        str(output),
        "--form",
        options.topology,
        "--warning",
        options.warning_prefix,
    ]
    completed = subprocess.run(
        command,
        check=False,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        cwd=output.parent,
        env=_oracle_environment(blast_dir),
    )
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout).strip()
        raise ParityError(
            f"Perl oracle failed with exit code {completed.returncode}: {detail}"
        )
    return completed


def _normalize_text(path: Path) -> str:
    if not path.is_file():
        return ""
    return (
        path.read_text(encoding="utf-8", errors="replace")
        .replace("\r\n", "\n")
        .replace("\r", "\n")
    )


def _warning_differences(
    perl_output: Path, python_output: Path, warning_name: str
) -> tuple[str, ...]:
    expected = _normalize_text(perl_output / f"{warning_name}.log")
    actual = _normalize_text(python_output / f"{warning_name}.log")
    if expected == actual:
        return ()
    expected_lines = expected.splitlines()
    actual_lines = actual.splitlines()
    differences: list[str] = []
    for index in range(max(len(expected_lines), len(actual_lines))):
        left = expected_lines[index] if index < len(expected_lines) else "<missing>"
        right = actual_lines[index] if index < len(actual_lines) else "<missing>"
        if left == right:
            continue
        # Perl emits this one row in hash-key order. Keep duplicate names visible.
        if (
            0 < index < min(len(expected_lines), len(actual_lines))
            and expected_lines[index - 1] == _MISSING_GENES_HEADER
            and actual_lines[index - 1] == _MISSING_GENES_HEADER
            and left.endswith("\t")
            and right.endswith("\t")
            and sorted(left.split("\t")) == sorted(right.split("\t"))
        ):
            continue
        differences.append(
            f"warning line {index + 1}: expected {left!r}, actual {right!r}"
        )
    return tuple(differences)


def _record_paths(directory: Path) -> dict[str, Path]:
    return {path.stem: path for path in directory.glob("*.gb")}


def _read_genbank(path: Path):
    """Read an oracle record while hiding its known malformed LOCUS warning."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", BiopythonParserWarning)
        return SeqIO.read(path, "genbank")


def run_parity(
    reference: Path,
    target: Path,
    *,
    blast_dir: Path = PROJECT_DIR / "validation" / "blast",
    options: ParityOptions = DEFAULT_OPTIONS,
) -> ParityReport:
    """Run both implementations and return semantic differences by record."""

    reference = reference.expanduser().resolve()
    target = target.expanduser().resolve()
    blast_dir = blast_dir.expanduser().resolve()
    if not reference.is_dir():
        raise ParityError(f"Reference directory does not exist: {reference}")
    if not target.is_dir():
        raise ParityError(f"Target directory does not exist: {target}")
    if not blast_dir.is_dir():
        raise ParityError(f"BLAST directory does not exist: {blast_dir}")

    cache = PROJECT_DIR / ".pytest_cache"
    cache.mkdir(exist_ok=True)
    with TemporaryDirectory(prefix="pga2-parity-", dir=cache) as temporary:
        workspace = Path(temporary)
        perl_inputs = workspace / "perl-inputs"
        python_inputs = workspace / "python-inputs"
        perl_reference, perl_target = _copy_inputs(reference, target, perl_inputs)
        python_reference, python_target = _copy_inputs(reference, target, python_inputs)
        perl_output = workspace / "perl-output"
        python_output = workspace / "python-output"

        perl_run = _run_perl(
            reference=perl_reference,
            target=perl_target,
            output=perl_output,
            blast_dir=blast_dir,
            options=options,
        )
        annotate(
            AnnotationConfig(
                reference_dir=python_reference,
                target_dir=python_target,
                output_dir=python_output,
                blast_dir=blast_dir,
                inverted_repeat_minimum=options.inverted_repeat_minimum,
                protein_identity_minimum=float(options.protein_identity_minimum),
                link_rps12=options.link_rps12,
                retain_redundant_cds=options.retain_redundant_cds,
                qcoverage=CoverageRange.parse(options.qcoverage),
                topology=options.topology,
                warning_prefix=options.warning_prefix,
            )
        )

        perl_records = _record_paths(perl_output)
        python_records = _record_paths(python_output)
        records = tuple(sorted(set(perl_records) | set(python_records)))
        feature_differences: dict[str, tuple[str, ...]] = {}
        for name in records:
            if name not in perl_records:
                feature_differences[name] = ("record missing from Perl output",)
                continue
            if name not in python_records:
                feature_differences[name] = ("record missing from Python output",)
                continue
            expected = _read_genbank(perl_records[name])
            actual = _read_genbank(python_records[name])
            differences = semantic_differences(expected, actual)
            if differences:
                feature_differences[name] = tuple(differences)
        warning_differences = _warning_differences(
            perl_output, python_output, options.warning_prefix
        )
        return ParityReport(
            options=options,
            records=records,
            feature_differences=feature_differences,
            warning_differences=warning_differences,
            perl_stdout=perl_run.stdout,
            perl_stderr=perl_run.stderr,
        )


def _format_options(options: ParityOptions) -> str:
    return (
        f"ir={options.inverted_repeat_minimum}, "
        f"pidentity={options.protein_identity_minimum}, "
        f"link={options.link_flag}, redundancy={options.redundancy_flag}, "
        f"qcoverage={options.qcoverage}, form={options.topology}"
    )


@click.command("parity")
@click.option(
    "--reference",
    required=True,
    type=click.Path(path_type=Path),
    help="Reference GenBank directory.",
)
@click.option(
    "--target",
    required=True,
    type=click.Path(path_type=Path),
    help="Target FASTA directory.",
)
@click.option(
    "--blast-dir",
    type=click.Path(path_type=Path),
    default=PROJECT_DIR / "validation" / "blast",
    show_default=True,
    help="Directory containing BLAST+ executables.",
)
@click.option(
    "--matrix", is_flag=True, help="Run the one-dimensional compatibility matrix."
)
@click.option(
    "--interactions",
    is_flag=True,
    help="Run targeted combinations of compatibility switches.",
)
@click.option("--ir", type=click.IntRange(min=1), default=1000, show_default=True)
@click.option(
    "--pidentity", type=click.IntRange(min=0, max=100), default=40, show_default=True
)
@click.option("--link", type=click.Choice(("Y", "N")), default="Y", show_default=True)
@click.option(
    "--redundancy", type=click.Choice(("Y", "N")), default="N", show_default=True
)
@click.option("--qcoverage", default="0.5,2.0", show_default=True)
@click.option(
    "--form",
    type=click.Choice(("circular", "linear")),
    default="circular",
    show_default=True,
)
def parity_command(
    reference: Path,
    target: Path,
    blast_dir: Path,
    matrix: bool,
    interactions: bool,
    ir: int,
    pidentity: int,
    link: str,
    redundancy: str,
    qcoverage: str,
    form: str,
) -> None:
    """Compare PGA_v2.pl and Python outputs by normalized GenBank semantics."""
    if matrix and interactions:
        raise click.UsageError("--matrix and --interactions are mutually exclusive.")
    if interactions:
        cases = interaction_matrix()
    elif matrix:
        cases = default_matrix()
    else:
        cases = (
            ParityOptions(
                inverted_repeat_minimum=ir,
                protein_identity_minimum=pidentity,
                link_rps12=link == "Y",
                retain_redundant_cds=redundancy == "Y",
                qcoverage=qcoverage,
                topology=form,
            ),
        )

    failures = 0
    for index, options in enumerate(cases, start=1):
        CONSOLE.print(f"[{index}/{len(cases)}] {_format_options(options)}")
        report = run_parity(reference, target, blast_dir=blast_dir, options=options)
        if report.passed:
            CONSOLE.print(f"  [bold green]PASS[/] ({len(report.records)} record(s))")
            continue
        failures += 1
        CONSOLE.print("  [bold red]FAIL[/]")
        for name, differences in report.feature_differences.items():
            CONSOLE.print(f"  {name}:")
            for difference in differences:
                CONSOLE.print(f"    {difference}", markup=False)
        for difference in report.warning_differences:
            CONSOLE.print(f"  {difference}", markup=False)
    if failures:
        raise click.ClickException(f"{failures} parity case(s) failed")


def main(argv: list[str] | None = None) -> int:
    """Run the Click parity command while retaining the script API."""
    try:
        parity_command.main(args=argv, prog_name="pga2-parity", standalone_mode=False)
    except click.ClickException as error:
        Console(stderr=True).print(f"[bold red]Error:[/] {error.format_message()}")
        return error.exit_code
    except click.Abort:
        Console(stderr=True).print("[bold yellow]Aborted.[/]")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
