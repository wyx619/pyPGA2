"""Click and Rich command-line interface for PGA2."""

from __future__ import annotations

import re
import sys
from collections.abc import Callable, Sequence
from io import StringIO
from pathlib import Path
from typing import Any

import click
from rich.console import Console
from rich.markup import escape
from rich.panel import Panel
from rich.table import Table
from rich.text import Text

from config import AnnotationConfig, ConfigurationError, CoverageRange
from pipeline import annotate, execution_plan, preflight

VERSION = "2.1.0"
REFERENCE_ALIASES = {
    "ang": "angiosperms",
    "gym": "gymnosperms",
}


def _bundled_reference_directory(group: str) -> Path:
    """Locate a bundled reference in a source checkout or installed runtime."""
    candidates = (
        Path(__file__).resolve().parent / "reference" / group,
        Path(sys.prefix) / "reference" / group,
    )
    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    raise click.UsageError(f"Bundled reference is unavailable: {group}")


def _annotation_options() -> Callable[[Callable[..., Any]], Callable[..., Any]]:
    """Attach the shared PGA v2 option surface to a Click command."""

    options = (
        click.option(
            "-r",
            "--reference",
            type=click.Path(path_type=Path, file_okay=False, dir_okay=True),
            metavar="DIR",
            help="Reference GenBank directory, or ang (Amborella) / gym (Zamia).",
        ),
        click.option(
            "-t",
            "--target",
            type=click.Path(path_type=Path, file_okay=False, dir_okay=True),
            metavar="DIR",
            help="Target FASTA or GenBank directory.",
        ),
        click.option(
            "-i",
            "--ir",
            "inverted_repeat_minimum",
            type=click.IntRange(min=1),
            default=1000,
            show_default=True,
            metavar="BP",
            help="Minimum inverted-repeat length.",
        ),
        click.option(
            "-p",
            "--pidentity",
            "protein_identity_minimum",
            type=click.FloatRange(min=0, max=100),
            default=40.0,
            show_default=True,
            metavar="PERCENT",
            help="Legacy TBLASTN protein identity setting.",
        ),
        click.option(
            "-l",
            "--link",
            type=click.Choice(("Y", "N"), case_sensitive=False),
            default="Y",
            show_default=True,
            metavar="Y|N",
            help="Link rps12 exons.",
        ),
        click.option(
            "-d",
            "--redundancy",
            type=click.Choice(("Y", "N"), case_sensitive=False),
            default="N",
            show_default=True,
            metavar="Y|N",
            help="Retain redundant or pseudogene CDS candidates.",
        ),
        click.option(
            "-q",
            "--qcoverage",
            default="0.5,2.0",
            show_default=True,
            metavar="MIN,MAX",
            help="Query-coverage warning and filtering range.",
        ),
        click.option(
            "-o",
            "--out",
            "output_dir",
            type=click.Path(path_type=Path),
            default=Path("gb"),
            show_default=True,
            metavar="DIR",
            help="Output directory.",
        ),
        click.option(
            "-j",
            "--threads",
            type=click.IntRange(min=1),
            default=1,
            show_default=True,
            metavar="N",
            help="Concurrent target annotations; capped to available processors.",
        ),
        click.option(
            "-f",
            "--form",
            "topology",
            type=click.Choice(("circular", "linear"), case_sensitive=False),
            default="circular",
            show_default=True,
            help="Target genome topology.",
        ),
        click.option(
            "-w",
            "--warning",
            "warning_prefix",
            default="warning",
            show_default=True,
            metavar="PREFIX",
            help="Warning-log name prefix.",
        ),
        click.option(
            "--blast-dir",
            type=click.Path(path_type=Path, file_okay=False, dir_okay=True),
            default=None,
            metavar="DIR",
            help="BLAST+ directory; otherwise discover executables from PATH.",
        ),
        click.option(
            "--preflight",
            is_flag=True,
            help="Validate inputs and show planned query groups without running BLAST.",
        ),
    )

    def decorate(command: Callable[..., Any]) -> Callable[..., Any]:
        for option in reversed(options):
            command = option(command)
        return command

    return decorate


def _console(*, stderr: bool = False) -> Console:
    return Console(stderr=stderr)


def _configuration(options: dict[str, Any]) -> AnnotationConfig:
    reference_dir = options["reference"]
    target_dir = options["target"]
    missing = []
    if reference_dir is None:
        missing.append("-r / --reference")
    if target_dir is None:
        missing.append("-t / --target")
    if missing:
        raise click.UsageError(f"Missing required option(s): {', '.join(missing)}")
    alias = str(reference_dir).casefold()
    if alias in REFERENCE_ALIASES:
        reference_dir = _bundled_reference_directory(REFERENCE_ALIASES[alias])
    return AnnotationConfig(
        reference_dir=reference_dir,
        target_dir=target_dir,
        output_dir=options["output_dir"],
        blast_dir=options["blast_dir"],
        inverted_repeat_minimum=options["inverted_repeat_minimum"],
        protein_identity_minimum=options["protein_identity_minimum"],
        link_rps12=options["link"].upper() == "Y",
        retain_redundant_cds=options["redundancy"].upper() == "Y",
        qcoverage=CoverageRange.parse(options["qcoverage"]),
        topology=options["topology"].lower(),
        warning_prefix=options["warning_prefix"],
        threads=options["threads"],
    )


def _show_preflight(report: Any) -> None:
    console = _console()
    summary = Table(title="PGA2 Preflight", show_header=False, box=None, padding=(0, 1))
    summary.add_column(style="bold cyan")
    summary.add_column(justify="right")
    summary.add_row("Reference features", str(report.reference_feature_count))
    summary.add_row("Target records", str(report.target_count))
    console.print(summary)

    groups = Table(title="Query Groups")
    groups.add_column("Group", style="bold cyan")
    groups.add_column("Queries", justify="right")
    for name, count in report.query_group_counts.items():
        groups.add_row(name, str(count))
    console.print(groups)


def _show_results(config: AnnotationConfig, count: int) -> None:
    message = Text.assemble(
        ("Annotated target records: ", "bold"),
        str(count),
        "\n",
        ("Output directory: ", "bold"),
        str(config.output_dir),
    )
    _console().print(Panel(message, title="PGA2 Complete", border_style="green"))


def _run_annotation(options: dict[str, Any]) -> None:
    try:
        config = _configuration(options)
        if options["preflight"]:
            _show_preflight(preflight(config))
            return
        plan = execution_plan(config)
        if plan.target_workers_were_limited:
            _console().print(
                "[dim]INFO:[/] "
                f"--threads reduced from {plan.requested_target_workers} to "
                f"{plan.target_workers} for {plan.logical_processors} logical processors."
            )
        if (
            config.output_dir.exists()
            and config.output_dir.is_dir()
            and not config.output_dir.is_symlink()
        ):
            _console().print(
                f"[bold yellow]Warning:[/] existing output directory will be replaced: {config.output_dir}"
            )
        with _console().status("Running PGA2 annotation...", spinner="dots"):
            results = annotate(config)
    except (ConfigurationError, ValueError, RuntimeError) as error:
        raise click.ClickException(str(error)) from error
    _show_results(config, len(results))


def _option_text(option: str) -> Text:
    """Style an option's flags separately from its value placeholder."""
    match = re.fullmatch(
        r"(?P<flags>.*?)(?P<argument> (?:\[[^]]+]|[A-Z][A-Z,|]*))?", option
    )
    if match is None:  # Defensive: Click currently always produces this shape.
        return Text(option, style="bold cyan")
    text = Text(match.group("flags"), style="bold cyan")
    if argument := match.group("argument"):
        text.append(argument, style="bold dark_orange")
    return text


class RichCommand(click.Command):
    """Render a compact, terminal-safe Rich help screen."""

    def format_help(
        self, context: click.Context, formatter: click.HelpFormatter
    ) -> None:
        buffer = StringIO()
        console = Console(
            file=buffer,
            color_system="standard",
            force_terminal=True,
            width=min(context.terminal_width or 100, 100),
        )
        console.print("[bold cyan]PGA2[/]  Reference-based plastid genome annotation")
        console.print("Usage: [bold]pga2 [OPTIONS] [ARGS]...[/]")

        groups = (
            ("Required input", ("reference", "target")),
            (
                "Annotation settings",
                (
                    "inverted_repeat_minimum",
                    "protein_identity_minimum",
                    "link",
                    "redundancy",
                    "qcoverage",
                    "output_dir",
                    "threads",
                    "topology",
                    "warning_prefix",
                ),
            ),
            ("BLAST", ("blast_dir",)),
            ("Other", ("preflight", "version", "help")),
        )
        records = {}
        for parameter in self.get_params(context):
            record = parameter.get_help_record(context)
            if record is not None and parameter.name in {"reference", "target"}:
                option, description = record
                record = option, f"{description}  [required]"
            records[parameter.name] = record
        for title, names in groups:
            rows = [records[name] for name in names if records.get(name) is not None]
            if not rows:
                continue
            console.print()
            console.print(f"[bold green]{title}[/]")
            table = Table(
                box=None,
                show_header=False,
                pad_edge=False,
                padding=(0, 2),
            )
            table.add_column(no_wrap=True, style="bold cyan")
            table.add_column(ratio=1)
            for option, description in rows:
                # Click help records contain bracketed defaults such as
                # ``[default: 1000]``; escape them before Rich parses markup.
                table.add_row(_option_text(option), escape(description))
            console.print(table)
        formatter.write(buffer.getvalue())


@click.command(
    cls=RichCommand, context_settings={"help_option_names": ["-h", "--help"]}
)
@click.version_option(VERSION, "-v", "--version", prog_name="pga2")
@_annotation_options()
def cli(**options: Any) -> None:
    """Reference-based plastid genome annotation."""
    _run_annotation(options)


def main(argv: Sequence[str] | None = None) -> int:
    """Run the Click application and retain an integer-returning Python API."""
    arguments = list(sys.argv[1:] if argv is None else argv)
    # Preserve the previously documented subcommand spelling without exposing
    # a redundant one-command group in the public interface.
    if arguments[:1] == ["annotate"]:
        arguments = arguments[1:]
    try:
        cli.main(args=arguments, prog_name="pga2", standalone_mode=False)
    except click.ClickException as error:
        _console(stderr=True).print(f"[bold red]Error:[/] {error.format_message()}")
        return error.exit_code
    except click.Abort:
        _console(stderr=True).print("[bold yellow]Aborted.[/]")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
