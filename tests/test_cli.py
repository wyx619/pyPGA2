from pathlib import Path

from click.testing import CliRunner
from conftest import require_local_fixture

from cli import cli, main

PROJECT_DIR = Path(__file__).resolve().parents[1]


def test_missing_required_inputs_are_reported_together(capsys) -> None:
    assert main([]) == 2

    error = capsys.readouterr().err
    assert "-r / --reference" in error
    assert "-t / --target" in error


def test_missing_target_is_reported_when_reference_is_supplied(capsys) -> None:
    assert main(["-r", "reference"]) == 2

    assert "-t / --target" in capsys.readouterr().err


def test_preflight_accepts_annotate_subcommand_and_legacy_options(capsys) -> None:
    require_local_fixture("angiosperms", "reference")
    result = main(
        [
            "annotate",
            "-r",
            str(PROJECT_DIR / "validation" / "angiosperms" / "reference"),
            "-t",
            str(PROJECT_DIR / "validation" / "angiosperms" / "target"),
            "--blast-dir",
            str(PROJECT_DIR / "validation" / "blast"),
            "--preflight",
        ]
    )

    assert result == 0
    output = capsys.readouterr().out
    assert "PGA2 Preflight" in output
    assert "Reference features" in output
    assert "302" in output


def test_preflight_accepts_legacy_no_subcommand(capsys) -> None:
    require_local_fixture("angiosperms", "reference")
    result = main(
        [
            "-r",
            str(PROJECT_DIR / "validation" / "angiosperms" / "reference"),
            "-t",
            str(PROJECT_DIR / "validation" / "angiosperms" / "target"),
            "--blast-dir",
            str(PROJECT_DIR / "validation" / "blast"),
            "--preflight",
        ]
    )

    assert result == 0
    output = capsys.readouterr().out
    assert "Target records" in output
    assert "1" in output


def test_click_help_uses_a_single_command_surface_and_short_version_option() -> None:
    runner = CliRunner()

    help_result = runner.invoke(cli, ["--help"])
    version_result = runner.invoke(cli, ["-v"])

    assert help_result.exit_code == 0
    assert "Usage: pga2 [OPTIONS] [ARGS]..." in help_result.output
    assert "Commands:" not in help_result.output
    assert "--makeblastdb" not in help_result.output
    assert "--overwrite" not in help_result.output
    assert version_result.exit_code == 0
    assert "pga2, version 2.0.0" in version_result.output
