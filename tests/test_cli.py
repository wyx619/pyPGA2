from pathlib import Path

from click.testing import CliRunner

import cli as cli_module
from cli import _configuration, cli, main
from pipeline import ExecutionPlan

PROJECT_DIR = Path(__file__).resolve().parents[1]


def _target_directory(tmp_path: Path) -> Path:
    target = tmp_path / "target"
    target.mkdir()
    (target / "sample.fasta").write_text(">sample\nACTG\n", encoding="ascii")
    return target


def _blast_directory(tmp_path: Path) -> Path:
    blast = tmp_path / "blast"
    blast.mkdir()
    for name in ("makeblastdb.exe", "blastn.exe", "tblastn.exe"):
        (blast / name).write_text("test", encoding="ascii")
    return blast


def test_missing_required_inputs_are_reported_together(capsys) -> None:
    assert main([]) == 2

    error = capsys.readouterr().err
    assert "-r / --reference" in error
    assert "-t / --target" in error


def test_missing_target_is_reported_when_reference_is_supplied(capsys) -> None:
    assert main(["-r", "reference"]) == 2

    assert "-t / --target" in capsys.readouterr().err


def test_preflight_accepts_annotate_subcommand_and_legacy_options(
    capsys, tmp_path: Path
) -> None:
    result = main(
        [
            "annotate",
            "-r",
            "ang",
            "-t",
            str(_target_directory(tmp_path)),
            "--blast-dir",
            str(_blast_directory(tmp_path)),
            "--preflight",
        ]
    )

    assert result == 0
    output = capsys.readouterr().out
    assert "PGA2 Preflight" in output
    assert "Reference features" in output
    assert "302" in output


def test_preflight_accepts_legacy_no_subcommand(capsys, tmp_path: Path) -> None:
    result = main(
        [
            "-r",
            "ang",
            "-t",
            str(_target_directory(tmp_path)),
            "--blast-dir",
            str(_blast_directory(tmp_path)),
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
    assert "-j, --threads N" in help_result.output
    assert version_result.exit_code == 0
    assert "pga2, version 2.1.0" in version_result.output


def test_reference_aliases_resolve_to_bundled_reference_directories() -> None:
    base = {
        "reference": "ang",
        "target": Path("target"),
        "output_dir": Path("out"),
        "blast_dir": None,
        "inverted_repeat_minimum": 1000,
        "protein_identity_minimum": 40.0,
        "link": "Y",
        "redundancy": "N",
        "qcoverage": "0.5,2.0",
        "topology": "circular",
        "warning_prefix": "warning",
        "threads": 1,
        "preflight": False,
    }

    ang = _configuration(base)
    base["reference"] = "gym"
    gym = _configuration(base)

    assert ang.reference_dir == PROJECT_DIR / "src" / "reference" / "angiosperms"
    assert ang.threads == 1
    assert gym.reference_dir == PROJECT_DIR / "src" / "reference" / "gymnosperms"


def test_installed_reference_aliases_fall_back_to_runtime_data(
    tmp_path: Path, monkeypatch
) -> None:
    reference = tmp_path / "reference" / "angiosperms"
    reference.mkdir(parents=True)
    monkeypatch.setattr(
        cli_module, "__file__", str(tmp_path / "site-packages" / "cli.py")
    )
    monkeypatch.setattr(cli_module.sys, "prefix", str(tmp_path))

    assert cli_module._bundled_reference_directory("angiosperms") == reference


def test_thread_limit_is_reported_as_info_without_rejecting_the_run(
    monkeypatch,
) -> None:
    runner = CliRunner()
    monkeypatch.setattr(
        cli_module,
        "execution_plan",
        lambda config: ExecutionPlan(
            logical_processors=12,
            requested_target_workers=config.threads,
            target_workers=3,
            blast_workers_per_target=4,
        ),
    )
    monkeypatch.setattr(cli_module, "annotate", lambda config: [])

    result = runner.invoke(cli, ["-r", "reference", "-t", "target", "-j", "5"])

    assert result.exit_code == 0
    assert "INFO:" in result.output
    assert "reduced from 5 to 3" in result.output
