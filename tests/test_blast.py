from pathlib import Path

import pytest

import blast
from blast import BlastError, BlastPaths, parse_outfmt6


def test_parse_outfmt6_reads_standard_columns(tmp_path: Path) -> None:
    path = tmp_path / "hits.tsv"
    path.write_text(
        "query subject 99.5 100 0 0 1 100 200 101 1e-20 150\n", encoding="ascii"
    )

    hit = parse_outfmt6(path)[0]

    assert hit.identity == 99.5
    assert hit.subject_interval == (101, 200)
    assert hit.subject_strand == -1
    assert hit.coverage(200) == 0.5


def test_parse_outfmt6_rejects_wrong_column_count(tmp_path: Path) -> None:
    path = tmp_path / "hits.tsv"
    path.write_text("not enough columns\n", encoding="ascii")

    with pytest.raises(BlastError, match="12 columns"):
        parse_outfmt6(path)


def test_blast_paths_reports_missing_programs(tmp_path: Path) -> None:
    with pytest.raises(BlastError, match="Missing BLAST"):
        BlastPaths.from_directory(tmp_path).validate()


def test_blast_paths_resolve_path_tools(tmp_path: Path, monkeypatch) -> None:
    executables = {}
    for name in ("makeblastdb", "blastn", "tblastn"):
        path = tmp_path / f"{name}.custom"
        path.write_text("executable", encoding="ascii")
        executables[name] = path
    monkeypatch.setattr(
        blast.shutil,
        "which",
        lambda candidate: str(executables[candidate.removesuffix(".exe")]),
    )

    paths = BlastPaths.resolve()

    assert paths.makeblastdb == executables["makeblastdb"]
    assert paths.blastn == executables["blastn"]
    assert paths.tblastn == executables["tblastn"]


def test_blast_paths_resolve_extensionless_directory_tools(tmp_path: Path) -> None:
    for name in ("makeblastdb", "blastn", "tblastn"):
        (tmp_path / name).write_text("executable", encoding="ascii")

    paths = BlastPaths.resolve(directory=tmp_path)

    assert paths.directory == tmp_path
