from pathlib import Path

from parity_runner import (
    ParityOptions,
    _warning_differences,
    default_matrix,
    interaction_matrix,
)


def test_default_matrix_varies_each_legacy_switch_once() -> None:
    cases = default_matrix()

    assert cases[0] == ParityOptions()
    assert len(cases) == 7
    assert {case.link_rps12 for case in cases} == {True, False}
    assert {case.retain_redundant_cds for case in cases} == {True, False}
    assert {case.qcoverage for case in cases} == {"0.5,2.0", "0.25,1.5"}
    assert {case.protein_identity_minimum for case in cases} == {40, 80}
    assert {case.inverted_repeat_minimum for case in cases} == {500, 1000}
    assert {case.topology for case in cases} == {"circular", "linear"}


def test_interaction_matrix_contains_distinct_targeted_combinations() -> None:
    cases = interaction_matrix()

    assert len(cases) == 6
    assert len(set(cases)) == len(cases)
    assert all(case != ParityOptions() for case in cases)
    assert any(case.link_rps12 is False and case.retain_redundant_cds for case in cases)
    assert any(case.topology == "linear" for case in cases)


def test_warning_comparison_ignores_only_missing_gene_order(tmp_path: Path) -> None:
    perl = tmp_path / "perl"
    python = tmp_path / "python"
    perl.mkdir()
    python.mkdir()
    header = (
        "All gene names from the reference plastome(s) that were not annotated "
        "in the target plastome:\n"
    )
    expected = (
        f"first\nWarning: A\nWarning: B\n{header}psbM\tpetL\t\n\n"
        f"second\n{header}trnT-GGU\tpetL\t\n\n"
    )
    (perl / "warning.log").write_text(expected, encoding="utf-8")
    reordered = expected.replace("psbM\tpetL", "petL\tpsbM").replace(
        "trnT-GGU\tpetL", "petL\ttrnT-GGU"
    )
    actual = python / "warning.log"
    actual.write_text(reordered, encoding="utf-8")
    assert _warning_differences(perl, python, "warning") == ()

    for changed in (
        reordered.replace("psbM\t", ""),
        reordered.replace("psbM\t", "psbM\tpsbM\t"),
        reordered.replace("Warning: A\nWarning: B", "Warning: B\nWarning: A"),
        reordered.replace("trnT-GGU", "trnT-UGU"),
    ):
        actual.write_text(changed, encoding="utf-8")
        assert _warning_differences(perl, python, "warning")
