import os
from pathlib import Path

import pytest
from parity_runner import ParityOptions, default_matrix, interaction_matrix, run_parity

PROJECT_DIR = Path(__file__).resolve().parents[1]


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


@pytest.mark.skipif(
    os.environ.get("PGA2_RUN_PERL_PARITY") != "1",
    reason="set PGA2_RUN_PERL_PARITY=1 to run the local Perl oracle",
)
def test_rosa_default_perl_python_parity() -> None:
    report = run_parity(
        PROJECT_DIR / "validation" / "angiosperms" / "reference",
        PROJECT_DIR / "validation" / "angiosperms" / "target",
    )

    assert report.passed, (*report.feature_differences.values(), report.warning_differences)


@pytest.mark.skipif(
    os.environ.get("PGA2_RUN_PERL_PARITY") != "1",
    reason="set PGA2_RUN_PERL_PARITY=1 to run the local Perl oracle",
)
@pytest.mark.parametrize("case", ("below_0_5", "at_0_5", "at_2_0", "above_2_0"))
def test_qcoverage_boundary_perl_python_parity(case: str) -> None:
    fixture = PROJECT_DIR / "validation" / "edge_cases" / "qcoverage" / case
    report = run_parity(fixture / "reference", fixture / "target")

    assert report.passed, (*report.feature_differences.values(), report.warning_differences)


@pytest.mark.skipif(
    os.environ.get("PGA2_RUN_PERL_PARITY") != "1",
    reason="set PGA2_RUN_PERL_PARITY=1 to run the local Perl oracle",
)
def test_reverse_cds_boundary_perl_python_parity() -> None:
    fixture = PROJECT_DIR / "validation" / "edge_cases" / "reverse_cds"
    report = run_parity(fixture / "reference", fixture / "target")

    assert report.passed, (*report.feature_differences.values(), report.warning_differences)


@pytest.mark.skipif(
    os.environ.get("PGA2_RUN_PERL_PARITY") != "1",
    reason="set PGA2_RUN_PERL_PARITY=1 to run the local Perl oracle",
)
def test_short_missing_exon_perl_python_parity() -> None:
    fixture = PROJECT_DIR / "validation" / "edge_cases" / "short_missing_exon"
    report = run_parity(fixture / "reference", fixture / "target")

    assert report.passed, (*report.feature_differences.values(), report.warning_differences)


@pytest.mark.skipif(
    os.environ.get("PGA2_RUN_PERL_PARITY") != "1",
    reason="set PGA2_RUN_PERL_PARITY=1 to run the local Perl oracle",
)
def test_origin_rna_perl_python_parity() -> None:
    fixture = PROJECT_DIR / "validation" / "edge_cases" / "origin_rna"
    report = run_parity(fixture / "reference", fixture / "target")

    assert report.passed, (*report.feature_differences.values(), report.warning_differences)


@pytest.mark.skipif(
    os.environ.get("PGA2_RUN_PERL_PARITY") != "1",
    reason="set PGA2_RUN_PERL_PARITY=1 to run the local Perl oracle",
)
def test_trans_spliced_rps12_perl_python_parity() -> None:
    fixture = PROJECT_DIR / "validation" / "edge_cases" / "trans_spliced_rps12"
    report = run_parity(fixture / "reference", fixture / "target")

    assert report.passed, (*report.feature_differences.values(), report.warning_differences)



