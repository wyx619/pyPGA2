from parity_runner import ParityOptions, default_matrix, interaction_matrix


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
