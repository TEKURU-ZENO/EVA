"""The pinned BioUML equations, and the notation they are written in."""

from __future__ import annotations

import math

import pytest

from backend.simulation.standards import biouml_reference as reference


def test_the_manifest_records_the_commit_it_was_built_from() -> None:
    manifest = reference.load_manifest()
    assert manifest["commit"] == reference.PINNED_COMMIT
    assert len(manifest["commit"]) == 40


def test_every_diagram_carries_a_checksum() -> None:
    checksums = reference.load_manifest()["diagram_checksums"]
    assert len(checksums) == 22
    assert all(len(digest) == 64 for digest in checksums.values())


def test_the_equation_table_is_addressed_by_module_and_variable() -> None:
    equation = reference.equation("Sodium", "psi_al")
    assert equation.kind == "scalar"
    assert equation.formula == "0.17 + 0.94/(1 + exp((0.48 - 1.2*log(C_al))/0.88))"
    assert equation.source_file == "Sodium"


def test_a_rate_rule_is_marked_as_one() -> None:
    # BioUML leaves `type` unset on a rate rule, so the absence of a type is
    # itself the statement that the formula is a derivative.
    assert reference.equation("Aldosterone", "N_al").kind == "rate"


def test_an_unknown_equation_is_an_error_not_a_default() -> None:
    with pytest.raises(KeyError, match=r"Sodium\.not_a_variable"):
        reference.equation("Sodium", "not_a_variable")


def test_log_is_base_ten() -> None:
    # The whole of WP-06 turns on this. Read as a natural logarithm, the
    # restored `psi_al` misses the constant the SBML export froze it at by
    # 8.7e-02; read as base ten it hits it exactly.
    assert reference.evaluate("log(100)", {}) == pytest.approx(2.0)


def test_ln_is_natural() -> None:
    assert reference.evaluate("ln(2)", {}) == pytest.approx(math.log(2.0))


def test_caret_is_exponentiation_not_exclusive_or() -> None:
    assert reference.evaluate("2^(C_K - 4.5)", {"C_K": 5.5}) == pytest.approx(2.0)


def test_min_and_max_are_available() -> None:
    assert reference.evaluate("min(1, x)", {"x": 2.0}) == pytest.approx(1.0)
    assert reference.evaluate("max(0, x)", {"x": -3.0}) == pytest.approx(0.0)


def test_piecewise_takes_the_first_true_branch() -> None:
    formula = "piecewise( x <= 1 => 10; (x > 1) && (x <= 2) => 20; 30 )"
    assert reference.evaluate(formula, {"x": 0.5}) == pytest.approx(10.0)
    assert reference.evaluate(formula, {"x": 1.5}) == pytest.approx(20.0)
    assert reference.evaluate(formula, {"x": 9.0}) == pytest.approx(30.0)


def test_a_name_the_caller_did_not_supply_is_an_error() -> None:
    # Silently treating an absent input as zero would make a restored equation
    # agree with nothing in particular.
    with pytest.raises(KeyError, match="AT1_ANGII"):
        reference.evaluate("log(AT1_ANGII)", {})


def test_the_reference_steady_state_comes_from_the_committed_sbml() -> None:
    state = reference.reference_steady_state()
    assert state["Aldosterone__C_al"] == pytest.approx(108.20909422518257)
    assert state["Sodium__psi_al"] == pytest.approx(1.0186164219491702)


def test_every_frozen_variable_either_has_an_equation_or_is_a_constant() -> None:
    # The ledger has forty-one entries. Twenty-eight are equations this
    # reference restores; the other thirteen are genuine model parameters
    # (haematocrit, a maximum stroke volume, an oxygen consumption rate) and
    # are frozen because they are constants, not because anything was lost.
    restored, constant = reference.frozen_variable_split()
    assert len(restored) == 28
    assert len(constant) == 13
    assert "Sodium__eta_pt_sodreab" in restored
    assert "Systemic_arteries__Hct" in constant


def test_a_name_inside_a_string_literal_is_not_a_free_name() -> None:
    # A piecewise with no default translates to `float('nan')`. Scanning the
    # translated text for identifiers found `nan` in it and reported it as an
    # input the caller had to supply, which no caller can.
    formula = reference.equation("Diuresis", "mu_adh").formula
    assert "nan" not in reference.free_names(formula)
    assert reference.free_names(formula) == frozenset({"C_adh"})
