import runpy
from pathlib import Path

import pytest

from chemengine import Equation, ReactionBranch, ReactionResult


EVALUATOR = Path(__file__).resolve().parents[1] / "评估" / "竞品覆盖测试" / "eval_nb.py"


@pytest.fixture
def evaluate_nb():
    return runpy.run_path(str(EVALUATOR))["evaluate"]


def rule(equation: str, *, restrictions: str | None = None, flag: str | None = None):
    row = [None] * 19
    row[0], row[3], row[13], row[16] = "test-rule", equation, restrictions, flag
    return row


def test_checks_later_candidate_and_every_equation(evaluate_nb, monkeypatch):
    balanced = Equation(reactants=[(2, "H2"), (1, "O2")], products=[(2, "H2O")])
    bad_step = Equation(reactants=[(1, "H2")], products=[(1, "H2O")])
    bad_overall = Equation(reactants=[(1, "O2")], products=[(1, "H2O")])
    calls = []

    def candidate(reactants, conditions):
        calls.append(conditions)
        if len(calls) == 1:
            return ReactionResult(True, branches=[ReactionBranch(steps=[balanced])])
        if len(calls) == 2:
            return ReactionResult(True, branches=[
                ReactionBranch(steps=[balanced]),
                ReactionBranch(steps=[bad_step], overall=bad_overall),
            ])
        return ReactionResult(False)

    monkeypatch.setitem(evaluate_nb.__globals__, "run_variant", candidate)
    scored = evaluate_nb(rule("2H₂(g) + O₂(g) → 2H₂O(l)"))
    assert scored["status"] == "INVALID"
    audit = scored["audit"]
    assert len(calls) > 2
    assert audit["calls"] == audit["results_checked"] == len(calls)
    assert audit["reactive_results"] == 2
    assert audit["equations_checked"] == 4
    assert len(audit["invalid_candidates"]) == 1
    problems = audit["invalid_candidates"][0]["errors"]
    assert any("分支2步骤1" in msg for msg in problems)
    assert any("分支2总式" in msg for msg in problems)


def test_checks_a_result_even_if_no_candidate_matches(evaluate_nb, monkeypatch):
    unbalanced = Equation(reactants=[(1, "H2"), (1, "O2")], products=[(1, "H2O2"), (1, "H2")])

    def candidate(reactants, conditions):
        return ReactionResult(True, branches=[ReactionBranch(steps=[unbalanced])])

    monkeypatch.setitem(evaluate_nb.__globals__, "run_variant", candidate)
    scored = evaluate_nb(rule("2H₂O₂(l) → 2H₂O(l) + O₂(g)"))
    assert scored["status"] == "INVALID"
    audit = scored["audit"]
    assert len(audit["invalid_candidates"]) == audit["results_checked"] == audit["calls"]


def test_uses_source_proton_ratio_and_preserves_species_difference(evaluate_nb):
    checked = evaluate_nb(rule("H⁺ + SiO₃²⁻ → HSiO₃⁻", flag="Available=0"))
    assert checked["mapped_conditions"] == {"ratio": "1:1", "medium": "水溶液"}
    assert checked["status"] == "WRONG"
    assert "SILICATE_SPECIES_CONVENTION" in checked["reference_annotations"]
    assert "H2SiO3" in checked["detail"]
    assert checked["audit"]["exceptions"] == []


def test_gaseous_ammonia_reacting_with_hydrogen_ions_is_aqueous(evaluate_nb):
    checked = evaluate_nb(rule("H⁺ + NH₃(g) → NH₄⁺"))
    assert checked["mapped_conditions"]["medium"] == "水溶液"
    assert checked["status"] in {"EXACT", "PASS"}
    assert "NH4+" in checked["detail"]


@pytest.mark.parametrize("metal", ["Mg", "Zn"])
def test_extreme_dilution_range_selects_the_existing_dilution_branch(evaluate_nb, metal):
    checked = evaluate_nb(rule(
        f"4{metal}(s) + 10HNO₃(l) → 4{metal}(NO₃)₂(l) + NH₄NO₃(l) + 3H₂O(l)",
        restrictions="HNO3_0~2",
    ))
    assert checked["mapped_conditions"]["concentration"] == {"HNO3": "极稀"}
    assert checked["status"] == "EXACT"


@pytest.mark.parametrize(("reactants", "group"), [
    (["NaHCO3", "HCl"], "双反应物"),
    (["Cu2(OH)2CO3", "HCl"], "双反应物"),
    (["Fe(SCN)3", "KCN"], "双反应物"),
    (["Al4C3", "H2O"], "双反应物"),
    (["CaC2", "H2O"], "双反应物"),
    (["CaCO3", "CH3COOH"], "醋酸/草酸及其盐"),
    (["(CH3COO)2Cu", "NaOH"], "醋酸/草酸及其盐"),
    (["Na2C2O4", "CaCl2"], "醋酸/草酸及其盐"),
    (["CH3COOH", "C2H5OH"], "有机"),
    (["CCl4", "NaOH"], "有机"),
])
def test_carbon_group_reflects_chemical_family(evaluate_nb, reactants, group):
    classify = evaluate_nb.__globals__["classify_group"]
    assert classify({"reactants": reactants}) == group
