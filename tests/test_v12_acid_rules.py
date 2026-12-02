"""Regression coverage for limited acid and the dissolution of basic solids."""
from __future__ import annotations

import pytest

from chemengine import KnowledgeBase, ReactionEngine
from chemengine.validate import result_errors
from webapp.api import predict_products


@pytest.fixture(scope="module")
def engine() -> ReactionEngine:
    return ReactionEngine(KnowledgeBase())


@pytest.mark.parametrize(
    ("salt", "products"),
    [
        ("NaH2PO4", {"H3PO4": 1, "NaCl": 1}),
        ("NaHCO3", {"H2O": 1, "CO2": 1, "NaCl": 1}),
        ("NaHSO3", {"H2O": 1, "SO2": 1, "NaCl": 1}),
        ("NaHS", {"H2S": 1, "NaCl": 1}),
    ],
)
def test_limited_acid_can_make_neutral_products(engine, salt, products):
    result = engine.predict(salt, "HCl", ratio="1:1")
    assert result.can_react
    assert result.branches[0].final_equation.product_dict() == products
    assert not result_errors(result, engine.kb)


@pytest.mark.parametrize("limited", [{"ratio": "1:1"}, {"amounts": {"HCl": "少量"}}])
def test_limited_silicate_acidification_precipitates_silicic_acid(engine, limited):
    result = engine.predict("HCl", "Na2SiO3", **limited)
    equation = result.branches[0].final_equation
    assert equation.reactant_dict() == {"HCl": 2, "Na2SiO3": 1}
    assert equation.product_dict() == {"H2SiO3": 1, "NaCl": 2}
    assert equation.ionic_text == "2H+ + SiO3^2- = H2SiO3↓"
    assert not result_errors(result, engine.kb)


def test_web_predicts_silicic_acid_at_equal_inputs():
    response = predict_products({
        "materials": [{"formula": "HCl"}, {"formula": "Na2SiO3"}],
        "mode": "qualitative",
        "ratio": "1:1",
    })
    assert response["can_react"]
    assert response["branches"][0]["steps"][0]["ionic"] == "2H+ + SiO3^2- = H2SiO3↓"


@pytest.mark.parametrize(("metal", "ion"), [("Cu", "Cu2+"), ("Mg", "Mg2+")])
@pytest.mark.parametrize(
    ("acid", "salt_template", "acid_coefficient"),
    [
        ("HCl", "{}Cl2", 4),
        ("H2SO4", "{}SO4", 2),
        ("HNO3", "{}(NO3)2", 4),
        ("CH3COOH", "(CH3COO)2{}", 4),
    ],
)
def test_acid_dissolves_basic_carbonate(engine, metal, ion, acid, salt_template, acid_coefficient):
    solid = f"{metal}2(OH)2CO3"
    result = engine.predict(solid, acid)
    equation = result.branches[0].final_equation
    assert equation.reactant_dict() == {solid: 1, acid: acid_coefficient}
    assert equation.product_dict() == {salt_template.format(metal): 2, "CO2": 1, "H2O": 3}
    ionic_left, ionic_right = equation.ionic_text.split(" = ")
    assert solid in ionic_left and "CO2↑" in ionic_right and f"2{ion}" in ionic_right
    assert ("4CH3COOH" if acid == "CH3COOH" else "4H+") in ionic_left
    assert not result_errors(result, engine.kb)


@pytest.mark.parametrize(
    ("solid", "products"),
    [
        ("CuO", {"(CH3COO)2Cu": 1, "H2O": 1}),
        ("Cu(OH)2", {"(CH3COO)2Cu": 1, "H2O": 2}),
        ("CaCO3", {"(CH3COO)2Ca": 1, "H2O": 1, "CO2": 1}),
    ],
)
def test_acetic_acid_reacts_with_basic_solids(engine, solid, products):
    result = engine.predict(solid, "CH3COOH")
    assert result.can_react
    assert result.branches[0].final_equation.product_dict() == products
    assert not result_errors(result, engine.kb)


def test_basic_carbonate_stays_intact_without_aqueous_acid(engine):
    assert not engine.predict("Cu2(OH)2CO3", "NaCl").can_react
    assert not engine.predict("Cu2(OH)2CO3", "CH3COOH", medium="干燥").can_react
