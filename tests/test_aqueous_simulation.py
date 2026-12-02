import json
from math import isclose

from chemengine import ReactionEngine, __version__
from webapp.api import browser_request


def bottle(volume, formula=None, concentration=0):
    return {"volume_mL": volume, "solutes": [] if formula is None else [
        {"formula": formula, "concentration_mol_L": concentration}
    ]}


def test_silver_chloride_switches_on_dilution_and_conserves_silver():
    engine = ReactionEngine()
    stocks = [bottle(50, "AgNO3", 4e-5), bottle(50, "NaCl", 4e-5)]
    concentrated = engine.simulate_aqueous({"solutions": stocks})
    dilute = engine.simulate_aqueous({"solutions": [*stocks, bottle(100)]})

    assert concentrated.reaction_occurs is True
    assert dilute.reaction_occurs is False
    assert dilute.observables["precipitate_amount_mol"] == 0
    assert dilute.volume_l == 0.2
    phases = concentrated.final_species_mol
    assert isclose(phases["Ag^+(aq)"] + phases["AgCl(s)"], 2e-6, rel_tol=1e-10)
    assert isclose(phases["Ag^+(aq)"] * phases["Cl^-(aq)"] / concentrated.volume_l**2,
                   1.77e-10, rel_tol=1e-8)


def test_aqueous_api_reports_limiting_reagent_and_version():
    stocks = [bottle(50, "HCl", 0.02), bottle(50, "NaOH", 0.01)]
    result = json.loads(browser_request("simulate_aqueous", json.dumps({"solutions": stocks})))
    assert result["status"] == "solved"
    assert result["engine_version"] == __version__
    assert result["reaction_occurs"] is True
    assert isclose(result["observables"]["pH"], 2.30103, abs_tol=1e-6)
    assert isclose(result["final_species_mol"]["H^+(aq)"], 0.0005, rel_tol=1e-8)


def test_unsupported_conditions_do_not_assert_no_reaction():
    result = ReactionEngine().simulate_aqueous({
        "solutions": [bottle(50, "NaCl", 0.1)], "environment": {"temperature_C": 60},
    })
    assert result.status == "unsupported"
    assert result.reaction_occurs is None
    assert result.observables == {}


def test_binary_and_many_preserve_the_same_ratio():
    engine = ReactionEngine()
    binary = engine.predict("H3PO4", "NaOH", ratio="1:1")
    multi = engine.predict_many(["H3PO4", "NaOH"], ratio="1:1")
    assert multi == binary
    assert "H2PO4-" in multi.branches[0].final_equation.ionic_text
