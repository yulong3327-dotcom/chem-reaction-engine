import json
from math import isclose

import pytest

from chemengine import ReactionEngine
from webapp.api import browser_request, predict_products


def test_ammonia_and_hydrogen_chloride_follow_the_selected_medium():
    engine = ReactionEngine()
    aqueous = engine.predict("NH3", "HCl").branches[0].final_equation
    assert aqueous.ionic_text == "NH3 + H+ = NH4+"
    assert not aqueous.non_aqueous
    assert all("白烟" not in note for note in aqueous.notes)

    materials = [{"formula": "NH3"}, {"formula": "HCl"}]
    prediction = predict_products({"materials": materials, "medium": "水溶液"})
    assert prediction["branches"][0]["steps"][0]["ionic"] == aqueous.ionic_text

    dry = engine.predict("NH3", "HCl", medium="干燥").branches[0].final_equation
    assert dry.product_dict() == {"NH4Cl": 1}
    assert dry.non_aqueous and dry.ionic_text is None
    assert any("白烟" in note for note in dry.notes)


@pytest.mark.parametrize(("condition", "label"), [
    ({"temperature": "加热"}, "Δ"),
    ({"condition": "光照"}, "光照"),
])
def test_hypochlorous_acid_decomposition_conditions(condition, label):
    payload = {"materials": [{"formula": "HClO"}], **condition}
    result = predict_products(payload)
    step = result["branches"][0]["steps"][0]
    assert step["text"] == f"2HClO ={label}= 2HCl + O2↑"
    inferred = predict_products({"materials": payload["materials"]})
    assert inferred["can_react"]
    assert inferred["branches"][0]["assumed"]


@pytest.mark.parametrize("metal", ["Mg", "Zn"])
def test_browser_api_accepts_very_dilute_nitric_acid(metal):
    payload = {"materials": [
        {"formula": metal},
        {"formula": "HNO3", "concentration": "极稀"},
    ]}
    result = json.loads(browser_request("predict_products", json.dumps(payload)))
    products = result["branches"][0]["steps"][0]["products"]
    assert any(product["formula"] == "NH4NO3" for product in products)
    assert "NH4+" in result["branches"][0]["steps"][0]["ionic"]


def test_sodium_acetate_hydrolysis_follows_the_acid_equilibrium():
    engine = ReactionEngine()
    result = engine.simulate_aqueous({
        "solutions": [{
            "volume_mL": 100,
            "solutes": [{"formula": "CH3COONa", "concentration_mol_L": 0.01}],
        }],
    })
    assert result.status == "solved"
    assert result.net_ionic_equation == "CH3COO^-(aq) + H2O(l) -> CH3COOH(aq) + OH^-(aq)"
    assert isclose(result.observables["pH"], 8.38, abs_tol=0.01)
    species = result.final_species_mol
    assert isclose(species["CH3COO^-(aq)"] + species["CH3COOH(aq)"], 0.001, rel_tol=1e-10)
    ka = species["H^+(aq)"] * species["CH3COO^-(aq)"] / (species["CH3COOH(aq)"] * result.volume_l)
    assert isclose(ka, 10 ** -4.76, rel_tol=0.01)
