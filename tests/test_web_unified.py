import json
from threading import Thread
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import pytest

from chemengine import __version__
from webapp.api import browser_request, predict_products
from webapp.server import Handler, ThreadingHTTPServer


def test_unified_browser_predicts_one_material_with_conditions():
    payload = {"materials": [{"formula": " H₂O "}], "condition": "通电"}
    result = json.loads(browser_request("predict_products", json.dumps(payload)))
    assert result["engine_version"] == __version__
    assert result["mode"] == "qualitative"
    assert result["can_react"] is True
    assert result["branches"][0]["steps"][0]["products"] == [
        {"coefficient": 2, "formula": "H2"}, {"coefficient": 1, "formula": "O2"},
    ]


def test_unified_binary_forwards_the_molar_ratio():
    result = predict_products({
        "materials": [{"formula": "H3PO4"}, {"formula": "NaOH"}], "ratio": "1:1",
    })
    assert result["can_react"] is True
    assert "H2PO4-" in result["branches"][0]["steps"][0]["ionic"]


def test_unified_list_accepts_four_materials():
    result = predict_products({
        "materials": [{"formula": f} for f in ("KOH", "HBr", "NaNO3", "NaCl")],
    })
    branch = result["branches"][0]
    final = branch["overall"] or branch["steps"][-1]
    assert {product["formula"] for product in final["products"]} == {"KBr", "H2O"}
    assert "NaNO3" in branch["description"]


def test_unified_multi_ratio_follows_material_order_and_reaction_coefficients():
    materials = [{"formula": "NaCl"}, {"formula": "AgNO3"}, {"formula": "KNO3"}]
    outcome = predict_products({"materials": materials, "ratio": "5:2:3"})
    assert outcome["can_react"]
    assert outcome["branches"][0]["stoichiometry"]["limiting"] == ["AgNO3"]
    assert "3 个正整数" in predict_products({"materials": materials, "ratio": "5:2"})["error"]


def test_unified_aqueous_uses_water_volume_to_cross_the_precipitation_threshold():
    materials = [
        {"formula": formula, "phase": "solution", "volume_mL": 50, "concentration_mol_L": 4e-5}
        for formula in ("AgNO₃", "NaCl")
    ]
    concentrated = predict_products({"materials": materials})
    diluted = predict_products({
        "materials": [*materials, {"phase": "water", "volume_mL": 100}], "mode": "aqueous",
    })
    assert concentrated["mode"] == diluted["mode"] == "aqueous"
    assert concentrated["status"] == diluted["status"] == "solved"
    assert concentrated["reaction_occurs"] is True
    assert "AgCl(s)" in concentrated["species"]
    assert diluted["reaction_occurs"] is False
    assert diluted["volume_l"] == 0.2


def test_unified_aqueous_loads_solids_and_keeps_unsupported_status():
    materials = [
        {"formula": "AgCl", "phase": "solid", "amount_mmol": 1},
        {"formula": "Na2S2O3", "phase": "solution", "volume_mL": 50, "concentration_mol_L": 0.1},
    ]
    result = predict_products({"materials": materials})
    assert result["status"] == "solved"
    assert result["reaction_occurs"] is True
    outside_range = predict_products({"materials": materials, "environment": {"temperature_C": 60}})
    assert outside_range["status"] == "unsupported"
    assert outside_range["reaction_occurs"] is None


def test_unified_http_distinguishes_valid_queries_and_invalid_inputs():
    with ThreadingHTTPServer(("127.0.0.1", 0), Handler) as server:
        worker = Thread(target=server.serve_forever, daemon=True)
        worker.start()
        url = f"http://127.0.0.1:{server.server_port}/api/predict_products"
        try:
            with urlopen(Request(url, data=b'{"materials":[{"formula":"H2O"}]}'), timeout=5) as response:
                result = json.load(response)
                assert result["engine_version"] == __version__
                assert result["can_react"] is False
            with pytest.raises(HTTPError) as error:
                urlopen(Request(url, data=b'{"materials":[{"formula":"Na?"}]}'), timeout=5)
            assert error.value.code == 400
            with error.value as response:
                assert "error" in json.load(response)
        finally:
            server.shutdown()
            worker.join()
