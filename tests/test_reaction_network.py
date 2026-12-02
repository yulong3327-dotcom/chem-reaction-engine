# -*- coding: utf-8 -*-
"""多反应物反应网络（chemengine/network.py）回归测试。

    python -X utf8 tests/test_reaction_network.py
"""
from __future__ import annotations

import sys
from itertools import permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

engine = ReactionEngine()


def _run(reactants):
    r = engine.predict_many(reactants)
    assert r.can_react, (reactants, r.reason)
    assert not result_errors(r, engine.kb), (reactants, result_errors(r, engine.kb))
    br = r.branches[0]
    final = br.overall or br.steps[-1]
    return br, set(final.reactant_dict()), set(final.product_dict())


def _no(reactants):
    r = engine.predict_many(reactants)
    assert not r.can_react, (reactants, [s.text for b in r.branches for s in b.steps])


# ---------------------------------------------------------------- 优先级
def test_neutralisation_before_precipitation() -> None:
    """酸碱中和优先：MgCl2 + NaOH + HCl 先中和，再沉淀 Mg(OH)2。"""
    br, _, prods = _run(["MgCl2", "NaOH", "HCl"])
    assert br.steps[0].tier == "metathesis" and "H2O" in br.steps[0].product_dict()
    assert "Mg(OH)2" in prods
    br, _, prods = _run(["AlCl3", "NaOH", "HCl"])
    assert "Al(OH)3" in prods
    _, _, prods = _run(["NH4Cl", "NaOH", "HCl"])
    assert "NH3·H2O" in prods


def test_stronger_oxidant_reacts_first() -> None:
    """Fe 投入 FeCl3 与 HCl 的混合液：Fe3+ 先于 H+ 被还原。"""
    br, _, prods = _run(["FeCl3", "Fe", "HCl"])
    assert br.steps[0].product_dict().keys() == {"FeCl2"}
    assert {"FeCl2", "H2"} <= prods
    br, _, prods = _run(["Zn", "CuSO4", "H2SO4"])
    assert "Cu" in br.steps[0].product_dict()
    assert {"Cu", "ZnSO4", "H2"} <= prods


def test_strongest_reductant_with_medium() -> None:
    """KMnO4 + H2O2 + HCl：H2O2 的还原性强于 Cl-，放出 O2 而不是 Cl2。"""
    _, _, prods = _run(["KMnO4", "H2O2", "HCl"])
    assert "O2" in prods and "Cl2" not in prods


# ---------------------------------------------------------------- 串联与沉降
def test_sequential_chain() -> None:
    _, _, prods = _run(["CaCl2", "NaHCO3", "NaOH"])
    assert "CaCO3" in prods
    _, _, prods = _run(["Na2CO3", "HCl", "BaCl2"])
    assert {"BaCO3", "CO2"} <= prods
    _, _, prods = _run(["CuO", "H2SO4", "Fe"])
    assert {"Cu", "FeSO4"} <= prods
    _, _, prods = _run(["Fe2O3", "HCl", "Fe"])
    assert "FeCl2" in prods


def test_reactant_regenerated_is_still_consumed() -> None:
    """NaHCO3 在后续步骤中重新生成时，总式仍须净消耗每种反应物。"""
    _, reacts, prods = _run(["NaOH", "NaHCO3", "Ca(HCO3)2"])
    assert {"NaOH", "NaHCO3", "Ca(HCO3)2"} <= reacts
    assert "CaCO3" in prods


def test_settling_oxidises_fresh_precipitate() -> None:
    """Na2O2 投入 FeCl2 溶液：Fe(OH)2 被放出的 O2 进一步氧化为 Fe(OH)3。"""
    _, reacts, prods = _run(["Na2O2", "H2O", "FeCl2"])
    assert "Fe(OH)3" in prods and "Fe(OH)2" not in prods and "Fe(OH)2" not in reacts


def test_settling_after_pooled_redox() -> None:
    """HNO3 + Ca(OH)2 + SO2：生成的 H2SO4 与 Ca2+ 继续生成 CaSO4 沉淀。"""
    _, _, prods = _run(["HNO3", "Ca(OH)2", "SO2"])
    assert "CaSO4" in prods
    assert not ({"H2SO4", "Ca(NO3)2"} <= prods)


def test_active_metal_goes_through_water() -> None:
    """Na 投入多溶质溶液也先与水反应，不能置换出 Fe、Cu。"""
    _, _, prods = _run(["FeCl2", "Na", "Na2O2"])
    assert "Fe" not in prods
    _, _, prods = _run(["Ca(OH)2", "CuSO4", "Na"])
    assert "Cu" not in prods and "Cu(OH)2" in prods


def test_acidic_oxygen_oxidation() -> None:
    """酸性溶液中 O2 氧化 Fe2+、I-。"""
    _, _, prods = _run(["KI", "O2", "HCl"])
    assert "I2" in prods
    _, _, prods = _run(["FeSO4", "O2", "HCl"])
    assert any(p in prods for p in ("FeCl3", "Fe2(SO4)3"))
    _, _, prods = _run(["FeSO4", "O2", "H2O"])
    assert {"Fe2(SO4)3", "Fe(OH)3"} <= prods


# ---------------------------------------------------------------- 旁观物质与反例
def test_spectator_is_not_forced_into_equation() -> None:
    """KNO3 在 FeCl3 + Zn 中只是旁观物质，不能被强行写进方程式。"""
    br, reacts, prods = _run(["KNO3", "FeCl3", "Zn"])
    assert "KNO3" not in reacts
    assert "KNO3" in br.description


def test_unresolved_feed_is_reported_as_partial() -> None:
    result = engine.predict_many(["AgNO3", "Cu", "NaAlO2"])
    assert result.status == "partial" and not result.can_react
    branch = result.branches[0]
    assert branch.unresolved == ["NaAlO2"]
    assert not branch.spectators
    assert "Ag" in branch.steps[0].product_dict()
    assert not result_errors(result, engine.kb)


def test_acidified_oxalate_redox_is_order_independent() -> None:
    from chemengine.validate import split_side

    for feeds in permutations(["KMnO4", "Na2C2O4", "H2SO4"]):
        result = engine.predict_many(list(feeds), temperature="加热")
        assert result.status == "predicted"
        assert not result_errors(result, engine.kb)
        left, right = result.branches[0].final_equation.ionic_text.split("=")
        assert set(split_side(left)) == {(2, "MnO4-"), (5, "C2O4^2-"), (16, "H+")}
        assert set(split_side(right)) == {(2, "Mn2+"), (10, "CO2"), (8, "H2O")}
    neutral = engine.predict_many(["KMnO4", "Na2C2O4", "K2SO4"])
    assert all("Mn2+" not in (step.ionic_text or "") for b in neutral.branches for step in b.steps)


def test_pooled_redox_keeps_acid_source_with_extra_electrolyte() -> None:
    base = ["KMnO4", "FeSO4", "H2SO4"]
    _, _, products = _run(base)
    branch, feeds, tested_products = _run([*base, "K2SO4"])
    assert tested_products == products
    assert "K2SO4" not in feeds and branch.spectators == ["K2SO4"]
    chlorides = engine.predict_many([*base, "NaCl"])
    assert all("NaCl" not in b.spectators for b in chlorides.branches)


def test_high_temperature_subset_is_conditional_and_partial() -> None:
    feeds = ["FeO", "Na2S2", "O2"]
    assert engine.parser.parse("Na2S2").anion.formula == "S2^2-"
    result = engine.predict_many(feeds, temperature="高温")
    assert result.status == "partial"
    assert result.branches[0].unresolved == ["Na2S2"]
    assert result.branches[0].final_equation.non_aqueous
    assert result.branches[0].final_equation.product_dict() == {"Fe3O4": 2}
    assert engine.predict_many(feeds, temperature="高温", medium="水溶液").status == "unsupported"


def test_missing_oxalate_rule_does_not_prove_permanganate_is_spectator() -> None:
    from copy import deepcopy
    from chemengine.knowledge import KnowledgeBase

    data = deepcopy(engine.kb._raw)
    data["redox_couples"] = [entry for entry in data["redox_couples"] if entry["ox"] != "CO2"]
    incomplete = ReactionEngine(KnowledgeBase(data))
    result = incomplete.predict_many(["KMnO4", "Na2C2O4", "H2SO4"], temperature="加热")
    assert result.status == "partial"
    assert result.branches[0].unresolved == ["KMnO4"]
    assert result.branches[0].spectators == []


def test_no_false_positive() -> None:
    _no(["NaCl", "KNO3", "H2O"])
    _no(["NaCl", "KNO3", "CuSO4"])
    _no(["Na2SO4", "KCl", "NaNO3"])


def test_pair_level_fixes_found_by_network_probe() -> None:
    """随机三元探测中暴露出的双反应物错误。"""
    p = set(engine.predict("FeCl3", "Na2SO3").branches[0].steps[0].product_dict())
    assert "FeCl2" in p and "Fe2(SO3)3" not in p
    p = set(engine.predict("NH4Cl", "Na2SiO3").branches[0].steps[0].product_dict())
    assert {"H2SiO3", "NH3"} <= p


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_")]
    failed = 0
    for fn in fns:
        try:
            fn()
            print(f"  ok   {fn.__name__}")
        except Exception as e:  # noqa: BLE001
            failed += 1
            print(f"  FAIL {fn.__name__}: {e}")
    print(f"\n{len(fns) - failed}/{len(fns)} 通过")
    sys.exit(1 if failed else 0)
