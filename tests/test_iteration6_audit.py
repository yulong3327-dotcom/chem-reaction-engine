# -*- coding: utf-8 -*-
"""迭代 6：独立评估报告（626d20d）11 条漏检与 8 项逻辑缺陷的回归测试。

    python -X utf8 tests/test_iteration6_audit.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

engine = ReactionEngine()


def _terms(side: str) -> dict[str, int]:
    out: dict[str, int] = {}
    for raw in side.split(" + "):
        m = re.match(r"^\s*(\d*)(.+?)\s*$", raw.replace("↑", "").replace("↓", ""))
        out[m.group(2)] = int(m.group(1) or 1)
    return out


def _pair(a, b, **kw) -> tuple[dict[str, int], dict[str, int]]:
    r = engine.predict(a, b, **kw)
    assert r.can_react, (a, b, kw, r.reason)
    eq = r.branches[0].final_equation
    assert not result_errors(r, engine.kb), result_errors(r, engine.kb)
    lhs, rhs = eq.text.split("=")
    return _terms(lhs), _terms(rhs)


def _many(reactants, **kw):
    r = engine.predict_many(reactants, **kw)
    assert r.can_react, (reactants, kw, r.reason)
    eq = r.branches[0].final_equation
    assert not result_errors(r, engine.kb), result_errors(r, engine.kb)
    lhs, rhs = eq.text.split("=")
    return set(_terms(lhs)), set(_terms(rhs))


# ---- 漏检：离子表缺失（Sr2+、CrO4^2-）
def test_strontium_and_chromate_ions() -> None:
    lhs, rhs = _pair("Sr(NO3)2", "K2SO4")
    assert {"SrSO4"} <= set(rhs) and {"KNO3"} <= set(rhs), rhs
    lhs, rhs = _pair("BaBr2", "K2CrO4")
    assert {"BaCrO4"} <= set(rhs) and {"KBr"} <= set(rhs), rhs


def test_strontium_decomposition() -> None:
    r = engine.predict_decomposition("SrCO3", "高温")
    assert r.can_react and set(r.branches[0].steps[0].product_dict()) == {"SrO", "CO2"}
    r = engine.predict_decomposition("Sr(NO3)2", "高温")
    assert r.can_react
    assert set(r.branches[0].steps[0].product_dict()) == {"SrO", "NO2", "O2"}


# ---- 漏检：难溶碳酸盐被酸式盐溶解
def test_bisulfate_dissolves_insoluble_carbonate() -> None:
    lhs, rhs = _pair("CaCO3", "NaHSO4", amounts={"NaHSO4": "过量"})
    assert {"CO2", "H2O"} <= set(rhs), rhs


# ---- 漏检：非钠的偏铝酸盐与过量 CO2
def test_potassium_aluminate_with_excess_co2() -> None:
    lhs, rhs = _pair("KAlO2", "CO2", amounts={"CO2": "过量"})
    assert {"Al(OH)3", "KHCO3"} <= set(rhs), rhs


# ---- 漏检：显式 1:1 计量比只转移一个 H+
def test_ratio_driven_stepwise_neutralisation() -> None:
    lhs, rhs = _pair("K2CO3", "HBr", ratio="1:1")
    assert {"KHCO3", "KBr"} == set(rhs), rhs
    lhs, rhs = _pair("K2CO3", "HBr", ratio="1:2")
    assert {"CO2", "H2O", "KBr"} <= set(rhs), rhs


# ---- 回归：难溶氢氧化物 + 过量 CO2 生成可溶酸式盐
def test_insoluble_hydroxide_with_excess_co2() -> None:
    lhs, rhs = _pair("Mg(OH)2", "CO2", medium="水溶液", amounts={"CO2": "过量"})
    assert {"Mg(HCO3)2"} == set(rhs), rhs


# ---- 旁观物：可以同时去掉多个，且支持"单一反应物 + 水"
def test_multiple_spectators() -> None:
    _, prods = _many(["KOH", "HBr", "NaNO3", "NaCl"])
    assert {"KBr", "H2O"} == prods, prods
    _, prods = _many(["CaO", "H2O", "KNO3"])
    assert {"Ca(OH)2"} == prods, prods
    _, prods = _many(["Na2O", "H2O", "KCl"])
    assert {"NaOH"} == prods, prods


# ---- 用量：过量试剂必须真的过量
def test_excess_drives_final_products() -> None:
    _, prods = _many(["AlCl3", "过量NaOH", "NaNO3"])
    assert "Al(OH)3" not in prods and "Na[Al(OH)4]" in prods, prods
    for reactants in (["MgCl2", "少量KOH", "过量HCl"],
                      ["FeCl3", "过量HCl", "少量KOH"]):
        _, prods = _many(reactants)
        assert prods == {"KCl", "H2O"}, (reactants, prods)


# ---- 换序不变
def test_order_independent_when_amounts_fixed() -> None:
    outputs = set()
    for reactants in (["NaHCO3", "过量HCl", "少量Ca(OH)2"],
                      ["NaHCO3", "少量Ca(OH)2", "过量HCl"]):
        _, prods = _many(reactants)
        outputs.add(frozenset(prods))
    assert outputs == {frozenset({"CaCl2", "CO2", "NaCl", "H2O"})}, outputs


# ---- 介质门控：干燥条件下不能靠外加 H2O 配平
def test_dry_medium_blocks_aqueous_specials() -> None:
    r = engine.predict("NaAlO2", "CO2", medium="干燥")
    assert not r.can_react, [s.text for br in r.branches for s in br.steps]
    # 真正的干态反应不受影响
    r = engine.predict("CaO", "CO2", medium="干燥")
    assert r.can_react and r.branches[0].steps[0].text.split("=")[1].strip() == "CaCO3"


# ---- 别名与条件同步
def test_alias_normalisation_keeps_conditions() -> None:
    canon = engine.predict("CuSO4", "过量NH3·H2O")
    for alias in ("NH4OH", "NH3H2O", "NH3.H2O"):
        r = engine.predict("CuSO4", f"过量{alias}")
        assert r.can_react and "[Cu(NH3)4]" in r.branches[0].final_equation.text, alias
        assert r.branches[0].final_equation.text.replace(alias, "NH3·H2O") == \
            canon.branches[0].final_equation.text
    for alias in ("NH4OH", "NH3H2O", "NH3.H2O"):
        _, prods = _many([alias, "HCl", "KNO3"])
        assert {"NH4Cl", "H2O"} == prods, (alias, prods)


# ---- 守恒校验：产物侧新增原子必须报错
def test_conservation_check_sees_product_side_atoms() -> None:
    from chemengine.validate import balance_errors
    assert balance_errors([(1, "H2")], [(1, "H2O")], engine.kb) == \
        ["O 偏差 -1"] or balance_errors([(1, "H2")], [(1, "H2O")], engine.kb)
    assert balance_errors([(1, "H2")], [(1, "H2O")], engine.kb) != []
    assert balance_errors([(2, "H2"), (1, "O2")], [(2, "H2O")], engine.kb) == []


# ---- 接口：多反应物分支不能丢失用量与计量比，非法输入要有明确错误
def test_api_keeps_multi_reactant_conditions() -> None:
    from webapp.api import predict as api_predict

    ok = api_predict({"a": "Ca(OH)2", "b": "CO2", "extra": ["KNO3"],
                      "amounts": {"CO2": "过量"}})
    assert ok["can_react"] and "Ca(HCO3)2" in ok["branches"][0]["overall"]["text"], ok
    little = api_predict({"a": "Ca(OH)2", "b": "CO2", "extra": ["KNO3"],
                          "amounts": {"CO2": "少量"}})
    assert "CaCO3" in little["branches"][0]["steps"][-1]["text"], little
    assert "error" in api_predict({"a": "NaOH", "b": "HCl", "ratio": "2:"})
    assert "error" in api_predict({"a": 123, "b": "HCl"})


# ---- 性能：多步合成不再随步骤数指数爆炸
def test_multi_step_latency_bounded() -> None:
    import time
    seq = ["NaOH", "HCl", "KOH", "HNO3", "Ba(OH)2", "HBr", "LiOH", "Ca(OH)2"]
    start = time.perf_counter()
    r = engine.predict_many(seq)
    elapsed = time.perf_counter() - start
    assert r.can_react
    assert elapsed < 10, elapsed


if __name__ == "__main__":
    passed = failed = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            try:
                fn()
                print(f"PASS  {name}")
                passed += 1
            except AssertionError as e:
                print(f"FAIL  {name}: {e}")
                failed += 1
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(1 if failed else 0)
