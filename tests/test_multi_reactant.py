# -*- coding: utf-8 -*-
"""活泼金属投入盐溶液（水参与）与多反应物（三种及以上）反应的回归测试。

    python -X utf8 tests/test_multi_reactant.py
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


def _same(text: str, want: str) -> bool:
    l1, r1 = text.split("=")
    l2, r2 = want.split("=")
    return _terms(l1) == _terms(l2) and _terms(r1) == _terms(r2)


# ---------------------------------------------------------------- 活泼金属 + 盐溶液
def test_na_cuso4_reacts_with_water_first() -> None:
    """Na 投入 CuSO4 溶液：先与水反应，不能置换出 Cu。"""
    r = engine.predict("Na", "CuSO4")
    assert r.can_react and not result_errors(r, engine.kb)
    br = r.branches[0]
    assert [eq.text for eq in br.steps] == [
        "2Na + 2H2O = 2NaOH + H2↑",
        "2NaOH + CuSO4 = Cu(OH)2↓ + Na2SO4",
    ]
    assert _same(br.overall.text, "2Na + 2H2O + CuSO4 = H2 + Cu(OH)2 + Na2SO4")
    assert "Cu" not in br.overall.product_dict()


def test_other_active_metals_and_salts() -> None:
    for metal in ("K", "Ca", "Ba"):
        r = engine.predict(metal, "CuSO4")
        assert r.can_react and not result_errors(r, engine.kb), metal
        prods = r.branches[0].final_equation.product_dict()
        assert "H2" in prods and "Cu(OH)2" in prods and "Cu" not in prods, (metal, prods)
    # Fe3+ 不再被 Na 还原为 Fe2+/Fe
    eq = engine.predict("Na", "FeCl3").branches[0].final_equation
    assert _same(eq.text, "6Na + 6H2O + 2FeCl3 = 3H2 + 2Fe(OH)3 + 6NaCl"), eq.text


def test_active_metal_excess_chains_through_base() -> None:
    """Na 过量投入 AlCl3 溶液：生成的 NaOH 过量，Al(OH)3 继续溶解。"""
    r = engine.predict("Na", "AlCl3", amounts={"Na": "过量"})
    assert not result_errors(r, engine.kb)
    eq = r.branches[0].final_equation
    assert _same(eq.text, "4Na + 4H2O + AlCl3 = 2H2 + 3NaCl + Na[Al(OH)4]"), eq.text


def test_active_metal_unreactive_solute_and_acid() -> None:
    # 溶质与生成的碱不反应：只写金属与水
    eq = engine.predict("Na", "NaCl").branches[0].final_equation
    assert eq.text == "2Na + 2H2O = 2NaOH + H2↑"
    # 遇酸仍直接与酸反应
    eq = engine.predict("Na", "HCl").branches[0].final_equation
    assert eq.reactant_dict() == {"Na": 2, "HCl": 2}
    # 不活泼金属照常置换
    eq = engine.predict("Mg", "CuSO4").branches[0].final_equation
    assert eq.product_dict() == {"Cu": 1, "MgSO4": 1}
    eq = engine.predict("Ca", "H2O").branches[0].final_equation
    assert eq.text == "Ca + 2H2O = Ca(OH)2 + H2↑"


# ---------------------------------------------------------------- 多反应物
B_CASES = [
    ("B001", ["NO", "NO2", "NaOH"], "NO + NO2 + 2NaOH = 2NaNO2 + H2O"),
    ("B002", ["KClO3", "KCl", "H2SO4"], "KClO3 + 5KCl + 3H2SO4 = 3Cl2 + 3K2SO4 + 3H2O"),
    ("B003", ["Fe(OH)3", "NaClO", "NaOH"],
     "2Fe(OH)3 + 3NaClO + 4NaOH = 2Na2FeO4 + 3NaCl + 5H2O"),
    ("B004", ["Zn", "As2O3", "HCl"], "As2O3 + 6Zn + 12HCl = 2AsH3 + 6ZnCl2 + 3H2O"),
    ("B005", ["KMnO4", "H2O2", "HCl"],
     "2KMnO4 + 5H2O2 + 6HCl = 2KCl + 2MnCl2 + 5O2 + 8H2O"),
    ("B006", ["KMnO4", "KNO2", "H2SO4"],
     "2KMnO4 + 5KNO2 + 3H2SO4 = 2MnSO4 + K2SO4 + 5KNO3 + 3H2O"),
    ("B007", ["NH3", "NaCl", "CO2"], "NH3 + NaCl + H2O + CO2 = NaHCO3 + NH4Cl"),
    ("B008", ["NH3", "SO2", "H2O"], "2NH3 + SO2 + H2O = (NH4)2SO3"),
    ("B009", ["H2S", "KMnO4", "H2SO4"],
     "5H2S + 2KMnO4 + 3H2SO4 = 2MnSO4 + K2SO4 + 5S + 8H2O"),
    ("B010", ["H2S", "K2Cr2O7", "H2SO4"],
     "3H2S + K2Cr2O7 + 4H2SO4 = Cr2(SO4)3 + K2SO4 + 3S + 7H2O"),
    ("B011", ["H2S", "Na2O2", "H2O"], "H2S + 4Na2O2 + 2H2O = Na2SO4 + 6NaOH"),
    ("B012", ["SO2", "O2", "H2O"], "2SO2 + O2 + 2H2O = 2H2SO4"),
    ("B013", ["H2SO3", "KMnO4"], "5H2SO3 + 2KMnO4 = 2MnSO4 + K2SO4 + 2H2SO4 + 3H2O"),
]


def test_b_dataset() -> None:
    failures = []
    for bid, reactants, want in B_CASES:
        r = engine.predict_many(reactants)
        if not r.can_react:
            failures.append(f"{bid} 判不反应: {r.reason}")
            continue
        errs = result_errors(r, engine.kb)
        eq = r.branches[0].final_equation
        if errs or not _same(eq.text, want):
            failures.append(f"{bid} 得到 {eq.text}，期望 {want} {errs}")
    assert not failures, "\n".join(failures)


def test_multi_reactant_markers() -> None:
    eq = engine.predict_many(["NH3", "NaCl", "CO2"]).branches[0].final_equation
    assert "NaHCO3↓" in eq.text
    assert "Na+" not in eq.ionic_text.split("=")[1]     # 析出物不拆
    eq = engine.predict_many(["H2S", "KMnO4", "H2SO4"]).branches[0].final_equation
    assert "5S↓" in eq.text
    eq = engine.predict_many(["Zn", "As2O3", "HCl"]).branches[0].final_equation
    assert "AsH3↑" in eq.text


def test_multi_reactant_general_rules() -> None:
    """未收录特例的三元组合也能由合并粒子池推出。"""
    cases = [
        (["FeSO4", "KMnO4", "H2SO4"],
         "10FeSO4 + 2KMnO4 + 8H2SO4 = 2MnSO4 + 5Fe2(SO4)3 + K2SO4 + 8H2O"),
        (["KI", "H2O2", "H2SO4"], "2KI + H2O2 + H2SO4 = 2H2O + I2 + K2SO4"),
        (["Cu", "KNO3", "H2SO4"], "3Cu + 2KNO3 + 4H2SO4 = 2NO + 3CuSO4 + K2SO4 + 4H2O"),
    ]
    for reactants, want in cases:
        r = engine.predict_many(reactants)
        assert r.can_react and not result_errors(r, engine.kb), reactants
        eq = r.branches[0].final_equation
        assert _same(eq.text, want), (reactants, eq.text)
    assert not engine.predict_many(["NaCl", "KNO3", "H2O"]).can_react


def test_no_reactant_dropped_by_balancer() -> None:
    """配平器不得把给定反应物的系数配成 0（H2O2 + NaClO 曾被配成 2NaClO = 2NaCl + O2）。"""
    for a, b in (("H2O2", "NaClO"), ("H2O", "NaClO"), ("H2O2", "O3")):
        r = engine.predict(a, b)
        for br in r.branches:
            for eq in br.steps:
                assert {a, b} & set(eq.reactant_dict()), (a, b, eq.text)
    eq = engine.predict("H2O2", "NaClO").branches[0].final_equation
    assert eq.text == "H2O2 + NaClO = O2↑ + NaCl + H2O"
    assert not engine.predict("H2O", "NaClO").can_react


if __name__ == "__main__":
    passed = failed = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            try:
                fn()
                print("PASS ", name)
                passed += 1
            except AssertionError as exc:
                print("FAIL ", name, exc)
                failed += 1
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(1 if failed else 0)
