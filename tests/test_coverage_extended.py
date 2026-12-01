# -*- coding: utf-8 -*-
"""扩展覆盖回归测试：燃烧/高温气固相、金属氧化物、酸式盐、难溶物+酸、
强氧化剂变价、Na2O2、实验室制气等。

无 pytest 时可直接 `python tests/test_coverage_extended.py` 运行。
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from chemengine import ReactionEngine  # noqa: E402

engine = ReactionEngine()


def _eq(a: str, b: str, **kw):
    r = engine.predict(a, b, **kw)
    assert r.can_react, f"{a}+{b}: {r.reason}"
    eq = r.branches[0].final_equation
    assert eq is not None
    return eq


# ---------------------------------------------------------------- 氧化还原修正
def test_fe_cl2_gives_fecl3() -> None:
    """强氧化剂 Cl2 把 Fe 氧化到 +3（变价递升逻辑）。"""
    eq = _eq("Fe", "Cl2")
    assert eq.reactant_dict() == {"Fe": 2, "Cl2": 3}
    assert eq.product_dict() == {"FeCl3": 2}


def test_fe_hcl_still_fecl2() -> None:
    """非氧化性稀酸只把 Fe 氧化到 +2（H+ 氧化不了 Fe2+）。"""
    eq = _eq("Fe", "HCl")
    assert eq.product_dict() == {"FeCl2": 1, "H2": 1}


def test_cu_agno3() -> None:
    eq = _eq("Cu", "AgNO3")
    assert eq.reactant_dict() == {"Cu": 1, "AgNO3": 2}
    assert eq.product_dict() == {"Ag": 2, "Cu(NO3)2": 1}
    assert eq.ionic_text == "Cu + 2Ag+ = 2Ag + Cu2+"


def test_kmno4_concentrated_hcl() -> None:
    """实验室制氯气（KMnO4 法）：还原剂阴离子兼作平衡离子。"""
    eq = _eq("KMnO4", "HCl", concentration={"HCl": "浓"})
    assert eq.reactant_dict() == {"KMnO4": 2, "HCl": 16}
    assert eq.product_dict() == {"Cl2": 5, "MnCl2": 2, "KCl": 2, "H2O": 8}
    assert eq.ionic_text == "2MnO4- + 16H+ + 10Cl- = 5Cl2↑ + 2Mn2+ + 8H2O"


def test_mno2_concentrated_hcl() -> None:
    eq = _eq("MnO2", "HCl", concentration={"HCl": "浓"}, temperature="加热")
    assert eq.reactant_dict() == {"MnO2": 1, "HCl": 4}
    assert eq.product_dict() == {"MnCl2": 1, "Cl2": 1, "H2O": 2}


# ---------------------------------------------------------------- 燃烧与高温
def test_combustion() -> None:
    eq = _eq("Fe", "O2", temperature="点燃")
    assert eq.reactant_dict() == {"Fe": 3, "O2": 2}
    assert eq.product_dict() == {"Fe3O4": 1}
    assert eq.ionic_text is None and "↑" not in eq.text
    assert _eq("S", "O2", temperature="点燃").product_dict() == {"SO2": 1}


def test_na_o2_temperature_fork() -> None:
    assert _eq("Na", "O2").product_dict() == {"Na2O": 2}
    hot = _eq("Na", "O2", temperature="加热")
    assert hot.product_dict() == {"Na2O2": 1}


def test_industrial_high_temperature() -> None:
    eq = _eq("CO", "Fe2O3", temperature="高温")
    assert eq.reactant_dict() == {"CO": 3, "Fe2O3": 1}
    assert eq.product_dict() == {"Fe": 2, "CO2": 3}
    assert _eq("C", "CO2", temperature="高温").product_dict() == {"CO": 2}
    nh3 = _eq("N2", "H2", temperature="高温")
    assert nh3.reactant_dict() == {"N2": 1, "H2": 3}
    assert nh3.product_dict() == {"NH3": 2}


def test_gas_phase_reactions() -> None:
    assert _eq("NH3", "HCl").product_dict() == {"NH4Cl": 1}
    eq = _eq("H2S", "SO2")
    assert eq.reactant_dict() == {"H2S": 2, "SO2": 1}
    assert eq.product_dict() == {"S": 3, "H2O": 2}


# ---------------------------------------------------------------- 金属氧化物
def test_basic_oxide_with_water() -> None:
    assert _eq("Na2O", "H2O").product_dict() == {"NaOH": 2}
    assert _eq("CaO", "H2O").product_dict() == {"Ca(OH)2": 1}
    # CuO 不与水反应
    r = engine.predict("CuO", "H2O")
    assert r.can_react is False


def test_basic_oxide_with_acid() -> None:
    eq = _eq("Fe2O3", "HCl")
    assert eq.reactant_dict() == {"Fe2O3": 1, "HCl": 6}
    assert eq.product_dict() == {"FeCl3": 2, "H2O": 3}
    assert eq.ionic_text == "Fe2O3 + 6H+ = 2Fe3+ + 3H2O"
    assert _eq("CuO", "H2SO4").product_dict() == {"CuSO4": 1, "H2O": 1}


def test_amphoteric_oxide() -> None:
    eq = _eq("Al2O3", "NaOH")
    assert eq.product_dict() == {"Na[Al(OH)4]": 2}
    assert _eq("Al2O3", "HCl").product_dict() == {"AlCl3": 2, "H2O": 3}


def test_sio2_naoh() -> None:
    eq = _eq("SiO2", "NaOH")
    assert eq.product_dict() == {"Na2SiO3": 1, "H2O": 1}


# ---------------------------------------------------------------- 过氧化钠
def test_na2o2() -> None:
    eq = _eq("Na2O2", "H2O")
    assert eq.reactant_dict() == {"Na2O2": 2, "H2O": 2}
    assert eq.product_dict() == {"NaOH": 4, "O2": 1}
    eq2 = _eq("Na2O2", "CO2")
    assert eq2.product_dict() == {"Na2CO3": 2, "O2": 1}


# ---------------------------------------------------------------- 酸式盐 + 碱
def test_nahco3_naoh() -> None:
    eq = _eq("NaHCO3", "NaOH")
    assert eq.product_dict() == {"Na2CO3": 1, "H2O": 1}
    assert eq.ionic_text == "HCO3- + OH- = CO3^2- + H2O"


def test_cahco32_naoh_branches() -> None:
    r = engine.predict("Ca(HCO3)2", "NaOH")
    assert r.can_react and len(r.branches) == 2
    little = next(b for b in r.branches if len(b.steps) == 1)
    assert little.steps[0].product_dict() == {"CaCO3": 1, "H2O": 1, "NaHCO3": 1}
    assert little.steps[0].ionic_text == "Ca2+ + HCO3- + OH- = CaCO3↓ + H2O"
    excess = next(b for b in r.branches if len(b.steps) == 2)
    assert excess.overall is not None
    assert excess.overall.product_dict() == {"CaCO3": 1, "H2O": 2, "Na2CO3": 1}


# ---------------------------------------------------------------- 难溶物 + 酸
def test_insoluble_salt_with_acid() -> None:
    eq = _eq("FeS", "HCl")
    assert eq.product_dict() == {"H2S": 1, "FeCl2": 1}
    assert eq.ionic_text == "FeS + 2H+ = H2S↑ + Fe2+"
    eq2 = _eq("CaCO3", "HCl")
    assert eq2.product_dict() == {"H2O": 1, "CO2": 1, "CaCl2": 1}
    assert eq2.ionic_text == "CaCO3 + 2H+ = H2O + CO2↑ + Ca2+"


def test_cus_not_dissolved_by_hcl() -> None:
    """CuS 不溶于非氧化性稀酸。"""
    r = engine.predict("CuS", "HCl")
    assert r.can_react is False


def test_insoluble_base_with_acid() -> None:
    eq = _eq("Cu(OH)2", "H2SO4")
    assert eq.product_dict() == {"H2O": 2, "CuSO4": 1}


# ---------------------------------------------------------------- 其它
def test_cl2_h2o() -> None:
    eq = _eq("Cl2", "H2O")
    assert eq.product_dict() == {"HCl": 1, "HClO": 1}


def test_cu_hcl_no_reaction() -> None:
    r = engine.predict("Cu", "HCl")
    assert r.can_react is False


# ----------------------------------------------------------------------
if __name__ == "__main__":  # 零依赖兜底 runner
    import io
    import traceback
    sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")
    fns = [(n, f) for n, f in sorted(globals().items())
           if n.startswith("test_") and callable(f)]
    passed = failed = 0
    for name, fn in fns:
        try:
            fn()
            passed += 1
            print(f"PASS  {name}")
        except Exception:
            failed += 1
            print(f"FAIL  {name}")
            traceback.print_exc()
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(1 if failed else 0)
