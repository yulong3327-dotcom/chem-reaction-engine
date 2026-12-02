# -*- coding: utf-8 -*-
"""迭代 2–3（沉淀转化、二元化合物水解、氧化性酸、单质化合、分解通用规律）回归测试。

    python -X utf8 tests/test_iteration23_nb.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

engine = ReactionEngine()


def _prods(a, b, **kw) -> set[str]:
    r = engine.predict(a, b, **kw)
    assert r.can_react, (a, b, kw, r.reason)
    assert not result_errors(r, engine.kb), result_errors(r, engine.kb)
    return set(r.branches[0].steps[0].product_dict())


def _no(a, b, **kw):
    r = engine.predict(a, b, **kw)
    assert not r.can_react, (a, b, kw, [s.text for br in r.branches for s in br.steps])


def _dec(f, t=None, c=None) -> set[str]:
    r = engine.predict_decomposition(f, t, c)
    assert r.can_react, (f, r.reason)
    assert not result_errors(r, engine.kb)
    return set(r.branches[0].steps[0].product_dict())


# ---- 迭代 2：沉淀转化（按摩尔溶解度比较，只向更难溶方向）
def test_precipitate_conversion_forward() -> None:
    assert _prods("AgCl", "KI") == {"AgI", "KCl"}
    assert _prods("AgI", "Na2S") == {"Ag2S", "NaI"}
    assert _prods("AgCl", "KSCN") == {"AgSCN", "KCl"}
    assert _prods("ZnS", "CuSO4") == {"CuS", "ZnSO4"}
    assert _prods("Mg(OH)2", "FeCl3") == {"Fe(OH)3", "MgCl2"}
    assert _prods("CaSO4", "Na2CO3") == {"CaCO3", "Na2SO4"}


def test_precipitate_conversion_not_backward() -> None:
    for a, b in (("AgI", "KCl"), ("AgBr", "NaCl"), ("CuS", "ZnSO4"),
                 ("BaSO4", "Na2CO3"), ("CaCO3", "Na2SO4")):
        _no(a, b)


def test_hydroxide_dissolves_in_ammonium() -> None:
    assert _prods("Mg(OH)2", "NH4Cl") == {"MgCl2", "NH3·H2O"}
    for h in ("Fe(OH)3", "Cu(OH)2", "Al(OH)3"):
        _no(h, "NH4Cl")


def test_acid_soluble_silver_carbonate() -> None:
    assert {"AgNO3", "CO2"} <= _prods("Ag2CO3", "HNO3")
    assert "AgCl" in _prods("Ag2CO3", "HCl")
    _no("AgCl", "HNO3")


# ---- 迭代 2：离子型二元化合物水解
def test_binary_compound_hydrolysis() -> None:
    assert _prods("CaC2", "H2O") == {"Ca(OH)2", "C2H2"}
    assert _prods("Al2S3", "H2O") == {"Al(OH)3", "H2S"}
    assert _prods("Li3N", "H2O") == {"LiOH", "NH3"}
    assert _prods("Ca3P2", "H2O") == {"Ca(OH)2", "PH3"}


# ---- 迭代 2：强酸的酸式盐、NH3 + 强酸、偏铝酸盐 + 酸式盐
def test_bisulfate_as_strong_acid() -> None:
    assert {"Na2SO4", "CO2"} <= _prods("NaHSO4", "Na2CO3")
    assert "BaSO4" in _prods("NaHSO4", "BaCl2")
    assert {"ZnSO4", "H2"} <= _prods("NaHSO4", "Zn")
    _no("NaHSO4", "NaCl")
    _no("NaHSO4", "Cu")


def test_ammonia_any_strong_acid() -> None:
    assert _prods("NH3", "HBr") == {"NH4Br"}
    assert _prods("NH3", "HI") == {"NH4I"}
    _no("NH3", "KCl")


def test_aluminate_with_bicarbonate() -> None:
    assert {"Al(OH)3", "Na2CO3"} <= _prods("NaAlO2", "NaHCO3")


# ---- 迭代 3：氧化性酸通用规律
def test_concentrated_sulfuric_acid_generic() -> None:
    hot = {"concentration": {"H2SO4": "浓"}, "temperature": "加热"}
    assert _prods("Zn", "H2SO4", **hot) == {"ZnSO4", "SO2", "H2O"}
    assert _prods("Ag", "H2SO4", **hot) == {"Ag2SO4", "SO2", "H2O"}
    assert _prods("P", "H2SO4", **hot) == {"H3PO4", "SO2", "H2O"}
    assert {"Br2", "SO2"} <= _prods("NaBr", "H2SO4", **hot)
    assert "HCl" in _prods("KCl", "H2SO4", **hot)
    # 铜与浓硫酸需加热；常温不反应
    _no("Cu", "H2SO4", temperature="常温", concentration={"H2SO4": "浓"})


def test_very_dilute_nitric_ammonium() -> None:
    assert "NH4NO3" in _prods("Zn", "HNO3", concentration={"HNO3": "极稀"})
    assert "NH4NO3" in _prods("Mg", "HNO3", concentration={"HNO3": "极稀"})


# ---- 迭代 3：中性介质氧化还原装配
def test_neutral_medium_redox() -> None:
    assert _prods("H2O2", "KI") == {"I2", "KOH"}
    assert {"I2", "KOH", "NaCl"} <= _prods("NaClO", "KI")
    assert {"HCl", "Na2SO4"} <= _prods("Cl2", "Na2SO3")
    assert {"Fe2(SO4)3", "Fe(OH)3"} <= _prods("H2O2", "FeSO4")


def test_neutral_medium_no_false_positive() -> None:
    # Cl-、Br- 只在酸性条件下被氧化；ClO- + Cl- 归中需要酸
    for a, b in (("H2O2", "NaCl"), ("H2O2", "KBr"), ("NaClO", "NaCl"),
                 ("NaClO", "KBr"), ("KClO3", "KCl")):
        _no(a, b)
    assert _prods("NaClO", "HCl", concentration={"HCl": "稀"}) == {"NaCl", "HClO"}


# ---- 迭代 3：单质化合
def test_element_combination() -> None:
    assert _prods("Ca", "O2", temperature="点燃") == {"CaO"}
    assert _prods("Zn", "O2", temperature="加热") == {"ZnO"}
    assert _prods("Ag", "S") == {"Ag2S"}
    assert _prods("Hg", "S") == {"HgS"}
    assert _prods("Cs", "Br2") == {"CsBr"}
    assert _prods("Pb", "F2") == {"PbF2"}
    assert _prods("K", "H2", temperature="加热") == {"KH"}
    assert _prods("Fe", "S", temperature="加热") == {"FeS"}
    assert _prods("Fe", "Cl2", temperature="点燃") == {"FeCl3"}


def test_element_combination_negatives() -> None:
    for a, b, kw in (("Cu", "O2", {"temperature": "常温"}), ("Fe", "O2", {"temperature": "常温"}), ("Ag", "O2", {"temperature": "加热"}),
                     ("Au", "O2", {"temperature": "加热"}), ("Cu", "H2", {"temperature": "加热"})):
        _no(a, b, **kw)


# ---- 迭代 3：分解通用规律
def test_generic_decomposition() -> None:
    assert _dec("KNO3", "加热") == {"KNO2", "O2"}
    assert _dec("Cu(NO3)2", "加热") == {"CuO", "NO2", "O2"}
    assert _dec("AgNO3", "加热") == {"Ag", "NO2", "O2"}
    assert _dec("Mg(OH)2", "加热") == {"MgO", "H2O"}
    assert _dec("BaCO3", "高温") == {"BaO", "CO2"}
    assert _dec("AgCl", None, "光照") == {"Ag", "Cl2"}
    assert _dec("Ba(HCO3)2", "加热") == {"BaCO3", "CO2", "H2O"}
    assert _dec("KClO", "加热") == {"KCl", "KClO3"}


def test_decomposition_negatives() -> None:
    for f, t in (("NaOH", "加热"), ("Na2CO3", "高温"), ("Ca(OH)2", "加热"), ("KNO3", None)):
        r = engine.predict_decomposition(f, t, None, infer_conditions=False)
        assert not r.can_react, (f, t, [s.text for br in r.branches for s in br.steps])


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
