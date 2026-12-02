# -*- coding: utf-8 -*-
"""迭代 1（竞品 NB 覆盖测试发现的规律层缺陷 B1-B8）回归测试。

    python -X utf8 tests/test_iteration1_nb.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

engine = ReactionEngine()


def _first(a, b, **kw):
    r = engine.predict(a, b, **kw)
    assert r.can_react, (a, b, r.reason)
    assert not result_errors(r, engine.kb), result_errors(r, engine.kb)
    return r.branches[0].steps[0]


def _no(a, b, **kw):
    r = engine.predict(a, b, **kw)
    assert not r.can_react, (a, b, [s.text for br in r.branches for s in br.steps])


# B1 有机弱酸
def test_acetic_acid_neutralization() -> None:
    eq = _first("CH3COOH", "NaOH")
    assert eq.product_dict() == {"CH3COONa": 1, "H2O": 1}, eq.text


def test_acetic_acid_displaces_carbonic() -> None:
    eq = _first("CH3COOH", "Na2CO3")
    assert set(eq.product_dict()) == {"CH3COONa", "CO2", "H2O"}, eq.text
    eq = _first("CH3COOH", "CaCO3")
    assert set(eq.product_dict()) == {"(CH3COO)2Ca", "CO2", "H2O"}, eq.text


def test_acetate_strong_acid() -> None:
    eq = _first("CH3COONa", "HCl")
    assert set(eq.product_dict()) == {"CH3COOH", "NaCl"}, eq.text


# B2 偏铝酸盐
def test_aluminate_little_acid() -> None:
    for al in ("NaAlO2", "Na[Al(OH)4]"):
        eq = _first(al, "HCl", amounts={"HCl": "少量"})
        assert "Al(OH)3" in eq.product_dict(), eq.text


def test_aluminate_ammonium_double_hydrolysis() -> None:
    eq = _first("NaAlO2", "NH4Cl")
    assert {"Al(OH)3", "NH3"} <= set(eq.product_dict()), eq.text


# B3 微溶物作为生成物
def test_slightly_soluble_products_precipitate() -> None:
    for a, b, p in (("Pb(NO3)2", "NaCl", "PbCl2"), ("CaCl2", "Na2SO4", "CaSO4"),
                    ("AgNO3", "Na2SO4", "Ag2SO4")):
        eq = _first(a, b)
        assert p in eq.product_dict() and f"{p}↓" in eq.text, eq.text


def test_calcium_hydroxide_not_a_driver() -> None:
    _no("CaCl2", "NaOH")
    _no("Ca(NO3)2", "KOH")


# B4 卤素与碱的温度分支
def test_halogen_base_temperature() -> None:
    assert set(_first("Cl2", "KOH", temperature="常温").product_dict()) == {"KCl", "KClO", "H2O"}
    assert "KClO3" in _first("Cl2", "KOH", temperature="加热").product_dict()
    assert "NaBrO3" in _first("Br2", "NaOH", temperature="加热").product_dict()
    assert "NaBrO" in _first("Br2", "NaOH").product_dict()
    assert {"BaCl2", "Ba(ClO)2"} <= set(_first("Cl2", "Ba(OH)2").product_dict())


# B5 Fe3+ + S2- 氧化还原优先
def test_ferric_sulfide_redox() -> None:
    eq = _first("FeCl3", "Na2S")
    assert {"S", "FeCl2"} <= set(eq.product_dict()), eq.text
    assert "Fe2S3" not in eq.product_dict()


# B6 氧化物化合
def test_oxide_combination() -> None:
    assert _first("CaO", "CO2").product_dict() == {"CaCO3": 1}
    assert _first("Na2O", "SO2").product_dict() == {"Na2SO3": 1}
    assert _first("SiO2", "Na2O", temperature="高温").product_dict() == {"Na2SiO3": 1}
    _no("SiO2", "Na2O", temperature="常温", medium="干燥")
    for weak in ("MgO", "CuO"):
        _no(weak, "CO2")


# B7 酸性氧化物 + 更弱酸的盐
def test_co2_displaces_weaker_acids() -> None:
    assert {"H2SiO3", "Na2CO3"} <= set(_first("CO2", "Na2SiO3").product_dict())
    assert {"HClO", "CaCO3"} <= set(_first("CO2", "Ca(ClO)2").product_dict())
    assert {"HClO", "NaHCO3"} <= set(_first("CO2", "NaClO").product_dict())
    assert "Al(OH)3" in _first("Na[Al(OH)4]", "CO2").product_dict()


def test_weak_acid_no_false_positive() -> None:
    for a, b in (("CO2", "CaCl2"), ("SO2", "BaCl2"), ("CO2", "CH3COONa"),
                 ("CH3COOH", "NaCl"), ("CH3COOH", "NaF"), ("CO2", "Na2SO4")):
        _no(a, b)


# B8 金属活动性扩表
def test_extended_metal_activity() -> None:
    assert set(_first("Cs", "H2O").product_dict()) == {"CsOH", "H2"}
    assert set(_first("Mn", "HCl").product_dict()) == {"MnCl2", "H2"}
    steps = engine.predict("Li", "CuSO4").branches[0].steps
    assert "LiOH" in steps[0].product_dict() and "Cu(OH)2" in steps[1].product_dict()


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
