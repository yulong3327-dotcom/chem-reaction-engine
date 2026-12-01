# -*- coding: utf-8 -*-
"""无机泛化与产物正确性（依据 NB 试剂库审计）回归测试。

覆盖两类问题：
  A. 误判产物（apex 在审计中发现的化学错误）
  B. 覆盖缺口（用 NB 物质表里出现的试剂组合泛化出来的通用规律）

    python -X utf8 tests/test_inorganic_generalization.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

engine = ReactionEngine()
kb = engine.kb

ANHYDRIDES = {"SO3", "P2O5", "N2O5", "Cl2O7", "Mn2O7", "P4O10", "SO2"}


def _all_products(r) -> set[str]:
    out: set[str] = set()
    for br in r.branches:
        for eq in br.steps + ([br.overall] if br.overall else []):
            out |= set(eq.product_dict())
    return out


def _first(a, b, **kw) -> set[str]:
    r = engine.predict(a, b, **kw)
    assert r.can_react, (a, b, kw, r.reason)
    assert not result_errors(r, engine.kb), (a, b, result_errors(r, engine.kb))
    return set(r.branches[0].steps[0].product_dict())


def _no(a, b, **kw):
    r = engine.predict(a, b, **kw)
    assert not r.can_react, (
        a, b, kw, [s.text for br in r.branches for s in br.steps])


def _many(reactants, **kw) -> set[str]:
    r = engine.predict_many(reactants, **kw)
    assert r.can_react, (reactants, kw, r.reason)
    assert not result_errors(r, engine.kb), (reactants, result_errors(r, engine.kb))
    return set(r.branches[0].steps[0].product_dict())


def _no_many(reactants, **kw):
    r = engine.predict_many(reactants, **kw)
    assert not r.can_react, (reactants, [s.text for br in r.branches for s in br.steps])


# ======================================================================
# A. 产物正确性
# ======================================================================
def test_no_acid_anhydride_in_aqueous_products() -> None:
    """水溶液体系（含盐/酸溶液）不应出现 SO3 等遇水即变的酸酐。

    注：H2S + NO2 纯气相按教材写 SO3（标准测试集 A260 口径），不在此列。
    """
    cases = [
        (("S", "NO2"), {}),
        (("HNO3", "H2S"), {"concentration": {"HNO3": "浓"}}),
        (("Na2S", "NO2"), {}),
        (("K2S", "NO2"), {}),
        (("CaS", "NO2"), {}),
    ]
    for (a, b), kw in cases:
        r = engine.predict(a, b, **kw)
        if not r.can_react:
            continue
        products = _all_products(r)
        assert not (products & ANHYDRIDES), (a, b, kw, products & ANHYDRIDES)
        assert not result_errors(r, engine.kb)


def test_elemental_sulfur_not_oxidised_by_weak_oxidants() -> None:
    """I2、Br2、Fe3+、Ag+、Cu2+ 不能把单质硫氧化为 SO2/硫酸。"""
    for a, b in (("I2", "S"), ("Br2", "S"), ("FeCl3", "S"),
                 ("AgNO3", "S"), ("CuSO4", "S")):
        _no(a, b)


def test_h2s_sulfide_precipitation_beats_redox() -> None:
    """Ag+ 遇 H2S 应生成 Ag2S 沉淀，而不是把 H2S 氧化析出单质。"""
    prods = _first("AgNO3", "H2S")
    assert "Ag2S" in prods, prods
    prods = _first("CuSO4", "H2S")
    assert "CuS" in prods, prods


def test_alkali_metal_water_never_gives_hydride() -> None:
    r = engine.predict("Na", "H2O", temperature="加热")
    assert r.can_react
    prods = _all_products(r)
    assert "NaH" not in prods, prods
    assert not result_errors(r, engine.kb)


def test_insoluble_hydroxide_does_not_absorb_acid_oxide() -> None:
    """难溶/两性氢氧化物不吸收 CO2（Al(OH)3、Fe(OH)3、Cu(OH)2）。"""
    _no("Al(OH)3", "CO2")
    _no("Fe(OH)3", "CO2")
    _no("Cu(OH)2", "CO2")


def test_weak_base_does_not_convert_carbonate_to_hydroxide() -> None:
    """氨水不能使 MgCO3 转化为 Mg(OH)2。"""
    _no("MgCO3", "NH3·H2O")
    _no("MgCO3", "NH3H2O")


def test_amphoteric_hydroxide_parsed_as_base() -> None:
    """Zn(OH)2/Be(OH)2 应解析为碱（M2+ + OH-），而不是 H2ZnO2 式酸。"""
    for f, cation in (("Zn(OH)2", "Zn2+"), ("Be(OH)2", "Be2+"), ("Al(OH)3", "Al3+")):
        sub = engine.parser.parse(f)
        assert sub.category == "base", (f, sub.category)
        assert sub.cation is not None and sub.cation.formula == cation, (f, sub.cation)
        assert sub.anion is not None and sub.anion.formula == "OH-"


def test_amphoteric_hydroxide_not_dissolved_by_weak_acid_salt() -> None:
    _no("Zn(OH)2", "KF")
    _no("Zn(OH)2", "NaF")
    assert "Na2ZnO2" in _first("Zn(OH)2", "NaOH")


def test_concentrated_sulfuric_acid_with_sulfide_balances() -> None:
    r = engine.predict("H2SO4", "Na2S", concentration={"H2SO4": "浓"})
    assert r.can_react, r.reason
    assert not result_errors(r, engine.kb), result_errors(r, engine.kb)


# ======================================================================
# B. 覆盖缺口（NB 试剂库中的常见无机组合）
# ======================================================================
def test_insoluble_sulfide_with_oxidising_acid() -> None:
    """Ag2S/CuS/PbS 等难溶硫化物可被稀硝酸或热浓硫酸氧化溶解。"""
    for conc in ({"HNO3": "稀"}, {"HNO3": "浓"}):
        prods = _first("Ag2S", "HNO3", concentration=conc)
        assert "S" in prods or "H2SO4" in prods, prods
        assert any(p.startswith("Ag") for p in prods), prods
    prods = _first("CuS", "HNO3", concentration={"HNO3": "浓"})
    assert "H2SO4" in prods or "S" in prods, prods


def test_multireactant_pairwise_fallback() -> None:
    """三反应物里没有氧化还原时，应按两两复分解/酸碱逐级推理。"""
    def _overall(reactants):
        r = engine.predict_many(reactants)
        assert r.can_react, (reactants, r.reason)
        assert not result_errors(r, engine.kb)
        br = r.branches[0]
        return set((br.overall or br.steps[-1]).product_dict())
    assert "CaCO3" in _overall(["CaCl2", "NaHCO3", "NaOH"])
    assert "BaCO3" in _overall(["BaCl2", "NaHCO3", "NaOH"])
    prods = _many(["NaAlO2", "CO2", "H2O"])
    assert "Al(OH)3" in prods, prods


def test_ionic_multireactant_aluminium_hydroxide_dissolution() -> None:
    prods = _many(["Al2O3", "NaOH", "H2O"])
    assert any("Al" in p and p != "Al2O3" for p in prods), prods


def test_multireactant_acidic_oxide_into_silicate() -> None:
    prods = _many(["Na2SiO3", "CO2", "H2O"])
    assert "H2SiO3" in prods, prods


def test_multireactant_feso4_oxidation() -> None:
    prods = _many(["FeSO4", "O2", "H2SO4"])
    assert "Fe2(SO4)3" in prods, prods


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
