# -*- coding: utf-8 -*-
"""留出集评估发现的三项化学错误的回归测试。

    python -X utf8 tests/test_holdout_regressions.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402

engine = ReactionEngine()


def _all_equations(result):
    for br in result.branches:
        for eq in br.steps + ([br.overall] if br.overall else []):
            yield eq


def _products(result) -> set[str]:
    out: set[str] = set()
    for eq in _all_equations(result):
        out |= set(eq.product_dict())
    return out


def test_h2s_fe3_does_not_reduce_sulfate() -> None:
    """稀溶液中 SO4^2- 是旁观离子：H2S + Fe2(SO4)3 = 2FeSO4 + S + H2SO4。"""
    r = engine.predict("H2S", "Fe2(SO4)3")
    assert r.can_react
    texts = [eq.text for eq in _all_equations(r)]
    assert "H2S + Fe2(SO4)3 = S↓ + 2FeSO4 + H2SO4" in texts \
        or any(eq.reactant_dict() == {"H2S": 1, "Fe2(SO4)3": 1}
               and eq.product_dict() == {"S": 1, "FeSO4": 2, "H2SO4": 1}
               for eq in _all_equations(r)), texts
    assert "SO2" not in _products(r)


def test_ammonia_strong_acid_no_hoh() -> None:
    for acid, salt in (("HCl", "NH4Cl"), ("HNO3", "NH4NO3"), ("H2SO4", "(NH4)2SO4")):
        r = engine.predict("NH3·H2O", acid)
        prods = _products(r)
        assert "HOH" not in prods, (acid, prods)
        assert prods == {salt, "H2O"}, (acid, prods)
        assert len(r.branches) == 1 and len(r.branches[0].steps) == 1


def test_hypochlorite_hcl_concentration() -> None:
    dilute = engine.predict("NaClO", "HCl", concentration={"HCl": "稀"})
    assert _products(dilute) == {"NaCl", "HClO"}
    conc = engine.predict("NaClO", "HCl", concentration={"HCl": "浓"})
    assert "Cl2" in _products(conc)
    # 未指定浓/稀时给出两个分支
    unspecified = engine.predict("NaClO", "HCl")
    assert unspecified.ambiguous or len(unspecified.branches) == 2
    assert {"Cl2", "HClO"} <= _products(unspecified)
    # 交换对称
    assert _products(engine.predict("HCl", "NaClO", concentration={"HCl": "稀"})) \
        == {"NaCl", "HClO"}
    # 其它钙盐同样适用
    assert _products(engine.predict("Ca(ClO)2", "HCl", concentration={"HCl": "稀"})) \
        == {"CaCl2", "HClO"}


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
