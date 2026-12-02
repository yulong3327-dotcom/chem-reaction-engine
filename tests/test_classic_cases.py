# -*- coding: utf-8 -*-
"""经典高考试题级用例回归测试（pytest）。

无 pytest 时可直接 `python tests/test_classic_cases.py` 运行（文件尾部的兜底 runner）。
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from chemengine import ReactionEngine, ReactionResult  # noqa: E402

engine = ReactionEngine()


def _only_branch(r: ReactionResult):
    assert r.can_react, r.reason
    assert len(r.branches) == 1, [b.assumed for b in r.branches]
    return r.branches[0]


# ----------------------------------------------------------------------
# 1. FeCl3 + KI：氧化还原优先于复分解（不得生成 FeI3）
def test_fecl3_ki_redox_over_metathesis() -> None:
    r = engine.predict("FeCl3", "KI")
    br = _only_branch(r)
    eq = br.steps[0]
    assert eq.tier == "redox"
    prods = eq.product_dict()
    assert prods == {"I2": 1, "FeCl2": 2, "KCl": 2}
    assert eq.reactant_dict() == {"FeCl3": 2, "KI": 2}
    assert eq.ionic_text is not None
    assert "2Fe3+" in eq.ionic_text and "I2" in eq.ionic_text
    assert "FeI3" not in eq.text


# 2. BaCl2 + Na2SO4：常规复分解沉淀
def test_bacl2_na2so4_precipitate() -> None:
    r = engine.predict("BaCl2", "Na2SO4")
    eq = _only_branch(r).steps[0]
    assert eq.tier == "metathesis"
    assert eq.reactant_dict() == {"BaCl2": 1, "Na2SO4": 1}
    assert eq.product_dict() == {"BaSO4": 1, "NaCl": 2}
    assert "BaSO4↓" in eq.text
    assert eq.ionic_text == "Ba2+ + SO4^2- = BaSO4↓"


# 3a. AlCl3 + 少量NaOH：只到 Al(OH)3
def test_alcl3_naoh_little() -> None:
    r = engine.predict("AlCl3", "NaOH", amounts={"NaOH": "少量"})
    br = _only_branch(r)
    assert len(br.steps) == 1
    eq = br.steps[0]
    assert eq.product_dict() == {"Al(OH)3": 1, "NaCl": 3}
    assert eq.ionic_text == "Al3+ + 3OH- = Al(OH)3↓"


# 3b. AlCl3 + 过量NaOH：两步链式，总式 Al3+ + 4OH- -> [Al(OH)4]-
def test_alcl3_naoh_excess_chain() -> None:
    r = engine.predict("AlCl3", "NaOH", amounts={"NaOH": "过量"})
    br = _only_branch(r)
    assert len(br.steps) == 2
    assert br.steps[1].tier == "amphoteric"
    assert br.overall is not None
    assert br.overall.reactant_dict() == {"AlCl3": 1, "NaOH": 4}
    assert br.overall.product_dict() == {"NaCl": 3, "Na[Al(OH)4]": 1}
    assert br.overall.ionic_text == "Al3+ + 4OH- = [Al(OH)4]-"


# 4a. 少量CO2 + Ca(OH)2 -> CaCO3
def test_co2_caoh2_little() -> None:
    r = engine.predict("CO2", "Ca(OH)2", amounts={"CO2": "少量"})
    br = _only_branch(r)
    assert len(br.steps) == 1
    assert br.steps[0].product_dict() == {"CaCO3": 1, "H2O": 1}
    assert "CaCO3↓" in br.steps[0].text


# 4b. 过量CO2 -> Ca(HCO3)2，总离子式 CO2 + OH- = HCO3-
def test_co2_caoh2_excess() -> None:
    r = engine.predict("CO2", "Ca(OH)2", amounts={"CO2": "过量"})
    br = _only_branch(r)
    assert len(br.steps) == 2
    assert br.overall is not None
    assert br.overall.reactant_dict() == {"CO2": 2, "Ca(OH)2": 1}
    assert br.overall.product_dict() == {"Ca(HCO3)2": 1}
    assert br.overall.ionic_text == "CO2 + OH- = HCO3-"


# 4c. 未指定用量 -> 歧义，输出两个分支
def test_co2_caoh2_ambiguous_branches() -> None:
    r = engine.predict("CO2", "Ca(OH)2")
    assert r.can_react and r.ambiguous
    assert len(r.branches) == 2
    step_counts = sorted(len(b.steps) for b in r.branches)
    assert step_counts == [1, 2]
    excess_br = next(b for b in r.branches if len(b.steps) == 2)
    assert excess_br.assumed.get("CO2") == "过量"


# 5a. Cu + 浓HNO3 -> NO2
def test_cu_hno3_concentrated() -> None:
    r = engine.predict("Cu", "HNO3", concentration={"HNO3": "浓"})
    eq = _only_branch(r).steps[0]
    assert eq.tier == "special"
    assert eq.reactant_dict() == {"Cu": 1, "HNO3": 4}
    assert eq.product_dict() == {"Cu(NO3)2": 1, "NO2": 2, "H2O": 2}


# 5b. Cu + 稀HNO3 -> NO（3Cu + 8HNO3）
def test_cu_hno3_dilute() -> None:
    r = engine.predict("Cu", "HNO3", concentration={"HNO3": "稀"})
    eq = _only_branch(r).steps[0]
    assert eq.reactant_dict() == {"Cu": 3, "HNO3": 8}
    assert eq.product_dict() == {"Cu(NO3)2": 3, "NO": 2, "H2O": 4}
    assert eq.ionic_text == "3Cu + 8H+ + 2NO3- = 3Cu2+ + 2NO↑ + 4H2O"


# 5c. 浓/稀未指定 -> 双分支歧义
def test_cu_hno3_unspecified_branches() -> None:
    r = engine.predict("Cu", "HNO3")
    assert r.can_react and r.ambiguous and len(r.branches) == 2
    assumed = {b.assumed.get("HNO3") for b in r.branches}
    assert assumed == {"浓", "稀"}


# 6. Al2(SO4)3 + NaHCO3：完全双水解
def test_al2so43_nahco3_double_hydrolysis() -> None:
    r = engine.predict("Al2(SO4)3", "NaHCO3")
    eq = _only_branch(r).steps[0]
    assert eq.tier == "double_hydrolysis"
    assert eq.reactant_dict() == {"Al2(SO4)3": 1, "NaHCO3": 6}
    assert eq.product_dict() == {"Al(OH)3": 2, "CO2": 6, "Na2SO4": 3}
    assert eq.ionic_text == "Al3+ + 3HCO3- = Al(OH)3↓ + 3CO2↑"


# 7. NaCl + KNO3：不反应
def test_nacl_kno3_no_reaction() -> None:
    r = engine.predict("NaCl", "KNO3")
    assert r.can_react is False
    assert "共存" in r.reason or "无" in r.reason


# 8. Fe + FeCl3：归中反应
def test_fe_fecl3_comproportionation() -> None:
    r = engine.predict("Fe", "FeCl3")
    eq = _only_branch(r).steps[0]
    assert eq.tier == "redox"
    assert eq.reactant_dict() == {"Fe": 1, "FeCl3": 2}
    assert eq.product_dict() == {"FeCl2": 3}
    assert eq.ionic_text == "Fe + 2Fe3+ = 3Fe2+"


# ----------------------------------------------------------------------
# 附加覆盖：特例表 / 温度分叉 / 钝化 / 解析器 / 配平器
def test_na_h2o_special() -> None:
    r = engine.predict("Na", "H2O")
    eq = _only_branch(r).steps[0]
    assert eq.reactant_dict() == {"Na": 2, "H2O": 2}
    assert eq.product_dict() == {"NaOH": 2, "H2": 1}


def test_al_naoh_special() -> None:
    r = engine.predict("Al", "NaOH")
    eq = _only_branch(r).steps[0]
    assert eq.product_dict() == {"Na[Al(OH)4]": 2, "H2": 3}
    assert eq.reactant_dict() == {"Al": 2, "NaOH": 2, "H2O": 6}


def test_cl2_naoh_temperature_fork() -> None:
    cold = engine.predict("Cl2", "NaOH").branches[0].steps[0]
    assert cold.product_dict() == {"NaCl": 1, "NaClO": 1, "H2O": 1}
    hot = engine.predict("Cl2", "NaOH", temperature="加热").branches[0].steps[0]
    assert hot.product_dict() == {"NaCl": 5, "NaClO3": 1, "H2O": 3}


def test_fe_hno3_passivation() -> None:
    r = engine.predict("Fe", "HNO3", temperature="常温", concentration={"HNO3": "浓"})
    assert r.can_react is False
    assert "钝化" in r.reason


def test_inline_markers() -> None:
    """支持 '浓HNO3'、'过量NaOH' 内联写法。"""
    r = engine.predict("Cu", "浓HNO3")
    eq = _only_branch(r).steps[0]
    assert eq.product_dict()["NO2"] == 2
    r2 = engine.predict("AlCl3", "过量NaOH")
    assert r2.branches[0].overall is not None


def test_formula_parser() -> None:
    from chemengine import parse_formula
    assert parse_formula("Al2(SO4)3") == {"Al": 2, "S": 3, "O": 12}
    assert parse_formula("Na[Al(OH)4]") == {"Na": 1, "Al": 1, "O": 4, "H": 4}
    assert parse_formula("CuSO4·5H2O") == {"Cu": 1, "S": 1, "O": 9, "H": 10}


def test_ion_split() -> None:
    sub = engine.parser.parse("Fe(NO3)3")
    assert sub.cation is not None and sub.cation.formula == "Fe3+"
    assert sub.anion is not None and sub.anion.formula == "NO3-"
    assert sub.category == "salt"


def test_balancer_standalone() -> None:
    from chemengine.balancer import balance
    r, p = balance(["Fe", "O2"], ["Fe3O4"], allow_water=False)
    assert dict((f, c) for c, f in r) == {"Fe": 3, "O2": 2}
    assert dict((f, c) for c, f in p) == {"Fe3O4": 1}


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
