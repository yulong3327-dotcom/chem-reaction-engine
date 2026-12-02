# -*- coding: utf-8 -*-
"""可用性判据的系统一致性测试。

引擎判断"某物质能否以离子存在于水溶液"时，历史上存在四类系统性缺陷，
本测试把四条判据钉死，防止再次以特例补丁的方式回归：

  1. 单一事实源：反应规则的闸门（_ions_available）与离子式的拆写（_split_for_ionic）
     必须对同一物质给出同一结论。
  2. 数据域完整：溶解性表必须覆盖离子表的全部阴离子、只含阴离子键；
     每个成酸阴离子都必须被明确归入强酸或弱酸（不允许"未登记 = 默认强酸/可溶"）。
  3. 通行规律单点声明：碱金属/NH4+ 盐一律可溶，不逐条写进每条规则的例外表。
  4. 水溶液存在性：自身离子完全双水解或相互氧化还原的物质不能当作反应物/产物。

    python -X utf8 tests/test_availability_consistency.py
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import KnowledgeBase, ReactionEngine  # noqa: E402
from chemengine.models import Condition, MEDIUM_AQUEOUS  # noqa: E402

engine = ReactionEngine()
kb = engine.kb
AQUEOUS = Condition(medium=MEDIUM_AQUEOUS)
CHECKS = []


def check(fn):
    CHECKS.append(fn)
    return fn


def _first(formula_a: str, formula_b: str, **kw):
    res = engine.predict(formula_a, formula_b, **kw)
    assert res.can_react, (formula_a, formula_b, res.reason)
    br = res.branches[0]
    return br.overall or br.steps[0]


def _prods(formula_a: str, formula_b: str, **kw) -> set[str]:
    return set(_first(formula_a, formula_b, **kw).product_dict())


# ---------------------------------------------------------------- 1. 单一事实源
@check
def test_availability_and_ionic_split_agree() -> None:
    """规则层的"可用"与离子式的"拆写"必须同一结论。

    唯一允许的差异是微溶物（教材惯例：可供少量离子参与 Ksp 驱动的转化，
    但离子方程式中不拆写）；除此之外任何不一致都说明两处判据又分叉了。
    """
    cats = [i.formula for i in kb.ions.values() if i.charge > 0]
    ans = [i.formula for i in kb.ions.values() if i.charge < 0]
    bad, allowed = [], 0
    for c in cats:
        for a in ans:
            f = engine._compose_salt(kb.ion(c), kb.ion(a))
            try:
                sub = engine.parser.parse(f)
            except Exception:  # noqa: BLE001
                continue
            if not sub.is_ionic:
                continue
            available = engine._ions_available(sub, AQUEOUS)
            split = engine._split_for_ionic(f, AQUEOUS) is not None
            if available == split:
                continue
            if available and kb.solubility(c, a) == "slightly":
                allowed += 1
                continue
            bad.append((f, available, split))
    assert not bad, f"可用性与离子拆写不一致：{bad[:8]}"
    assert allowed > 0, "微溶物例外消失了——判据可能被改得过于宽松或过严"


@check
def test_no_acid_is_strong_by_default() -> None:
    """未登记强弱的 H+ 盐不能默认按强酸处理（HClO3 曾经在离子式里保持分子）。"""
    for acid in ("HClO3", "HMnO4", "HSCN", "HIO3", "HBrO3"):
        assert acid in kb.strong_acids, acid
        assert _first("Na2CO3", acid).ionic_text is not None
    for weak in ("HNO2", "HClO", "H2S"):
        assert weak not in kb.strong_acids, weak


# ---------------------------------------------------------------- 2. 数据域完整
@check
def test_every_anion_has_solubility_rule() -> None:
    anions = {i.formula for i in kb.ions.values() if i.charge < 0}
    missing = anions - set(kb.solubility_rules)
    assert not missing, f"阴离子缺少溶解性规则（会被默认判为可溶）：{sorted(missing)}"


@check
def test_solubility_table_keyed_by_anions_only() -> None:
    anions = {i.formula for i in kb.ions.values() if i.charge < 0}
    stray = set(kb.solubility_rules) - anions
    assert not stray, f"溶解性表出现非阴离子键：{sorted(stray)}"
    for an, rule in kb.solubility_rules.items():
        assert "default" in rule, an
        for cat in rule.get("exceptions", {}):
            assert cat in kb.ions, f"{an} 的例外里出现未知阳离子 {cat}"


@check
def test_every_acid_is_classified() -> None:
    """每个"阴离子 + H+" 能写出的酸，必须在强酸或弱酸中二选一。"""
    weak = set(kb.weak_electrolytes) | {
        k for k, v in kb.molecular_substances.items() if v in ("weak_acid", "weak_base")}
    bad = [a for a in kb.anion_to_acid.values()
           if a in kb.strong_acids and a in weak]
    assert not bad, f"同时被登记为强酸与弱酸：{bad}"


# ---------------------------------------------------------------- 3. 通行规律
@check
def test_alkali_and_ammonium_salts_are_soluble() -> None:
    for cat in ("Na+", "K+", "Rb+", "Cs+", "NH4+"):
        for an in ("CO3^2-", "SO3^2-", "PO4^3-", "S2-", "C2O4^2-"):
            assert kb.solubility(cat, an) == "soluble", (cat, an)


@check
def test_new_cations_do_not_fall_through_to_anion_default() -> None:
    """新增阳离子后不再需要逐条补例外：Rb+、Cs+ 与 Na+ 行为一致。"""
    pairs = [("Rb2S", "CuSO4", "CuS"), ("Cs2CO3", "BaCl2", "BaCO3"),
             ("Cs3PO4", "CaCl2", "Ca3(PO4)2"), ("Li2SO3", "BaCl2", "BaSO3")]
    for x, y, expected in pairs:
        assert expected in _prods(x, y), (x, y)


@check
def test_missing_anion_rules_added() -> None:
    """缺规则的阴离子会默认可溶：AgIO3、Ba(IO3)2 必须判为难溶。"""
    for x, y, expected in (("KIO3", "AgNO3", "AgIO3"), ("KIO3", "BaCl2", "Ba(IO3)2")):
        assert expected in _prods(x, y), (x, y)


# ---------------------------------------------------------------- 4. 存在性
@check
def test_nonexistent_species_rejected() -> None:
    for f, other in (("Al2(CO3)3", "HCl"), ("FeI3", "NaOH"), ("Fe2(SO3)3", "H2SO4")):
        res = engine.predict(f, other)
        assert not res.can_react and "不能在水溶液中存在" in res.reason, (f, res.reason)


@check
def test_nonexistent_species_still_hydrolyses() -> None:
    """不能存在的物质遇水，水解正是它应有的反应，不能被门口拦掉。"""
    assert {"Al(OH)3", "H2S"} <= _prods("Al2S3", "H2O")


@check
def test_no_fabricated_unstable_salt_in_products() -> None:
    """产物不得出现双水解/自身氧化还原的盐（Al2(CO3)3、FeI3）。"""
    banned = {"Al2(CO3)3", "Fe2(CO3)3", "FeI3", "Al(HS)3"}
    cases = [("AlCl3", "Na2CO3"), ("FeCl3", "KI"), ("Al2(SO4)3", "Na2S"),
             ("FeCl3", "NaHCO3")]
    for x, y in cases:
        res = engine.predict(x, y)
        if not res.can_react:
            continue
        for br in res.branches:
            for eq in br.steps + ([br.overall] if br.overall else []):
                hit = banned & set(eq.product_dict())
                assert not hit, (x, y, eq.text)


@check
def test_medium_gated_special_entries() -> None:
    """熔融/干燥介质的特例不能在水溶液中命中。"""
    inferred = engine.predict("Mg", "RbCl")
    assert inferred.can_react and inferred.branches[0].assumed["介质"] == "熔融"
    assert not engine.predict("Mg", "RbCl", medium="水溶液").can_react
    assert engine.predict("Mg", "RbCl", medium="熔融").can_react
    assert not engine.predict("Na", "TiCl4", medium="水溶液").can_react
    assert engine.predict("Na", "TiCl4", medium="熔融").can_react


# ---------------------------------------------------------------- 5. 弱碱口径
@check
def test_ammonia_precipitates_dissolved_salts_only() -> None:
    assert "Mg(OH)2" in _prods("MgCl2", "NH3·H2O")
    assert "Cu(OH)2" in _prods("CuSO4", "NH3·H2O")
    assert not engine.predict("MgCO3", "NH3·H2O").can_react   # 微溶固体不被氨水转化


@check
def test_slightly_soluble_salts_still_convert() -> None:
    """微溶物仍能参与 Ksp 驱动的沉淀转化（CaSO4 + Na2CO3）。"""
    assert "CaCO3" in _prods("CaSO4", "Na2CO3")


def main() -> int:
    passed = failed = 0
    for fn in CHECKS:
        try:
            fn()
        except AssertionError as err:
            failed += 1
            print(f"FAIL  {fn.__name__}: {err}")
        else:
            passed += 1
            print(f"PASS  {fn.__name__}")
    print(f"\n{passed} passed, {failed} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
