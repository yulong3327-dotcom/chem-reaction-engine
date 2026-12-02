# -*- coding: utf-8 -*-
"""严格不变量测试：守恒、交换对称、比例消歧、分解条件门控。

    python -X utf8 tests/test_strict_invariants.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "tests" / "data"
sys.path.insert(0, str(ROOT))

from chemengine import KnowledgeBase, ReactionEngine  # noqa: E402
from chemengine.validate import equation_errors, result_errors  # noqa: E402

engine = ReactionEngine()
kb = engine.kb

CONDITION_WORDS = ("通电", "电解", "光照", "见光", "放电", "撞击")


def _rows(path: Path, ncols: int):
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("ID"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) == ncols:
            yield parts


def _product_set(result) -> set[str]:
    prods: set[str] = set()
    for br in result.branches:
        if not br.reacts:
            continue
        for eq in br.steps + ([br.overall] if br.overall else []):
            prods |= set(eq.product_dict())
    return prods


# ---------------------------------------------------------------- 守恒
def test_all_dataset_equations_are_conserved() -> None:
    """A / J-A 所有返回结果的分步式、总式、净离子式都必须守恒。"""
    problems: list[str] = []
    for path, ncols in ((DATA_DIR / "标准测试集A.txt", 7), (DATA_DIR / "测试集J-A.txt", 7)):
        for parts in _rows(path, ncols):
            cid, a, b = parts[0], parts[1].replace("(g)", ""), parts[2].replace("(g)", "")
            for kw in _variants(parts[3], a, b):
                try:
                    r = engine.predict(a, b, **kw)
                except Exception as exc:  # noqa: BLE001
                    problems.append(f"{cid} {a}+{b} 异常 {exc}")
                    continue
                for err in result_errors(r, kb):
                    problems.append(f"{cid} {a}+{b}: {err}")
    assert not problems, "\n".join(problems[:20])


def test_all_special_entries_are_conserved() -> None:
    """知识库里每条手填系数的规则，正反顺序都必须守恒。"""
    problems: list[str] = []
    for s in kb.special_reactions:
        if not s.coeffs:
            continue
        pair = [f for f in s.reactants if f != "H2O"]
        if len(pair) < 2:
            continue
        a, b = pair[0], pair[1]
        kw = {}
        if s.temperature:
            kw["temperature"] = s.temperature[0]
        if s.concentration:
            kw["concentration"] = dict(s.concentration)
        if s.ratio:
            kw["ratio"] = s.ratio
        if len(pair) > 2:      # 三种及以上反应物：正反两种顺序走 predict_many
            for order in (pair, pair[::-1]):
                r = engine.predict_many(order, **{k: v for k, v in kw.items() if k != "ratio"})
                if not r.can_react:
                    problems.append(f"{s.id}: {'+'.join(order)} 未命中")
                    continue
                for err in result_errors(r, kb):
                    problems.append(f"{s.id} {'+'.join(order)}: {err}")
            continue
        for x, y in ((a, b), (b, a)):
            r = engine.predict(x, y, **kw)
            if not r.can_react:
                problems.append(f"{s.id}: {x}+{y} 未命中")
                continue
            for err in result_errors(r, kb):
                problems.append(f"{s.id} {x}+{y}: {err}")
    assert not problems, "\n".join(problems[:20])


# ---------------------------------------------------------------- 交换对称
def test_commutativity_on_datasets() -> None:
    """predict(A,B) 与 predict(B,A) 的反应判定与产物集合必须一致。"""
    problems: list[str] = []
    for path, ncols in ((DATA_DIR / "标准测试集A.txt", 7), (DATA_DIR / "测试集J-A.txt", 7)):
        for parts in _rows(path, ncols):
            cid, a, b = parts[0], parts[1].replace("(g)", ""), parts[2].replace("(g)", "")
            left = engine.predict(a, b)
            right = engine.predict(b, a)
            if left.can_react != right.can_react:
                problems.append(f"{cid} {a}+{b}: 可反应性不一致 "
                                f"{left.can_react} vs {right.can_react}")
                continue
            if not left.can_react:
                continue
            lp, rp = _product_set(left), _product_set(right)
            if lp != rp:
                problems.append(f"{cid} {a}+{b}: 产物不一致 {sorted(lp)} vs {sorted(rp)}")
    assert not problems, "\n".join(problems[:20])


# ---------------------------------------------------------------- 比例
def test_ratio_normalization_and_binding() -> None:
    """'6:2' 等价 '3:1'；交换反应物时比例随之翻转。"""
    cases = [
        (("NaOH", "H3PO4", "3:1"), ("H3PO4", "NaOH", "1:3")),
        (("NaOH", "H3PO4", "6:2"), ("H3PO4", "NaOH", "2:6")),
        (("CO2", "NaOH", "1:2"), ("NaOH", "CO2", "2:1")),
    ]
    for left, right in cases:
        l = engine.predict(left[0], left[1], ratio=left[2])
        r = engine.predict(right[0], right[1], ratio=right[2])
        assert l.can_react and r.can_react, f"{left} / {right} 应可反应"
        l_eq = l.branches[0].final_equation
        r_eq = r.branches[0].final_equation
        assert l_eq.product_dict() == r_eq.product_dict(), (
            f"{left} -> {l_eq.text} ; {right} -> {r_eq.text}")


def test_ratio_removes_ambiguity() -> None:
    """给出比例时必须唯一确定，不得返回多分支。"""
    for a, b, ratio, expected in [
        ("CO2", "NaOH", "1:2", {"Na2CO3": 1, "H2O": 1}),
        ("CO2", "NaOH", "1:1", {"NaHCO3": 1}),
        ("CO2", "NaOH", "2:4", {"Na2CO3": 1, "H2O": 1}),
        ("NaOH", "H3PO4", "1:1", {"NaH2PO4": 1, "H2O": 1}),
        ("NaOH", "H3PO4", "2:1", {"Na2HPO4": 1, "H2O": 2}),
        ("NaOH", "H3PO4", "3:1", {"Na3PO4": 1, "H2O": 3}),
        ("NaOH", "H3PO4", "6:2", {"Na3PO4": 1, "H2O": 3}),
        ("CO2", "Ca(OH)2", "2:1", {"Ca(HCO3)2": 1}),
    ]:
        r = engine.predict(a, b, ratio=ratio)
        assert r.can_react, f"{a}+{b} ratio={ratio} 应可反应"
        assert not r.ambiguous and len(r.branches) == 1, (
            f"{a}+{b} ratio={ratio} 仍有 {len(r.branches)} 个分支")
        got = r.branches[0].final_equation.product_dict()
        assert got == expected, f"{a}+{b} ratio={ratio} 期望 {expected} 实得 {got}"


# ---------------------------------------------------------------- 分解门控
def test_decomposition_condition_gate() -> None:
    assert engine.predict_decomposition("H2O", "常温").can_react is False
    inferred = engine.predict_decomposition("H2O")
    assert inferred.can_react and inferred.branches[0].assumed["反应条件"] == "通电"
    ok = engine.predict_decomposition("H2O", "常温", "通电")
    assert ok.can_react and "H2" in ok.branches[0].steps[0].product_dict()
    assert engine.predict_decomposition("HClO", "常温").can_react is False
    assert engine.predict_decomposition("HClO", None, "光照").can_react
    assert engine.predict_decomposition("CaCO3", "常温").can_react is False
    assert engine.predict_decomposition("CaCO3", "高温").can_react
    assert engine.predict_decomposition("KMnO4", "常温").can_react is False
    assert engine.predict_decomposition("KMnO4", "加热").can_react
    # 常温即分解的物种
    assert engine.predict_decomposition("H2CO3", "常温").can_react


# ---------------------------------------------------------------- 沉淀/中和漏判
def test_acid_salt_and_weak_acid_cases() -> None:
    r = engine.predict("NaHSO4", "Ba(OH)2")
    assert r.can_react
    prods = _product_set(r)
    assert "BaSO4" in prods, prods

    r2 = engine.predict("H3PO4", "Ca(OH)2")
    assert r2.can_react
    assert "Ca3(PO4)2" in _product_set(r2)

    r3 = engine.predict("H3SO4" if False else "H2SO3", "Ca(OH)2")
    assert r3.can_react


# ---------------------------------------------------------------- 辅助
def _variants(cond_text: str, a: str, b: str) -> list[dict]:
    """极简条件映射：只覆盖守恒检查需要的温度与浓度。"""
    temps = []
    for key in ("点燃", "高温", "加热", "常温"):
        if key in cond_text:
            temps.append(key)
    conc_variants: list[dict[str, str]] = [{}]
    for sub in (a, b):
        if sub in ("HNO3", "H2SO4", "HCl"):
            opts = []
            if "浓" in cond_text:
                opts.append({sub: "浓"})
            if "稀" in cond_text:
                opts.append({sub: "稀"})
            if opts:
                conc_variants = opts
    out = []
    for conc in conc_variants:
        for t in (temps or [None]):
            kw = {}
            if conc:
                kw["concentration"] = conc
            if t:
                kw["temperature"] = t
            out.append(kw)
    return out


if __name__ == "__main__":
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
        except AssertionError as exc:
            failed += 1
            print(f"FAIL  {name}\n{exc}\n")
        except Exception:
            failed += 1
            print(f"ERROR {name}")
            traceback.print_exc()
    print(f"\n{passed} passed, {failed} failed")
    sys.exit(1 if failed else 0)
