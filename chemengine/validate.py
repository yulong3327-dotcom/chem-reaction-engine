# -*- coding: utf-8 -*-
"""方程式硬校验：原子守恒、电荷守恒。

供引擎出口断言与测试套件共用；任何不守恒的方程式都应视为错误结果。
"""
from __future__ import annotations

import re
from collections import Counter

from .knowledge import KnowledgeBase
from .models import Equation
from .parser import parse_formula

_TERM = re.compile(r"^\s*(\d*)\s*(.+?)\s*$")


def split_side(side: str) -> list[tuple[int, str]]:
    """'2Fe3+ + 2I-' -> [(2,'Fe3+'), (2,'I-')]。"""
    out: list[tuple[int, str]] = []
    for raw in re.split(r"\s+\+\s+", side.strip()):
        term = raw.strip().replace("↑", "").replace("↓", "")
        if not term:
            continue
        m = _TERM.match(term)
        if not m:
            continue
        coef = int(m.group(1)) if m.group(1) else 1
        out.append((coef, m.group(2).strip()))
    return out


def _atom_charge(formula: str, kb: KnowledgeBase) -> tuple[Counter, int]:
    ion = kb.ions.get(formula)
    if ion is not None:
        return Counter(ion.composition), ion.charge
    return Counter(parse_formula(formula)), 0


def balance_errors(
    lhs: list[tuple[int, str]], rhs: list[tuple[int, str]], kb: KnowledgeBase
) -> list[str]:
    # 不能用 Counter 的 -= / +=：Counter 会丢弃 0 与负值，产物侧新增的原子
    # 恰恰表现为负差值，会被静默吞掉（H2 = H2O 曾因此被判为守恒）。
    diff: dict[str, float] = {}
    charge = 0
    for coef, f in lhs:
        a, c = _atom_charge(f, kb)
        for el, n in a.items():
            diff[el] = diff.get(el, 0) + n * coef
        charge += c * coef
    for coef, f in rhs:
        a, c = _atom_charge(f, kb)
        for el, n in a.items():
            diff[el] = diff.get(el, 0) - n * coef
        charge -= c * coef
    errs = [f"{el} 偏差 {v:+g}" for el, v in diff.items() if v]
    if charge:
        errs.append(f"电荷偏差 {charge}")
    return errs


def equation_errors(eq: Equation | None, kb: KnowledgeBase) -> list[str]:
    """返回该方程式的所有守恒错误；空列表表示通过。"""
    if eq is None:
        return []
    errs: list[str] = []
    mol = balance_errors(eq.reactants, eq.products, kb)
    errs.extend(f"分子式: {e}" for e in mol)
    if eq.ionic_text:
        text = eq.ionic_text.replace("=", " = ")
        parts = [p for p in text.split("=") if p.strip()]
        if len(parts) == 2:
            errs.extend(
                f"离子式: {e}"
                for e in balance_errors(split_side(parts[0]), split_side(parts[1]), kb)
            )
        else:
            errs.append("离子式: 无法解析")
    return errs


def result_errors(result, kb: KnowledgeBase) -> list[str]:
    """遍历结果的所有分支、所有分步与总方程式。"""
    errs: list[str] = []
    for bi, br in enumerate(result.branches, 1):
        for si, step in enumerate(br.steps, 1):
            errs.extend(f"分支{bi}步骤{si} {e}" for e in equation_errors(step, kb))
        if br.overall is not None:
            errs.extend(f"分支{bi}总式 {e}" for e in equation_errors(br.overall, kb))
    return errs
