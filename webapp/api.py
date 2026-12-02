"""本地服务器和浏览器共用的预测接口。"""
from __future__ import annotations

import json
import re
from collections import Counter
from fractions import Fraction

from chemengine import ReactionEngine, __version__
from chemengine.models import Condition, Equation, ReactionResult
from chemengine.parser import parse_formula, strip_inline_markers

engine = ReactionEngine()

EXAMPLES = [
    {"label": "FeCl₃ + KI", "a": "FeCl3", "b": "KI", "tag": "氧化还原优先"},
    {"label": "BaCl₂ + Na₂SO₄", "a": "BaCl2", "b": "Na2SO4", "tag": "沉淀"},
    {"label": "AlCl₃ + 过量 NaOH", "a": "AlCl3", "b": "NaOH", "tag": "两性",
     "amounts": {"NaOH": "过量"}},
    {"label": "CO₂ + 少量 Ca(OH)₂", "a": "CO2", "b": "Ca(OH)2", "tag": "过量分支",
     "amounts": {"CO2": "少量"}},
    {"label": "Cu + 浓 HNO₃", "a": "Cu", "b": "HNO3", "tag": "浓度分支",
     "concentration": {"HNO3": "浓"}},
    {"label": "Cu + 稀 HNO₃", "a": "Cu", "b": "HNO3", "tag": "浓度分支",
     "concentration": {"HNO3": "稀"}},
    {"label": "Al₂(SO₄)₃ + NaHCO₃", "a": "Al2(SO4)3", "b": "NaHCO3", "tag": "双水解"},
    {"label": "NaCl + KNO₃", "a": "NaCl", "b": "KNO3", "tag": "不反应"},
    {"label": "Fe + FeCl₃", "a": "Fe", "b": "FeCl3", "tag": "归中"},
    {"label": "Cl₂ + NaOH（加热）", "a": "Cl2", "b": "NaOH", "tag": "温度分支",
     "temperature": "加热"},
    {"label": "Fe₂O₃ + CO（高温）", "a": "Fe2O3", "b": "CO", "tag": "冶炼",
     "temperature": "高温"},
    {"label": "KMnO₄ + 浓 HCl", "a": "KMnO4", "b": "HCl", "tag": "一物多用",
     "concentration": {"HCl": "浓"}},
    {"label": "Na + CuSO₄ 溶液", "a": "Na", "b": "CuSO4", "tag": "先与水反应"},
    {"label": "H₂S + KMnO₄ + H₂SO₄", "a": "H2S", "b": "KMnO4", "c": "H2SO4",
     "tag": "多反应物"},
]

DECOMPOSE_EXAMPLES = [
    {"label": "KMnO₄ 加热", "formula": "KMnO4", "temperature": "加热"},
    {"label": "CaCO₃ 高温", "formula": "CaCO3", "temperature": "高温"},
    {"label": "NaHCO₃ 加热", "formula": "NaHCO3", "temperature": "加热"},
    {"label": "H₂O 电解", "formula": "H2O", "condition": "通电"},
    {"label": "CuSO₄·5H₂O 加热", "formula": "CuSO4·5H2O", "temperature": "加热"},
]


# ---------------------------------------------------------------- 序列化
def _eq(eq: Equation, include_products: bool) -> dict:
    out = {
        "text": eq.text,
        "ionic": eq.ionic_text,
        "notes": eq.notes,
        "tier": eq.tier,
        "label": eq.condition_label,
    }
    if include_products:
        out["products"] = [{"coefficient": coefficient, "formula": formula}
                           for coefficient, formula in eq.products]
    return out


def _result(r: ReactionResult, *, include_products: bool = False) -> dict:
    branches = []
    for br in r.branches:
        branches.append({
            "reacts": br.reacts,
            "assumed": br.assumed,
            "description": br.description,
            "spectators": br.spectators,
            "unresolved": br.unresolved,
            "confirmed_no_reaction": br.confirmed_no_reaction,
            "steps": [_eq(e, include_products) for e in br.steps],
            "overall": _eq(br.overall, include_products) if br.overall else None,
        })
    return {
        "can_react": r.can_react,
        "status": r.status,
        "reason": r.reason,
        "ambiguous": r.ambiguous,
        "branches": branches,
    }


def _text(value) -> str:
    """请求字段一律按字符串处理：数字、列表等非字符串不该让引擎抛 AttributeError。"""
    if value is None:
        return ""
    if isinstance(value, str):
        return value.strip()
    raise ValueError(f"字段应为字符串，收到 {type(value).__name__}")


RATIO_RE = re.compile(r"^\s*[0-9]+\s*:\s*[0-9]+\s*$")
SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉（）", "0123456789()")
ION_SUFFIX_RE = re.compile(r"[+＋\-−－⁺⁻]\s*(?:\((?:aq|s|l|g)\)|(?:水)?溶液)?$")


def predict_products(payload: dict) -> dict:
    """Use one material list for qualitative predictions and aqueous batches."""
    try:
        if not isinstance(payload, dict):
            raise ValueError("请求应为 JSON 对象")
        materials = payload.get("materials")
        if not isinstance(materials, list) or not materials:
            raise ValueError("请至少填写一种物质")
        rows = []
        for index, material in enumerate(materials, 1):
            if not isinstance(material, dict):
                raise ValueError(f"第 {index} 行投料应为对象")
            phase = _text(material.get("phase"))
            formula = _text(material.get("formula")).translate(SUBSCRIPTS).lstrip("_＿").lstrip()
            if phase == "water":
                if formula and formula not in {"H2O", "H2O(l)"}:
                    raise ValueError(f"第 {index} 行纯水的化学式应为 H2O")
                formula = "H2O"
            if not formula:
                raise ValueError(f"请填写第 {index} 行的化学式")
            if ION_SUFFIX_RE.search(formula):
                raise ValueError(f"第 {index} 行暂不支持直接输入离子。请填写提供该离子的试剂，例如用 AgNO₃ 提供 Ag⁺。")
            rows.append({**material, "formula": formula, "phase": phase})

        mode = _text(payload.get("mode"))
        if mode not in {"", "qualitative", "aqueous"}:
            raise ValueError("mode 应为 qualitative 或 aqueous")
        quantity_fields = ("volume_mL", "concentration_mol_L", "amount_mmol")
        has_quantities = any(
            row["phase"] or any(row.get(field) is not None for field in quantity_fields)
            for row in rows
        )
        if mode == "qualitative" and has_quantities:
            raise ValueError("含投料量的请求请选择水溶液定量模拟")
        if mode == "aqueous" or has_quantities:
            result = _predict_aqueous_rows(rows, payload)
            mode = "aqueous"
        else:
            result = _predict_qualitative_rows(rows, payload)
            mode = "qualitative"
        return {**result, "engine_version": __version__, "mode": mode}
    except ValueError as exc:
        return {"error": str(exc)}


def _predict_qualitative_rows(rows: list[dict], payload: dict) -> dict:
    formulas = [row["formula"] for row in rows]
    temperature = _text(payload.get("temperature")) or None
    condition = _text(payload.get("condition")) or None
    ratio = _text(payload.get("ratio"))
    parts = ratio.split(":") if ratio else []
    if parts and (len(rows) < 2 or len(parts) != len(rows)
                  or any(not re.fullmatch(r"[0-9]+", part.strip()) or int(part) == 0 for part in parts)):
        raise ValueError(f"物质的量比须按填写顺序提供 {len(rows)} 个正整数（至少两种物质）")
    if len(rows) == 1:
        parse_formula(strip_inline_markers(formulas[0], Condition()))
        result = engine.predict_decomposition(
            formulas[0], temperature, condition,
            medium=_text(payload.get("medium")) or None,
            concentration=_text(rows[0].get("concentration")) or None,
        )
    else:
        concentration = {}
        amounts = {}
        for row in rows:
            strength = _text(row.get("concentration"))
            amount = _text(row.get("amount"))
            if strength:
                if strength not in {"浓", "稀", "极稀"}:
                    raise ValueError("浓度描述应为浓、稀或极稀")
                concentration[row["formula"]] = strength
            if amount:
                if amount not in {"过量", "少量", "等物质的量"}:
                    raise ValueError("用量描述应为过量、少量或等物质的量")
                amounts[row["formula"]] = amount
        result = engine.predict_many(
            formulas, temperature=temperature, medium=_text(payload.get("medium")) or None,
            concentration=concentration or None, amounts=amounts or None,
            ratio=ratio if ratio and len(rows) == 2 else None,
        )
    output = _result(result, include_products=True)
    if len(parts) > 2 and result.can_react:
        _describe_limiting_reactants(output, result, formulas, [int(part) for part in parts])
    return output


def _describe_limiting_reactants(
    output: dict, result: ReactionResult, formulas: list[str], amounts: list[int]
) -> None:
    """Assess the submitted mole ratio against the predicted net stoichiometry."""
    inventory = Counter()
    for formula, amount in zip(formulas, amounts):
        canonical = engine.parser.canonical(strip_inline_markers(formula, Condition()))
        inventory[canonical] += amount
    ratio_label = ":".join(map(str, amounts))
    for branch, serialized in zip(result.branches, output["branches"]):
        if not branch.reacts:
            continue
        equation = branch.overall or (branch.steps[0] if len(branch.steps) == 1 else None)
        if equation is None:
            serialized["ratio_note"] = f"投料比 {ratio_label}。此分支没有总方程式，无法比较限量物质。"
            continue
        capacities = {
            formula: Fraction(inventory[formula], coefficient)
            for formula, coefficient in equation.reactant_dict().items() if formula in inventory
        }
        if capacities:
            extent = min(capacities.values())
            limiting = [formula for formula, capacity in capacities.items() if capacity == extent]
            serialized["stoichiometry"] = {"limiting": limiting}


def _predict_aqueous_rows(rows: list[dict], payload: dict) -> dict:
    solutions = []
    solids = []
    for index, row in enumerate(rows, 1):
        phase = row["phase"]
        if phase == "solid":
            solids.append({"species": row["formula"], "amount_mmol": row.get("amount_mmol")})
        elif phase == "solution":
            solutions.append({"volume_mL": row.get("volume_mL"), "solutes": [
                {"formula": row["formula"], "concentration_mol_L": row.get("concentration_mol_L")}
            ]})
        elif phase == "water":
            solutions.append({"volume_mL": row.get("volume_mL"), "solutes": []})
        else:
            raise ValueError(f"请选择第 {index} 行的投料形态（水溶液、固体或纯水）")
    return engine.simulate_aqueous({
        "solutions": solutions, "solids": solids, "environment": payload.get("environment", {}),
    }).to_dict()


def predict(p: dict) -> dict:
    try:
        return _predict(p)
    except ValueError as exc:      # 字段类型/格式不对：返回可读错误，不抛给调用方
        return {"error": str(exc)}


def _predict(p: dict) -> dict:
    a = _text(p.get("a"))
    b = _text(p.get("b"))
    if not a or not b:
        return {"error": "请填写两种反应物"}
    extra = [_text(x) for x in (p.get("extra") or []) if _text(x)]
    concentration = {}
    for sub, val in (p.get("concentration") or {}).items():
        sub = _text(sub)
        if sub and val in ("浓", "稀"):
            concentration[sub] = val
    amounts = {}
    for sub, val in (p.get("amounts") or {}).items():
        sub = _text(sub)
        if sub and val in ("过量", "少量"):
            amounts[sub] = val
    ratio = _text(p.get("ratio"))
    if ratio and not RATIO_RE.match(ratio):
        # 形如 "2:" 的半截比例不能静默吞掉：它会让条件分支失效
        return {"error": f"计量比格式应为 整数:整数 ，收到 {ratio!r}"}
    temperature = _text(p.get("temperature")) or None
    medium = _text(p.get("medium")) or None
    if extra:
        # 三种及以上反应物：温度、介质、浓度、用量与计量比都要传下去，
        # 否则网页上填的用量在多反应物分支里会被静默丢弃。
        r = engine.predict_many(
            [a, b, *extra],
            temperature=temperature,
            medium=medium,
            concentration=concentration or None,
            amounts=amounts or None,
            ratio=ratio or None,
        )
    else:
        r = engine.predict(
            a, b,
            temperature=temperature,
            medium=medium,
            concentration=concentration or None,
            amounts=amounts or None,
            ratio=ratio or None,
        )
    out = _result(r)
    out["query"] = {"a": a, "b": b, "extra": extra}
    return out


def decompose(p: dict) -> dict:
    formula = (p.get("formula") or "").strip()
    if not formula:
        return {"error": "请填写物质"}
    r = engine.predict_decomposition(
        formula,
        (p.get("temperature") or "").strip() or None,
        (p.get("condition") or "").strip() or None,
        medium=_text(p.get("medium")) or None,
        concentration=_text(p.get("concentration")) or None,
    )
    out = _result(r)
    out["query"] = {"formula": formula}
    return out


def simulate_aqueous(p: dict) -> dict:
    try:
        return engine.simulate_aqueous(p).to_dict()
    except ValueError as exc:
        return {"error": str(exc)}


def examples() -> dict:
    return {"reactions": EXAMPLES, "decompose": DECOMPOSE_EXAMPLES, "engine_version": __version__}


def browser_request(route: str, payload_json: str) -> str:
    try:
        if route == "examples":
            result = examples()
        else:
            endpoint = {"predict": predict, "decompose": decompose,
                        "simulate_aqueous": simulate_aqueous, "predict_products": predict_products}[route]
            result = endpoint(json.loads(payload_json))
    except Exception as exc:
        result = {"error": f"{type(exc).__name__}: {exc}"}
    return json.dumps(result, ensure_ascii=False)
