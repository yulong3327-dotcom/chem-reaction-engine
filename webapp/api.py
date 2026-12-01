"""本地服务器和浏览器共用的预测接口。"""
from __future__ import annotations

import json

from chemengine import ReactionEngine
from chemengine.models import Equation, ReactionResult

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
def _eq(eq: Equation) -> dict:
    return {
        "text": eq.text,
        "ionic": eq.ionic_text,
        "notes": eq.notes,
        "tier": eq.tier,
        "label": eq.condition_label,
    }


def _result(r: ReactionResult) -> dict:
    branches = []
    for br in r.branches:
        branches.append({
            "reacts": br.reacts,
            "assumed": br.assumed,
            "description": br.description,
            "steps": [_eq(e) for e in br.steps],
            "overall": _eq(br.overall) if br.overall else None,
        })
    return {
        "can_react": r.can_react,
        "reason": r.reason,
        "ambiguous": r.ambiguous,
        "branches": branches,
    }


def predict(p: dict) -> dict:
    a = (p.get("a") or "").strip()
    b = (p.get("b") or "").strip()
    if not a or not b:
        return {"error": "请填写两种反应物"}
    extra = [x.strip() for x in (p.get("extra") or []) if x and x.strip()]
    concentration = {}
    for sub, val in (p.get("concentration") or {}).items():
        sub = (sub or "").strip()
        if sub and val in ("浓", "稀"):
            concentration[sub] = val
    amounts = {}
    for sub, val in (p.get("amounts") or {}).items():
        sub = (sub or "").strip()
        if sub and val in ("过量", "少量"):
            amounts[sub] = val
    if extra:
        # 三种及以上反应物：用量/比例不参与，只传温度、介质与浓度
        r = engine.predict_many(
            [a, b, *extra],
            temperature=(p.get("temperature") or "").strip() or None,
            medium=(p.get("medium") or "").strip() or None,
            concentration=concentration or None,
        )
    else:
        r = engine.predict(
            a, b,
            temperature=(p.get("temperature") or "").strip() or None,
            medium=(p.get("medium") or "").strip() or None,
            concentration=concentration or None,
            amounts=amounts or None,
            ratio=(p.get("ratio") or "").strip() or None,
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
        (p.get("condition") or "").strip() or None)
    out = _result(r)
    out["query"] = {"formula": formula}
    return out


def examples() -> dict:
    return {"reactions": EXAMPLES, "decompose": DECOMPOSE_EXAMPLES}


def browser_request(route: str, payload_json: str) -> str:
    try:
        if route == "examples":
            result = examples()
        else:
            endpoint = {"predict": predict, "decompose": decompose}[route]
            result = endpoint(json.loads(payload_json))
    except Exception as exc:
        result = {"error": f"{type(exc).__name__}: {exc}"}
    return json.dumps(result, ensure_ascii=False)
