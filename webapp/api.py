"""本地服务器和浏览器共用的预测接口。"""
from __future__ import annotations

import json
import re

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


def _text(value) -> str:
    """请求字段一律按字符串处理：数字、列表等非字符串不该让引擎抛 AttributeError。"""
    if value is None:
        return ""
    if isinstance(value, str):
        return value.strip()
    raise ValueError(f"字段应为字符串，收到 {type(value).__name__}")


RATIO_RE = re.compile(r"^\s*[0-9]+\s*:\s*[0-9]+\s*$")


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
