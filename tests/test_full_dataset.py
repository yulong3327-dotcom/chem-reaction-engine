# -*- coding: utf-8 -*-
"""标准测试集 A 全量摸底脚本（基准报告，不修改引擎）。

用法:
    python tests/test_full_dataset.py            # 输出摸底统计报告
    python tests/test_full_dataset.py -v         # 额外打印每个失败用例的预测详情

数据格式: ID | 反应物A | 反应物B | 条件/介质 | 期望产物 | 标准方程式 | 类型
"""
from __future__ import annotations

import json
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import KnowledgeBase, ReactionEngine  # noqa: E402
from chemengine.models import ReactionResult  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

DATASET = ROOT / "tests" / "data" / "标准测试集A.txt"

# 测试集采用老教材 AlO2- 写法
_KB_DATA = json.loads(
    (ROOT / "chemengine" / "data" / "knowledge.json").read_text(encoding="utf-8"))
_KB_DATA["config"]["aluminate_mode"] = "AlO2"
engine = ReactionEngine(KnowledgeBase(_KB_DATA))

# 产物等价（新旧教材铝酸盐写法互认，H2O(g) 归一化）
_EQUIV: dict[str, set[str]] = {
    "NaAlO2": {"NaAlO2", "Na[Al(OH)4]"},
    "KAlO2": {"KAlO2", "K[Al(OH)4]"},
    "NH3·H2O": {"NH3·H2O", "NH3.H2O"},
}


@dataclass
class Case:
    cid: str
    a: str
    b: str
    cond_text: str
    expected: list[str]
    equation: str
    rtype: str


@dataclass
class Outcome:
    case: Case
    status: str                    # PASS / NOREACT / WRONG / ERROR
    detail: str = ""
    predicted: list[str] = field(default_factory=list)


# ---------------------------------------------------------------- 数据集解析
def load_cases() -> list[Case]:
    cases: list[Case] = []
    for line in DATASET.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("ID"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) != 7:
            continue
        cid, a, b, cond, prods, eq, rtype = parts
        expected = [p.strip().replace("(g)", "") for p in prods.split(",")]
        cases.append(Case(cid, a.replace("(g)", ""), b.replace("(g)", ""),
                          cond, expected, eq, rtype))
    return cases


# ---------------------------------------------------------------- 条件适配器
_TEMP_MAP = [
    ("点燃", "点燃"), ("爆炸", "点燃"),
    ("高温", "高温"), ("煅烧", "高温"), ("电炉", "高温"), ("强热", "高温"),
    ("灼烧", "高温"), ("放电", "高温"),
    ("加热", "加热"), ("微热", "加热"), ("煮沸", "加热"), ("热水", "加热"),
    ("催化剂", "加热"), ("Δ", "加热"), ("研磨", "加热"), ("固固热", "加热"),
    ("热", "加热"),
    ("常温", "常温"), ("冷", "常温"), ("暗处", "常温"), ("光照", "常温"),
]
_ACIDS = ("HNO3", "H2SO4", "HCl", "HBr", "HI", "H3PO4")


def build_condition_variants(case: Case) -> list[dict]:
    """把条件文本映射为 predict() 的 kwargs 候选列表（斜杠备选温度各试一次）。"""
    text = case.cond_text
    base: dict = {}

    # 介质
    if "熔融" in text:
        base["medium"] = "熔融"
    if "固体" in text or "固固" in text:
        base["medium"] = "干燥"

    # 浓/稀：套到酸性反应物上（文本同时提到浓与稀时两种都试）
    conc_variants: list[dict[str, str]] = []
    for sub in (case.a, case.b):
        if sub not in _ACIDS:
            continue
        opts = []
        if "极稀" in text:
            opts.append({sub: "极稀"})
        if "较稀" in text:
            opts.append({sub: "较稀"})
        if "浓" in text:
            opts.append({sub: "浓"})
        if "稀" in text:
            opts.append({sub: "稀"})
        if opts:
            conc_variants = opts
            break
    if not conc_variants:
        conc_variants = [{}]

    # 计量比 2:1 等
    m = re.search(r"(\d+)\s*:\s*(\d+)", text)
    if m:
        base["ratio"] = f"{m.group(1)}:{m.group(2)}"

    # 用量：X过量 / X少量 / X足量 / 足量酸 / 少量酸
    amounts: dict[str, str] = {}
    for sub in (case.a, case.b):
        esc = re.escape(sub)
        if re.search(esc + r"\s*(过量|足量)", text):
            amounts[sub] = "过量"
        elif re.search(esc + r"\s*少量", text):
            amounts[sub] = "少量"
    if not amounts:
        m = re.search(r"(过量|足量|少量)(酸|碱|氨水)", text)
        if m:
            kind = m.group(2)
            for sub in (case.a, case.b):
                is_acid = sub in _ACIDS
                is_base = sub.endswith("OH") or "OH)" in sub or sub == "NH3·H2O"
                if (kind == "酸" and is_acid) or (kind in ("碱", "氨水") and is_base):
                    amounts[sub] = "过量" if m.group(1) in ("过量", "足量") else "少量"
    if amounts:
        base["amounts"] = amounts

    # 温度候选（"点燃/加热" 各试一次；未写温度则不传，走引擎默认+歧义分支）
    temps: list[str] = []
    for seg in re.split(r"[/、，,()（）]", text):
        for key, norm in _TEMP_MAP:
            if key in seg and norm not in temps:
                temps.append(norm)
                break
    variants: list[dict] = []
    for conc in conc_variants:
        for t in (temps or [None]):
            v = dict(base)
            if conc:
                v["concentration"] = conc
            if t:
                v["temperature"] = t
            variants.append(v)
    return variants


# ---------------------------------------------------------------- 断言逻辑
def _norm(f: str) -> set[str]:
    return _EQUIV.get(f, {f})


def branch_products(result: ReactionResult) -> list[set[str]]:
    """每个分支的产物全集（各步骤 + 总式并集）。"""
    out: list[set[str]] = []
    for br in result.branches:
        if not br.reacts:
            continue
        prods: set[str] = set()
        for eq in br.steps + ([br.overall] if br.overall else []):
            prods |= set(eq.product_dict())
        out.append(prods)
    return out


def check_case(case: Case) -> Outcome:
    last_result: ReactionResult | None = None
    try:
        for kw in build_condition_variants(case):
            r = engine.predict(case.a, case.b, **kw)
            last_result = r if last_result is None or r.can_react else last_result
            if not r.can_react:
                continue
            errs = result_errors(r, engine.kb)
            if errs:
                return Outcome(case, "INVALID", "; ".join(errs[:3]))
            for prods in branch_products(r):
                # 核心产物全部命中即通过（H2O 从宽：引擎可能并入其它写法）
                need = [p for p in case.expected if p != "H2O"]
                if all(any(e in prods for e in _norm(p)) for p in need):
                    return Outcome(case, "PASS")
        if last_result is None or not last_result.can_react:
            reason = last_result.reason if last_result else ""
            return Outcome(case, "NOREACT", detail=reason[:40])
        pred: set[str] = set()
        for prods in branch_products(last_result):
            pred |= prods
        return Outcome(case, "WRONG",
                       detail="预测=" + "+".join(sorted(pred)),
                       predicted=sorted(pred))
    except Exception as e:  # noqa: BLE001
        return Outcome(case, "ERROR", detail=f"{type(e).__name__}: {e}")


# ---------------------------------------------------------------- 报告
def main(verbose: bool = False) -> int:
    cases = load_cases()
    outcomes = [check_case(c) for c in cases]
    total = len(outcomes)
    passed = [o for o in outcomes if o.status == "PASS"]
    wrong = [o for o in outcomes if o.status == "WRONG"]
    noreact = [o for o in outcomes if o.status == "NOREACT"]
    errors = [o for o in outcomes if o.status == "ERROR"]
    invalid = [o for o in outcomes if o.status == "INVALID"]

    print(f"标准测试集A 摸底报告：{len(passed)} / {total} 通过"
          f"（{len(passed) / total:.1%}）")
    print(f"  ① 疑似真Bug(产物错误 WRONG): {len(wrong)}")
    print(f"  ② 运行异常(ERROR):          {len(errors)}")
    print(f"  ③ 不守恒(INVALID):          {len(invalid)}")
    print(f"  ③ 判为不反应(NOREACT):      {len(noreact)}")
    print()

    def dump(title: str, items: list[Outcome]) -> None:
        if not items:
            return
        print(f"--- {title} ({len(items)}) ---")
        for o in items:
            line = (f"{o.case.cid} {o.case.a}+{o.case.b} [{o.case.cond_text}] "
                    f"期望={','.join(o.case.expected)} <{o.case.rtype}>")
            if o.detail:
                line += f" | {o.detail}"
            print(" ", line)
        print()

    dump("WRONG：预测出了与期望不符的产物（需逐条核对，优先级最高）", wrong)
    dump("ERROR：解析或推理抛异常", errors)
    dump("INVALID：输出不守恒", invalid)
    if verbose:
        dump("NOREACT：判为不反应（缺规则或缺数据）", noreact)
    else:
        # 按反应类型聚合 NOREACT，便于归因
        by_type: dict[str, list[str]] = {}
        for o in noreact:
            by_type.setdefault(o.case.rtype, []).append(o.case.cid)
        print(f"--- NOREACT 按类型聚合 ({len(noreact)}) ---")
        for t, ids in sorted(by_type.items(), key=lambda kv: -len(kv[1])):
            print(f"  {t} x{len(ids)}: {' '.join(ids)}")
    return 0 if len(passed) / total >= 0.99 else 1


# pytest 入口：作为基准监控（只要不低于摸底水位即可，具体阈值待修复后提高）
def test_commutativity() -> None:
    """predict(A,B) 与 predict(B,A) 的反应性与产物集合必须一致。"""
    problems: list[str] = []
    for case in load_cases():
        left = engine.predict(case.a, case.b)
        right = engine.predict(case.b, case.a)
        if left.can_react != right.can_react:
            problems.append(f"{case.cid}: 可反应性 {left.can_react} vs {right.can_react}")
            continue
        if not left.can_react:
            continue
        def prods(r):
            out = set()
            for br in r.branches:
                for eq in br.steps + ([br.overall] if br.overall else []):
                    out |= set(eq.product_dict())
            return out
        if prods(left) != prods(right):
            problems.append(f"{case.cid}: 产物 {sorted(prods(left))} vs {sorted(prods(right))}")
    assert not problems, "\n".join(problems[:10])


def test_dataset_baseline() -> None:
    cases = load_cases()
    outcomes = [check_case(c) for c in cases]
    passed = sum(1 for o in outcomes if o.status == "PASS")
    assert passed / len(outcomes) >= 0.99, f"通过率跌破基线: {passed}/{len(outcomes)}"


if __name__ == "__main__":
    sys.exit(main(verbose="-v" in sys.argv))
