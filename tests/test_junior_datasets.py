# -*- coding: utf-8 -*-
"""初中化学方程式数据集（J-A 双反应物 / J-B 单反应物分解）遍历测试。

用法：
    python -X utf8 tests/test_junior_datasets.py          # J-A + J-B 汇总报告
    python -X utf8 tests/test_junior_datasets.py -v       # 打印每个失败用例

J-A 格式：ID | 反应物A | 反应物B | 条件/介质 | 期望产物 | 标准方程式 | 类型
J-B 格式：ID | 反应物 | 条件 | 期望产物 | 标准方程式
"""
from __future__ import annotations

import re
import sys
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "tests" / "data"
sys.path.insert(0, str(ROOT))

import json  # noqa: E402

from chemengine import KnowledgeBase, ReactionEngine  # noqa: E402
from chemengine.models import ReactionResult  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

# 与标准测试集俗称写法对齐
_KB_DATA = json.loads(
    (ROOT / "chemengine" / "data" / "knowledge.json").read_text(encoding="utf-8"))
_KB_DATA["config"]["aluminate_mode"] = "AlO2"
engine = ReactionEngine(KnowledgeBase(_KB_DATA))

_EQUIV: dict[str, set[str]] = {
    "NaAlO2": {"NaAlO2", "Na[Al(OH)4]"},
    "KAlO2": {"KAlO2", "K[Al(OH)4]"},
    "NH3·H2O": {"NH3·H2O", "NH3.H2O"},
}

_TEMP_MAP = [
    ("点燃", "点燃"), ("爆炸", "点燃"),
    ("高温", "高温"), ("煅烧", "高温"), ("电炉", "高温"), ("强热", "高温"),
    ("灼烧", "高温"), ("放电", "高温"),
    ("加热", "加热"), ("微热", "加热"), ("煮沸", "加热"), ("热水", "加热"),
    ("催化剂", "加热"), ("催化", "加热"), ("Δ", "加热"), ("研磨", "加热"),
    ("固固热", "加热"), ("热", "加热"),
    ("常温", "常温"), ("冷", "常温"), ("暗处", "常温"), ("光照", "常温"),
    ("通电", "常温"),
]
_ACIDS = ("HNO3", "H2SO4", "HCl", "HBr", "HI", "H3PO4")


@dataclass
class Case:
    cid: str
    a: str
    b: str
    cond_text: str
    expected: list[str]
    equation: str
    rtype: str


# ---------------------------------------------------------------- 解析
def load_two_reactant(path: Path) -> list[Case]:
    cases: list[Case] = []
    for line in path.read_text(encoding="utf-8").splitlines():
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


def load_decomposition(path: Path) -> list[Case]:
    cases: list[Case] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("ID"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) != 5:
            continue
        cid, sub, cond, prods, eq = parts
        expected = [p.strip() for p in prods.split(",")]
        cases.append(Case(cid, sub, "", cond, expected, eq, "分解反应"))
    return cases


def load_decomposition_equations(path: Path) -> list[Case]:
    """4 列格式：ID | 反应物 | 条件 | 标准方程式（产物从方程式右端解析）。"""
    cases: list[Case] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("ID"):
            continue
        parts = [p.strip() for p in line.split("|")]
        if len(parts) != 4:
            continue
        cid, sub, cond, eq = parts
        rhs = eq.split("=", 1)[1] if "=" in eq else ""
        expected = []
        for term in rhs.split("+"):
            term = term.replace("↑", "").replace("↓", "").strip()
            term = re.sub(r"^\d+", "", term)
            if term:
                expected.append(term)
        cases.append(Case(cid, sub, "", cond, expected, eq, "分解反应"))
    return cases


# ---------------------------------------------------------------- 条件适配
def _temps(text: str) -> list[str]:
    out: list[str] = []
    for seg in re.split(r"[/、，,()（）+]", text):
        for key, norm in _TEMP_MAP:
            if key in seg and norm not in out:
                out.append(norm)
                break
    return out


def conditions_for(case: Case) -> list[dict]:
    text = case.cond_text
    base: dict = {}
    if "熔融" in text:
        base["medium"] = "熔融"
    if "固体" in text or "固固" in text:
        base["medium"] = "干燥"

    conc_opts: list[dict[str, str]] = []
    for sub in (case.a, case.b):
        if sub not in _ACIDS:
            continue
        opts = []
        for key in ("极稀", "较稀", "浓", "稀"):
            if key in text:
                opts.append({sub: key})
        if opts:
            conc_opts = opts
            break
    if not conc_opts:
        conc_opts = [{}]

    m = re.search(r"(\d+)\s*:\s*(\d+)", text)
    if m:
        base["ratio"] = f"{m.group(1)}:{m.group(2)}"

    amounts: dict[str, str] = {}
    for sub in (case.a, case.b):
        if not sub:
            continue
        esc = re.escape(sub)
        if re.search(esc + r"\s*(过量|足量)", text):
            amounts[sub] = "过量"
        elif re.search(esc + r"\s*少量", text):
            amounts[sub] = "少量"
    if not amounts:
        m2 = re.search(r"(过量|足量|少量)(酸|碱|氨水)", text)
        if m2:
            kind = m2.group(2)
            for sub in (case.a, case.b):
                if not sub:
                    continue
                is_acid = sub in _ACIDS
                is_base = sub.endswith("OH") or "OH)" in sub or sub == "NH3·H2O"
                if (kind == "酸" and is_acid) or (kind in ("碱", "氨水") and is_base):
                    amounts[sub] = "过量" if m2.group(1) in ("过量", "足量") else "少量"
    if amounts:
        base["amounts"] = amounts

    temps = _temps(text)
    variants: list[dict] = []
    for conc in conc_opts:
        for t in (temps or [None]):
            v = dict(base)
            if conc:
                v["concentration"] = conc
            if t:
                v["temperature"] = t
            variants.append(v)
    return variants


def _norm(f: str) -> set[str]:
    return _EQUIV.get(f, {f})


def branch_products(result: ReactionResult) -> list[set[str]]:
    out: list[set[str]] = []
    for br in result.branches:
        if not br.reacts:
            continue
        prods: set[str] = set()
        for eq in br.steps + ([br.overall] if br.overall else []):
            prods |= set(eq.product_dict())
        out.append(prods)
    return out


@dataclass
class Outcome:
    case: Case
    status: str
    detail: str = ""


def check_two_reactant(case: Case) -> Outcome:
    last: ReactionResult | None = None
    try:
        for kw in conditions_for(case):
            r = engine.predict(case.a, case.b, **kw)
            last = r if last is None or r.can_react else last
            if not r.can_react:
                continue
            errs = result_errors(r, engine.kb)
            if errs:
                return Outcome(case, "INVALID", "; ".join(errs[:3]))
            for prods in branch_products(r):
                need = [p for p in case.expected if p != "H2O"]
                if all(any(e in prods for e in _norm(p)) for p in need):
                    return Outcome(case, "PASS")
        if last is None or not last.can_react:
            return Outcome(case, "NOREACT", (last.reason[:40] if last else ""))
        pred: set[str] = set()
        for prods in branch_products(last):
            pred |= prods
        return Outcome(case, "WRONG", "预测=" + "+".join(sorted(pred)))
    except Exception as exc:  # noqa: BLE001
        return Outcome(case, "ERROR", f"{type(exc).__name__}: {exc}")


def check_decomposition(case: Case) -> Outcome:
    last: ReactionResult | None = None
    try:
        variants = [t for t in _temps(case.cond_text)] or [None]
        conds = [c for c in ("通电", "电解", "光照", "见光", "放电", "撞击")
                 if c in case.cond_text] or [None]
        combos = [(t, c) for t in variants + [None] for c in conds + [None]]
        for t, c in combos:
            r = engine.predict_decomposition(case.a, t, c)
            last = r if last is None or r.can_react else last
            if not r.can_react:
                continue
            errs = result_errors(r, engine.kb)
            if errs:
                return Outcome(case, "INVALID", "; ".join(errs[:3]))
            for prods in branch_products(r):
                need = [p for p in case.expected if p != "H2O"]
                if all(any(e in prods for e in _norm(p)) for p in need):
                    return Outcome(case, "PASS")
        if last is None or not last.can_react:
            return Outcome(case, "NOREACT", (last.reason[:40] if last else ""))
        pred: set[str] = set()
        for prods in branch_products(last):
            pred |= prods
        return Outcome(case, "WRONG", "预测=" + "+".join(sorted(pred)))
    except Exception as exc:  # noqa: BLE001
        return Outcome(case, "ERROR", f"{type(exc).__name__}: {exc}")


# ---------------------------------------------------------------- 报告
def report(title: str, outcomes: list[Outcome], verbose: bool,
           show_types: bool = True) -> tuple[int, int]:
    total = len(outcomes)
    passed = [o for o in outcomes if o.status == "PASS"]
    wrong = [o for o in outcomes if o.status == "WRONG"]
    nore = [o for o in outcomes if o.status == "NOREACT"]
    errs = [o for o in outcomes if o.status == "ERROR"]
    invalid = [o for o in outcomes if o.status == "INVALID"]
    rate = len(passed) / total if total else 0.0
    print(f"\n【{title}】{len(passed)} / {total} 通过（{rate:.1%}）")
    print(f"  WRONG(产物错误) {len(wrong)} | ERROR(异常) {len(errs)} | "
          f"INVALID(不守恒) {len(invalid)} | NOREACT(判不反应) {len(nore)}")

    def dump(name: str, items: list[Outcome]) -> None:
        if not items:
            return
        print(f"  -- {name} ({len(items)}) --")
        for o in items:
            cond = f" [{o.case.cond_text}]" if o.case.cond_text else ""
            print(f"    {o.case.cid} {o.case.a}"
                  f"{' + ' + o.case.b if o.case.b else ''}{cond} "
                  f"期望={','.join(o.case.expected)} <{o.case.rtype}>"
                  f"{' | ' + o.detail if o.detail else ''}")

    if verbose:
        dump("WRONG", wrong)
        dump("ERROR", errs)
        dump("INVALID", invalid)
        dump("NOREACT", nore)
    else:
        dump("WRONG", wrong)
        dump("ERROR", errs)
        dump("INVALID", invalid)
        if show_types and nore:
            by_type: dict[str, list[str]] = {}
            for o in nore:
                by_type.setdefault(o.case.rtype, []).append(o.case.cid)
            print(f"  -- NOREACT 按类型 ({len(nore)}) --")
            for t, ids in sorted(by_type.items(), key=lambda kv: -len(kv[1])):
                print(f"    {t} x{len(ids)}: {' '.join(ids)}")
    return len(passed), total


def main(verbose: bool) -> int:
    ja = load_two_reactant(DATA_DIR / "测试集J-A.txt")
    jb = load_decomposition(DATA_DIR / "测试集J-B.txt")
    jc = load_decomposition_equations(DATA_DIR / "测试集C.txt")
    p1, t1 = report("测试集 J-A（初中·双反应物）",
                    [check_two_reactant(c) for c in ja], verbose)
    p2, t2 = report("测试集 J-B（初中·分解反应）",
                    [check_decomposition(c) for c in jb], verbose)
    p3, t3 = report("测试集 C（分解反应·含方程式）",
                    [check_decomposition(c) for c in jc], verbose)
    total, passed = t1 + t2 + t3, p1 + p2 + p3
    print(f"\n合计：{passed} / {total}（{passed / total:.1%}）")
    return 0 if passed / total >= 0.9 else 1


def test_junior_baseline() -> None:
    ja = load_two_reactant(DATA_DIR / "测试集J-A.txt")
    jb = load_decomposition(DATA_DIR / "测试集J-B.txt")
    jc = load_decomposition_equations(DATA_DIR / "测试集C.txt")
    outs = ([check_two_reactant(c) for c in ja]
            + [check_decomposition(c) for c in jb]
            + [check_decomposition(c) for c in jc])
    ok = sum(1 for o in outs if o.status == "PASS")
    assert ok / len(outs) >= 0.9, f"J 系列通过率跌破基线: {ok}/{len(outs)}"


if __name__ == "__main__":
    sys.exit(main(verbose="-v" in sys.argv))
