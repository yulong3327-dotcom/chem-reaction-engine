# -*- coding: utf-8 -*-
"""竞品（NB 化学）规则库覆盖测试：把 NB 的 1021 条反应规则逐条喂给本引擎。

用法: python -X utf8 竞品覆盖测试/eval_nb.py <NB化学物质与反应规则.xlsx> [-v]

输出: 控制台统计 + 竞品覆盖测试/nb_coverage_results.json（逐条明细）

映射口径
  - 反应物/生成物取自「反应式」列（下标、上标转 ASCII；去相态与中文注释）
  - 两侧都出现的物质视为催化剂/溶剂，从反应物中去掉（MnO2、H2SO4 催化等）
  - 离子反应物换成代表性可溶盐/酸（H+ 与 NO3- 合成 HNO3，Ag+ -> AgNO3 ...），
    只核对生成物中的非离子物质（沉淀/气体/弱电解质/单质）
  - 单反应物 -> predict_decomposition；2 种 -> predict；>=3 种 -> predict_many
    （>=3 且含 H2O 时额外尝试去掉 H2O 走 predict）
  - 条件：△/点燃/高温/℃ 映射温度；物质限制与浓度区间映射浓/稀；
    全部为固/气相且无水时额外尝试「干燥」介质；系数比作为 ratio 备选

判定
  EXACT    产物与 NB 完全一致（H2O 从宽，铝酸盐两种写法互认）
  PASS     覆盖 NB 全部核心产物
  PASS_ALT 仅在放宽条件（换温度/介质/比例）后通过
  WRONG    给出反应但产物不符
  NOREACT  判为不反应
  UNKNOWN  反应物无法解析（引擎不认识该物质）
  INVALID  输出不守恒
  ERROR    异常
  SKIP_*   不在引擎职责内（物态变化、电离、纯离子平衡、非化学式物质）
"""
from __future__ import annotations

import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import KnowledgeBase, ReactionEngine  # noqa: E402
from chemengine.parser import parse_formula  # noqa: E402
from chemengine.validate import result_errors  # noqa: E402

HERE = Path(__file__).resolve().parent
engine = ReactionEngine(KnowledgeBase())

# ------------------------------------------------------------------ 文本规整
_SUB = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")
_SUP = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-")
_PHASE = re.compile(r"\((s|l|g|aq|熔融)\)")
_CN = re.compile(r"\([^()]*[一-鿿][^()]*\)")
_CHARGE = re.compile(r"[⁰¹²³⁴⁵⁶⁷⁸⁹]*[⁺⁻]$")

_ALIASES = {
    "NH3H2O": "NH3·H2O", "NH3.H2O": "NH3·H2O",
    "NaAl(OH)4": "Na[Al(OH)4]", "KAl(OH)4": "K[Al(OH)4]",
}
_EQUIV = [
    {"NaAlO2", "Na[Al(OH)4]"}, {"KAlO2", "K[Al(OH)4]"},
    {"AlO2-", "Al(OH)4-", "[Al(OH)4]-"},
    {"NH3·H2O", "NH3"},  # 稀溶液写 NH3·H2O，加热写 NH3↑，互认
    {"H2SO3", "SO2"}, {"H2CO3", "CO2"},
]


def _comp_key(f: str):
    """按元素组成比较（Ca(CH3COO)2 与 (CH3COO)2Ca 视为同一物质）。离子不参与。"""
    if not f or f[-1] in "+-":
        return None
    try:
        return tuple(sorted(parse_formula(f).items()))
    except Exception:  # noqa: BLE001
        return None


def equiv(f: str) -> set[str]:
    for g in _EQUIV:
        if f in g:
            return g
    return {f}


def _match(p: str, prods: set[str]) -> bool:
    if equiv(p) & prods:
        return True
    k = _comp_key(p)
    return k is not None and any(_comp_key(q) == k for q in prods)


def norm_term(t: str) -> tuple[int, str, str, bool] | None:
    """'2NH₄⁺' -> (2, 'NH4+', phase, is_ion)。无法识别返回 None。"""
    t = t.strip().lstrip("?").strip()
    if not t:
        return None
    m = re.match(r"^(\d+)(?=[A-Z(\[])", t)
    coef = int(m.group(1)) if m else 1
    if m:
        t = t[m.end():]
    phase = ""
    pm = _PHASE.findall(t)
    if pm:
        phase = pm[-1]
    t = _PHASE.sub("", t)
    t = _CN.sub("", t).strip()
    ion = bool(_CHARGE.search(t))
    if ion:
        body = _CHARGE.sub("", t)
        ch = t[len(body):].translate(_SUP)
        sign = ch[-1]
        n = ch[:-1] or "1"
        f = body.translate(_SUB) + ("" if n == "1" else n) + sign
    else:
        f = t.translate(_SUB)
    f = _ALIASES.get(f, f)
    if re.search(r"[一-鿿]", f) or not re.match(r"^[A-Z(\[]", f):
        return None
    return coef, f, phase, ion


def split_eq(eq: str):
    arrow = "⇌" if "⇌" in eq else "→"
    if arrow not in eq:
        return None
    lhs, rhs = eq.split(arrow, 1)
    L = [norm_term(x) for x in lhs.split(" + ")]
    R = [norm_term(x) for x in rhs.split(" + ")]
    return L, R


# ------------------------------------------------------------------ 离子 -> 代表物
_ION_SALT = {
    "Ag+": "AgNO3", "Ba2+": "BaCl2", "Ca2+": "CaCl2", "Mg2+": "MgCl2",
    "Cu2+": "CuSO4", "Fe3+": "FeCl3", "Fe2+": "FeSO4", "Al3+": "AlCl3",
    "Zn2+": "ZnSO4", "NH4+": "NH4Cl", "Na+": "NaCl", "K+": "KCl",
    "Pb2+": "Pb(NO3)2", "Hg2+": "HgCl2", "Mn2+": "MnSO4",
    "OH-": "NaOH", "Cl-": "NaCl", "Br-": "NaBr", "I-": "KI", "S2-": "Na2S",
    "SO42-": "Na2SO4", "SO32-": "Na2SO3", "CO32-": "Na2CO3",
    "HCO3-": "NaHCO3", "NO3-": "NaNO3", "SCN-": "KSCN", "PO43-": "Na3PO4",
    "HPO42-": "Na2HPO4", "H2PO4-": "NaH2PO4", "CH3COO-": "CH3COONa",
    "AlO2-": "NaAlO2", "Al(OH)4-": "Na[Al(OH)4]", "ClO-": "NaClO",
    "ClO3-": "KClO3", "MnO4-": "KMnO4", "Cr2O72-": "K2Cr2O7",
    "CrO42-": "K2CrO4", "SiO32-": "Na2SiO3", "HSO3-": "NaHSO3",
    "HS-": "NaHS", "F-": "NaF", "HSO4-": "NaHSO4",
}
_ACID_OF = {"Cl-": "HCl", "NO3-": "HNO3", "SO42-": "H2SO4", "Br-": "HBr",
            "I-": "HI", "PO43-": "H3PO4", "CH3COO-": "CH3COOH"}


def substitute_ions(reactants: list[str]) -> list[str] | None:
    """离子反应物 -> 代表性物质；H+ 优先与同侧阴离子合成酸。"""
    ions = [r for r in reactants if r[-1] in "+-"]
    if not ions:
        return reactants
    out = [r for r in reactants if r[-1] not in "+-"]
    rest = list(ions)
    if "H+" in rest:
        rest.remove("H+")
        acid = None
        for an in list(rest):
            if an in _ACID_OF:
                acid = _ACID_OF[an]
                rest.remove(an)
                break
        if acid is None:
            # 与 Ag+/Ba2+ 等搭配时用 HNO3，避免引入额外沉淀
            acid = "HNO3" if any(x in rest for x in ("Ag+", "Ba2+", "Pb2+")) else "HCl"
        out.append(acid)
        if len(out) == 1 and not rest:
            return None  # 纯离子质子化（H+ + CH3COO- -> CH3COOH），无代表性的两物质反应
    for ion in rest:
        s = _ION_SALT.get(ion)
        if s is None:
            return None
        out.append(s)
    return out


# ------------------------------------------------------------------ 条件
def map_temperature(cond_raw: str | None, tmin) -> str | None:
    c = cond_raw or ""
    if "点燃" in c or "放电" in c:
        return "点燃"
    if "高温" in c:
        return "高温"
    try:
        t = float(tmin or 0)
    except (TypeError, ValueError):
        t = 0
    if "△" in c or "℃" in c or t > 30:
        return "高温" if t >= 500 else "加热"
    return None


def map_concentration(row, reactants: list[str]) -> dict[str, str]:
    out: dict[str, str] = {}
    text = " ".join(str(x) for x in (row[6], row[11]) if x)
    for acid in ("H2SO4", "HNO3", "HCl"):
        if acid not in reactants:
            continue
        if f"{acid}(浓)" in text or ("浓硫酸" in text and acid == "H2SO4"):
            out[acid] = "浓"
        elif f"{acid}(稀)" in text:
            out[acid] = "稀"
    for part in str(row[13] or "").split(","):
        m = re.match(r"(H2SO4|HNO3|HCl)_([\d.e-]+)~([\d.e-]+)", part.strip())
        if not m or m.group(1) not in reactants or m.group(1) in out:
            continue
        lo, hi = float(m.group(2)), float(m.group(3))
        if lo >= 6:
            out[m.group(1)] = "浓"
        elif hi <= 12:
            out[m.group(1)] = "稀"
    return out


# ------------------------------------------------------------------ 结果比对
def branch_products(result) -> list[set[str]]:
    out = []
    for br in result.branches:
        if not br.reacts:
            continue
        prods: set[str] = set()
        for eq in br.steps + ([br.overall] if br.overall else []):
            prods |= set(eq.product_dict())
            if eq.ionic_text:  # 离子写法的生成物也计入，便于对照离子规则
                rhs = re.split(r"=[^=]*=|=", eq.ionic_text)[-1]
                for t in rhs.split(" + "):
                    t = re.sub(r"^\d+", "", t.strip()).rstrip("↑↓")
                    prods.add(t)
        out.append({p.rstrip("↑↓").replace("^", "") for p in prods})
    return out


def covers(prods: set[str], need: list[str]) -> bool:
    return all(_match(p, prods) for p in need if p != "H2O")


def is_exact(prods: set[str], need: list[str]) -> bool:
    neutral = {p for p in prods if p[-1] not in "+-" and p != "H2O"}
    return covers(prods, need) and all(any(_match(n, {q}) for n in need) for q in neutral)


def _parsable(f: str) -> bool:
    try:
        parse_formula(f)
        return True
    except Exception:  # noqa: BLE001
        return False


def run_variants(reactants: list[str], variants: list[dict]):
    """依次尝试条件组合；返回 (首个成功的变体序号, 产物集, 结果) 或失败信息。"""
    last_reason, preds, reacted = "", set(), False
    for i, kw in enumerate(variants):
        if len(reactants) == 1:
            r = engine.predict_decomposition(reactants[0], kw.get("temperature"),
                                             kw.get("extra"))
        elif len(reactants) == 2:
            kw2 = {k: v for k, v in kw.items() if k != "extra"}
            r = engine.predict(reactants[0], reactants[1], **kw2)
        else:
            kw2 = {k: v for k, v in kw.items() if k in ("temperature", "medium", "concentration")}
            r = engine.predict_many(reactants, **kw2)
        if not r.can_react:
            last_reason = r.reason
            continue
        reacted = True
        yield i, r
    if not reacted:
        yield None, last_reason


def evaluate(row) -> dict:
    rid, eq_text = row[0], row[3] or ""
    rec = {"id": rid, "equation": eq_text, "cond": row[6], "flag": row[16]}
    sp = split_eq(eq_text)
    if sp is None:
        return {**rec, "status": "SKIP_FORMAT", "detail": "无箭头"}
    L, R = sp
    if any(x is None for x in L) or any(x is None for x in R):
        return {**rec, "status": "SKIP_NONFORMULA", "detail": "含非化学式物质（酶、俗名等）"}
    lf = [x[1] for x in L]
    rf = [x[1] for x in R]
    # 物态变化 / 溶解：两侧物质集合相同
    if set(lf) == set(rf):
        return {**rec, "status": "SKIP_PHASE", "detail": "物态变化/溶解"}
    # 电离：单一分子 -> 全部离子
    if len(lf) == 1 and all(x[3] for x in R):
        return {**rec, "status": "SKIP_IONIZATION", "detail": "电离"}
    # 催化剂/溶剂：两侧都出现
    catalysts = [f for f in lf if f in rf]
    reactants = [f for f in lf if f not in catalysts]
    products = [f for f in rf if f not in catalysts]
    has_ion = any(x[3] for x in L)
    sub = substitute_ions(reactants)
    if sub is None:
        return {**rec, "status": "SKIP_ION", "detail": "离子无代表物: " + ",".join(reactants)}
    reactants = sub
    # 只核对非离子生成物；全是离子时只核对能否反应
    need = [p for p in products if p[-1] not in "+-"] if has_ion else products
    if not [p for p in need if p != "H2O"]:
        need = products  # 生成物全是离子：按离子核对
    if any("!" in p for p in need):
        return {**rec, "status": "SKIP_FORMAT", "detail": "生成物含 NB 内部记号"}
    rec["reactants"] = reactants
    rec["expected"] = products
    rec["ionic"] = has_ion
    bad = [f for f in reactants if not _parsable(f)]
    if bad:
        return {**rec, "status": "UNKNOWN", "detail": "无法解析: " + ",".join(bad)}

    temp = map_temperature(row[6], row[7])
    conc = map_concentration(row, reactants)
    extra = None
    for k in ("光照", "通电", "放电"):
        if k in str(row[6] or ""):
            extra = k
    phases = {x[2] for x in L if x[1] in reactants}
    dry = "H2O" not in lf and not has_ion and phases <= {"s", "g"} and len(reactants) >= 2
    primary: dict = {}
    if temp:
        primary["temperature"] = temp
    if conc:
        primary["concentration"] = conc
    if dry:
        primary["medium"] = "干燥"
    if extra:
        primary["extra"] = extra
    variants = [primary]
    # 放宽：换温度、去介质、加 ratio
    alts = []
    for t in (None, "加热", "高温", "点燃", "常温"):
        for med in ([primary.get("medium"), None] if dry else [None]):
            v = dict(primary)
            v.pop("temperature", None)
            v.pop("medium", None)
            if t:
                v["temperature"] = t
            if med:
                v["medium"] = med
            if v != primary and v not in alts:
                alts.append(v)
    if len(reactants) == 2 and not has_ion:
        coef = {x[1]: x[0] for x in L}
        if reactants[0] in coef and reactants[1] in coef:
            v = dict(primary)
            v["ratio"] = f"{coef[reactants[0]]}:{coef[reactants[1]]}"
            alts.insert(0, v)
    variants += alts
    reactant_sets = [reactants]
    if len(reactants) >= 3 and "H2O" in reactants:
        reactant_sets.append([f for f in reactants if f != "H2O"])

    preds_all: set[str] = set()
    reacted = False
    reason = ""
    try:
        for rs in reactant_sets:
            for i, r in run_variants(rs, variants):
                if i is None:
                    reason = r
                    break
                reacted = True
                errs = result_errors(r, engine.kb)
                for prods in branch_products(r):
                    preds_all |= prods
                    if covers(prods, need):
                        if errs:
                            return {**rec, "status": "INVALID", "detail": "; ".join(errs[:2])}
                        st = "EXACT" if is_exact(prods, need) else "PASS"
                        if i > 0 or rs is not reactant_sets[0]:
                            st = "PASS_ALT"
                        return {**rec, "status": st, "detail": "+".join(sorted(prods)),
                                "variant": variants[i]}
    except Exception as e:  # noqa: BLE001
        return {**rec, "status": "ERROR", "detail": f"{type(e).__name__}: {e}"[:120]}
    if not reacted:
        return {**rec, "status": "NOREACT", "detail": reason[:80]}
    return {**rec, "status": "WRONG", "detail": "预测=" + "+".join(sorted(preds_all))}


# ------------------------------------------------------------------ 物质表覆盖
def substance_coverage(rows) -> dict:
    cats = Counter()
    unparsed = []
    for r in rows:
        f = str(r[2] or "").strip()
        f = re.sub(r"_(g|s|l|b|ln|lx|aq)$", "", f)  # NB 用后缀区分相态/浓稀
        if not f:
            continue
        try:
            s = engine.parser.parse(_ALIASES.get(f, f))
        except Exception:  # noqa: BLE001
            cats["无法解析"] += 1
            unparsed.append(f)
            continue
        if s.category == "molecular" and f not in engine.kb.molecular_substances:
            cats["仅元素组成（未分类）"] += 1
        else:
            cats[s.category] += 1
    return {"categories": dict(cats), "unparsed": unparsed}


# ------------------------------------------------------------------ 主流程
_ORDER = ["EXACT", "PASS", "PASS_ALT", "WRONG", "NOREACT", "UNKNOWN",
          "INVALID", "ERROR"]


def main(path: str, verbose: bool) -> None:
    import openpyxl
    wb = openpyxl.load_workbook(path, read_only=True)
    rules = [r for r in list(wb["反应规则表"].iter_rows(values_only=True))[4:] if r[0]]
    subs = [r for r in list(wb["物质表"].iter_rows(values_only=True))[4:] if r[0]]

    results = [evaluate(r) for r in rules]
    st = Counter(x["status"] for x in results)
    skip = {k: v for k, v in st.items() if k.startswith("SKIP")}
    inscope = [x for x in results if not x["status"].startswith("SKIP")]
    n = len(inscope)
    ok = sum(st[k] for k in ("EXACT", "PASS"))
    ok_alt = ok + st["PASS_ALT"]
    print(f"== NB 规则 {len(results)} 条；职责外 {sum(skip.values())} 条 {skip}")
    print(f"== 职责内 {n} 条：严格条件下通过 {ok}（{ok/n:.1%}，其中完全一致 {st['EXACT']}）；"
          f"放宽条件后 {ok_alt}（{ok_alt/n:.1%}）")
    for k in _ORDER[3:]:
        print(f"   {k:<8} {st[k]}")

    # 去重：同一组反应物（忽略相态）
    uniq: dict[tuple, str] = {}
    rank = {k: i for i, k in enumerate(_ORDER)}
    for x in inscope:
        key = tuple(sorted(x.get("reactants", [])))
        if key not in uniq or rank[x["status"]] < rank[uniq[key]]:
            uniq[key] = x["status"]
    uc = Counter(uniq.values())
    uok = uc["EXACT"] + uc["PASS"] + uc["PASS_ALT"]
    print(f"== 去重后反应物组合 {len(uniq)} 组：通过 {uok}（{uok/len(uniq):.1%}）  {dict(uc)}")

    # 分组：反应物数 / 是否离子 / 是否有机 / fake 标记
    def group(x):
        rs = x.get("reactants", [])
        organic = any("C" in parse_formula(f) and "H" in parse_formula(f)
                      and f not in ("NaHCO3", "KHCO3", "Ca(HCO3)2", "NH4HCO3", "HCN")
                      for f in rs if _parsable(f))
        if organic:
            return "有机"
        if x.get("ionic"):
            return "离子方程式"
        return {1: "单反应物", 2: "双反应物"}.get(len(rs), "多反应物")

    g = defaultdict(Counter)
    for x in inscope:
        g[group(x)][x["status"]] += 1
    print("\n== 分组")
    for k, c in g.items():
        tot = sum(c.values())
        p = c["EXACT"] + c["PASS"] + c["PASS_ALT"]
        print(f"   {k:<8} {p:>4}/{tot:<4} ({p/tot:.0%})  {dict(c)}")
    fake = Counter(x["status"] for x in inscope if x.get("flag") and "fake" in str(x["flag"]))
    print(f"   NB 标记 fake=1 的规则：{dict(fake)}")
    inorg = [x for x in inscope if group(x) != "有机" and x["status"] != "UNKNOWN"]
    ic = Counter(x["status"] for x in inorg)
    ip = ic["EXACT"] + ic["PASS"]
    print(f"== 无机（可解析）{len(inorg)} 条：严格通过 {ip}（{ip/len(inorg):.1%}），"
          f"放宽后 {ip + ic['PASS_ALT']}（{(ip + ic['PASS_ALT'])/len(inorg):.1%}）")

    sc = substance_coverage(subs)
    print(f"\n== 物质表 {len(subs)} 条：{sc['categories']}")
    print(f"   无法解析示例: {sc['unparsed'][:20]}")

    print("\n== 失败明细（-v 显示全部）")
    for x in results:
        if x["status"] in ("EXACT", "PASS") or (x["status"].startswith("SKIP") and not verbose):
            continue
        if x["status"] == "PASS_ALT" and not verbose:
            continue
        print(f"   {x['id']} {x['status']:<9} {x['equation']} [{x.get('cond') or ''}] | "
              f"{x.get('detail', '')}")

    out = HERE / "nb_coverage_results.json"
    out.write_text(json.dumps({"summary": dict(st), "unique": dict(uc),
                               "groups": {k: dict(v) for k, v in g.items()},
                               "substances": sc, "rules": results},
                              ensure_ascii=False, indent=1, default=str),
                   encoding="utf-8")
    print(f"\n明细已写入 {out}")


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("-")]
    if not args:
        sys.exit("用法: python -X utf8 竞品覆盖测试/eval_nb.py <xlsx路径> [-v]")
    main(args[0], "-v" in sys.argv)
