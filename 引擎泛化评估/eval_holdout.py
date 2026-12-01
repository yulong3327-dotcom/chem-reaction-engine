# -*- coding: utf-8 -*-
"""留出集泛化评估：用不在任何已有测试集中的反应对检验规则引擎。

用法: python -X utf8 引擎泛化评估/eval_holdout.py [-v]

判定口径（与 tests/test_full_dataset.py 一致并加严）：
  PASS     某分支的产物集合覆盖全部期望核心产物（H2O 从宽）
  EXACT    在 PASS 基础上，该分支产物集合与期望完全一致（H2O 从宽）
  NOREACT  引擎判为不反应
  WRONG    给出了反应，但产物不符
  INVALID  输出不守恒
  ERROR    抛异常
反例（期望=不反应）：引擎判不反应记为 PASS，否则记为 FALSE_POS。
"""
from __future__ import annotations

import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

from test_full_dataset import (  # noqa: E402
    Case, _norm, branch_products, build_condition_variants, engine,
)
from chemengine.validate import result_errors  # noqa: E402

HERE = Path(__file__).resolve().parent


def load(path: Path) -> list[Case]:
    out = []
    for line in path.read_text(encoding="utf-8").splitlines():
        p = [x.strip() for x in line.split("|")]
        if len(p) != 7 or p[0] == "ID":
            continue
        out.append(Case(p[0], p[1], p[2], p[3],
                        [x.strip() for x in p[4].split(",")], p[5], p[6]))
    return out


def hit(prods: set[str], expected: list[str]) -> bool:
    need = [p for p in expected if p != "H2O"]
    return all(any(e in prods for e in _norm(p)) for p in need)


def exact(prods: set[str], expected: list[str]) -> bool:
    exp = set()
    for p in expected:
        exp |= _norm(p)
    return all(any(q in _norm(p) or q == p for p in expected) or q == "H2O"
               for q in prods) and hit(prods, expected)


def eval_pair(case: Case) -> tuple[str, str]:
    negative = case.expected == ["不反应"]
    try:
        reacted, preds = False, set()
        for kw in build_condition_variants(case):
            r = engine.predict(case.a, case.b, **kw)
            if not r.can_react:
                last_reason = r.reason
                continue
            reacted = True
            errs = result_errors(r, engine.kb)
            if errs and not negative:
                return "INVALID", "; ".join(errs[:2])
            for prods in branch_products(r):
                preds |= prods
                if not negative and hit(prods, case.expected):
                    return ("EXACT" if exact(prods, case.expected) else "PASS",
                            "+".join(sorted(prods)))
        if negative:
            return ("PASS", "") if not reacted else ("FALSE_POS", "+".join(sorted(preds)))
        if not reacted:
            return "NOREACT", last_reason[:50]
        return "WRONG", "预测=" + "+".join(sorted(preds))
    except Exception as e:  # noqa: BLE001
        return "ERROR", f"{type(e).__name__}: {e}"


def eval_decomp() -> list[tuple[str, str, str, str]]:
    rows = []
    for line in (HERE / "留出分解集D.txt").read_text(encoding="utf-8").splitlines():
        p = [x.strip() for x in line.split("|")]
        if p[0] == "ID":
            continue
        cid, sub, cond, exp = p[0], p[1], p[2], [x.strip() for x in p[3].split(",")]
        temp = "高温" if "高温" in cond else ("加热" if "加热" in cond else None)
        extra = "光照" if "光照" in cond else None
        try:
            r = engine.predict_decomposition(sub, temp, extra)
            if not r.can_react:
                rows.append((cid, sub, "NOREACT", r.reason[:40]))
                continue
            prods = branch_products(r)[0]
            rows.append((cid, sub, "PASS" if hit(prods, exp) else "WRONG",
                         "+".join(sorted(prods))))
        except Exception as e:  # noqa: BLE001
            rows.append((cid, sub, "ERROR", str(e)[:40]))
    return rows


def main(verbose: bool) -> None:
    cases = load(HERE / "留出测试集H.txt")
    pos = [c for c in cases if c.expected != ["不反应"]]
    neg = [c for c in cases if c.expected == ["不反应"]]
    res = {c.cid: eval_pair(c) for c in cases}

    cnt = Counter(res[c.cid][0] for c in pos)
    ok = cnt["PASS"] + cnt["EXACT"]
    print(f"== 双反应物正例 {len(pos)} 例：通过 {ok}（{ok/len(pos):.1%}），"
          f"其中产物完全一致 {cnt['EXACT']}")
    for k in ("NOREACT", "WRONG", "INVALID", "ERROR"):
        print(f"   {k}: {cnt[k]}")
    ncnt = Counter(res[c.cid][0] for c in neg)
    print(f"== 反例（应不反应）{len(neg)} 例：正确 {ncnt['PASS']}，"
          f"误报反应 {ncnt['FALSE_POS']}，异常 {ncnt['ERROR']}")

    by_type: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    for c in pos:
        by_type[c.rtype][1] += 1
        by_type[c.rtype][0] += res[c.cid][0] in ("PASS", "EXACT")
    print("\n== 按类型")
    for t, (a, n) in sorted(by_type.items(), key=lambda kv: kv[1][0] / kv[1][1]):
        print(f"   {t:<16} {a}/{n}")

    print("\n== 失败明细")
    for c in cases:
        st, d = res[c.cid]
        if st not in ("PASS", "EXACT") or verbose:
            print(f"   {c.cid} {st:<9} {c.a} + {c.b} [{c.cond_text}] "
                  f"期望={','.join(c.expected)} | {d}")

    drows = eval_decomp()
    dok = sum(r[2] == "PASS" for r in drows)
    print(f"\n== 分解留出集 {len(drows)} 例：通过 {dok}")
    for r in drows:
        if r[2] != "PASS" or verbose:
            print(f"   {r[0]} {r[2]:<8} {r[1]} | {r[3]}")


if __name__ == "__main__":
    main("-v" in sys.argv)
