"""化学可用性审计：对引擎输出做"守恒之外"的独立检查，找出通过守恒校验但化学上不成立的结果。

检查项（全部从 knowledge.json 已有规律推出，不引入逐条特例）：
  INPUT_INVALID   反应物在水中不能存在（双水解对 / 阳离子氧化自身阴离子），引擎却照常给出反应
  PRODUCT_DH      产物盐的阴阳离子构成完全双水解对（Al2(CO3)3、Fe(HCO3)3…）
  PRODUCT_REDOX   产物盐的阳离子能氧化自身阴离子（FeI3、Fe2(SO3)3…）
  PRODUCT_MUTUAL  总式产物之间仍能相互反应（引擎自身判定）——总式停在了非终态
  IONIC_SPLIT     同一物质：反应规则当它电离（_ions_available），离子方程式却不拆（或反之）
用法: python -X utf8 audit.py <snapshot.json> [report.json]
"""
import sys, json, re, collections
sys.path.insert(0, "."); from universe import *

_cache = {}
def parse(f):
    if f not in _cache:
        try: _cache[f] = eng.parser.parse(f)
        except Exception: _cache[f] = None
    return _cache[f]

def species_issue(f):
    """用知识库自身的共存判据检查物质能否在水溶液中存在（与引擎同一事实源）。"""
    s = parse(f)
    if s is None or not s.is_ionic or s.cation is None or s.anion is None:
        return None
    issue = kb.coexistence_issue(s.cation.formula, s.anion.formula)
    return {"hydrolysis": "DH", "redox": "REDOX"}.get(issue)


TERM = re.compile(r"^(\d*)(.+?)[↑↓]?$")
def sides(text):
    text = re.split(r"\s+\|\|\s+", text)[0]
    m = re.split(r"\s*=(?:[^=]*=)?\s*", text, maxsplit=1)
    if len(m) != 2: return None
    def terms(s): return [TERM.match(t.strip()).group(2) for t in s.split(" + ") if t.strip()]
    return terms(m[0]), terms(m[1])

_pair = {}
def mutual(p, q):
    k = (p, q) if p <= q else (q, p)
    if k not in _pair:
        try: _pair[k] = eng.predict(p, q).can_react
        except Exception: _pair[k] = False
    return _pair[k]

SKIP_MUTUAL = {"H2O"} | set(kb.gases)

def audit(snap):
    hits = collections.defaultdict(list)
    for key, val in snap.items():
        x, y = key.split(" + ", 1)
        if val.startswith(("NR", "EXC")):
            continue
        bad_in = [f for f in (x, y) if species_issue(f)]
        if bad_in:
            hits["INPUT_INVALID"].append((key, val)); continue
        for br in val.split(" || "):
            sd = sides(br)
            if sd is None: continue
            reac, prod = sd
            for p in prod:
                iss = species_issue(p)
                if iss: hits["PRODUCT_" + iss].append((key, br, p))
            ps = [p for p in prod if p not in SKIP_MUTUAL and p not in reac]
            for i in range(len(ps)):
                for j in range(i + 1, len(ps)):
                    if mutual(ps[i], ps[j]):
                        hits["PRODUCT_MUTUAL"].append((key, br, ps[i] + " / " + ps[j]))
    return hits

def ionic_split_mismatch(names):
    out = []
    cond = Condition()
    for f in names:
        s = parse(f)
        if s is None or not s.is_ionic: continue
        av = eng._ions_available(s, cond)
        sp = eng._split_for_ionic(f, cond) is not None
        sol = kb.solubility(s.cation.formula, s.anion.formula) if s.cation and s.anion else None
        if av != sp and sol != "slightly":      # 微溶物：作反应物拆、作沉淀不拆，属教材惯例
            out.append((f, "available" if av else "not-available", "split" if sp else "kept"))
    return out

if __name__ == "__main__":
    snap = json.load(open(sys.argv[1], encoding="utf8"))
    hits = audit(snap)
    names = sorted({k.split(" + ", 1)[0] for k in snap})
    hits["IONIC_SPLIT"] = ionic_split_mismatch(names)
    reacting = sum(1 for v in snap.values() if not v.startswith(("NR", "EXC")))
    print("组合", len(snap), "判反应", reacting)
    for k in sorted(hits):
        print(f"{k:16s} {len(hits[k])}")
    if len(sys.argv) > 2:
        json.dump({k: v for k, v in hits.items()}, open(sys.argv[2], "w", encoding="utf8"),
                  ensure_ascii=False, indent=1)
