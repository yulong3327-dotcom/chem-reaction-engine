"""漏检审计：两种可溶强电解质混合，按独立基准（oracle.py）必然生成沉淀或弱酸，引擎却判不反应。
用法: python -X utf8 missed.py <snapshot.json>"""
import sys, json, collections
sys.path.insert(0, "."); from universe import *; from oracle import oracle, STRONG_ACIDS, WEAK_ACID_OF
def ions_truth(f):
    """按独立基准判断该物质溶于水后的离子；None 表示不以离子大量存在。"""
    try: s = eng.parser.parse(f)
    except Exception: return None
    if not s.is_ionic or s.cation is None or s.anion is None: return None
    c, a = s.cation.formula, s.anion.formula
    if kb.coexistence_issue(c, a): return None   # 自身离子不能共存：该物质在水中不存在，谈不上"应反应"
    if c == "H+":
        return (c, a) if f in STRONG_ACIDS else None
    o = oracle(c, a)
    return (c, a) if o == "s" else None

def miss_scan(snap):
  miss = collections.defaultdict(list)
  for key, v in snap.items():
    if not v.startswith("NR"): continue
    x, y = key.split(" + ", 1)
    ix, iy = ions_truth(x), ions_truth(y)
    if not ix or not iy: continue
    for (c, _), (_, an) in ((ix, iy), (iy, ix)):
        if c == "H+" and an in WEAK_ACID_OF:
            miss["弱酸生成"].append(key); break
        if c != "H+" and oracle(c, an) == "i":
            miss["沉淀生成"].append(key); break
  return {k: len(v) for k, v in miss.items()}, miss

if __name__ == "__main__":
    snap = json.load(open(sys.argv[1], encoding="utf8"))
    summary, detail = miss_scan(snap)
    print("漏检合计", sum(summary.values()), summary)
    for k, v in detail.items():
        print(" ", k, v[:15])

if __name__ == "__main__":
    snap = json.load(open(sys.argv[1], encoding="utf8"))
    summary, detail = miss_scan(snap)
    print("漏检合计", sum(summary.values()), summary)
    for k, v in detail.items():
        print(" ", k, v[:15])
