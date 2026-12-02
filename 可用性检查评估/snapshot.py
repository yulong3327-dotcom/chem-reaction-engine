"""全组合快照：对真实物质宇宙两两调用 predict，记录每个分支的总方程式，用于修复前后逐条比对。
用法: python -X utf8 snapshot.py <out.json>"""
import sys, json, time; sys.path.insert(0, "."); from universe import *
from chemengine.models import Condition
subs = universe()
def real(f, s):
    if s.cation and s.cation.formula == "H+" and f not in kb.strong_acids \
            and f not in kb.molecular_substances and f not in kb.weak_electrolytes \
            and f not in ("HNO2", "HClO3", "HSCN", "HMnO4"):
        return False
    return True
names = sorted(f for f, s in subs.items() if real(f, s))
names += sorted(set(["H2O", "O2", "Cl2", "Br2", "I2", "S", "Fe", "Cu", "Zn", "Al", "Mg", "Na", "K", "Ag", "C", "H2", "SiO2", "CuO", "Fe2O3", "CaO", "Na2O", "Na2O2", "Al2O3", "MnO2"]) - set(names))
out = {}; t = time.time()
lo = int(sys.argv[2]) if len(sys.argv) > 2 else 0
hi = int(sys.argv[3]) if len(sys.argv) > 3 else len(names)
for i, x in enumerate(names):
    if i < lo or i >= hi:
        continue
    for y in names[i:]:
        try:
            r = eng.predict(x, y)
            if not r.can_react:
                v = "NR"
            else:
                v = " || ".join(
                    (br.overall.text if br.overall else (br.steps[-1].text if br.steps else "?"))
                    for br in r.branches if br.reacts) or "NR*"
        except Exception as e:
            v = "EXC " + type(e).__name__
        out[f"{x} + {y}"] = v
    if i % 100 == 0:
        print(f"[{lo}:{hi}] {i} {round(time.time()-t)}s", flush=True)
json.dump(out, open(sys.argv[1], "w", encoding="utf8"), ensure_ascii=False, indent=0)
print(len(names), len(out), round(time.time() - t), "s")
