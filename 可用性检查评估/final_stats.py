"""最终复测：修复前后在同一 385,003 对上的对比与化学审计汇总。"""
import json, sys, collections
sys.path.insert(0, ".")
import audit as A
from missed import miss_scan

b = json.load(open("baseline/snapshot_frozen.json", encoding="utf8"))
a = json.load(open("final_snapshot.json", encoding="utf8"))
common = [k for k in b if k in a]
a = {k: a[k] for k in common}
b = {k: b[k] for k in common}
def reacts(v): return not v.startswith(("NR", "EXC"))
print(f"配对 {len(common)}：判反应 {sum(reacts(v) for v in b.values())} -> {sum(reacts(v) for v in a.values())}")
nr2r = sum(1 for k in common if not reacts(b[k]) and reacts(a[k]))
r2nr = sum(1 for k in common if reacts(b[k]) and not reacts(a[k]))
chg = sum(1 for k in common if reacts(b[k]) and reacts(a[k]) and b[k] != a[k])
print(f"  不反应->反应 {nr2r}；反应->不反应 {r2nr}；产物变化 {chg}")
for tag, snap in (("修复前", b), ("修复后", a)):
    hits = A.audit(snap)
    print(f"{tag} 审计：", {k: len(v) for k, v in sorted(hits.items())})
for tag, snap in (("修复前", b), ("修复后", a)):
    print(f"{tag} 漏检：", miss_scan(snap))
