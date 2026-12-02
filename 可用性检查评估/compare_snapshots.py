"""修复前后快照比对：逐对给出变化，并按方向归类。"""
import json, sys, collections
b = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'baseline/snapshot_frozen.json', encoding='utf8'))
a = json.load(open(sys.argv[2] if len(sys.argv) > 2 else 'final_snapshot.json', encoding='utf8'))
common = [k for k in b if k in a]
print(f"对照组 {len(common)} 对（before {len(b)} / after {len(a)}）")
def reacts(v): return not v.startswith(("NR", "EXC"))
nr2r = r2nr = same_txt = diff_txt = 0
examples = collections.defaultdict(list)
a = {k: a[k] for k in common}
b = {k: b[k] for k in common}
for k in b:
    rb, ra = reacts(b[k]), reacts(a[k])
    if rb != ra:
        key = "NR-->REACT" if ra else "REACT-->NR"
        globals()[ 'nr2r' if ra else 'r2nr' ] += 1
        examples[key].append((k, b[k][:70], a[k][:70]))
    elif rb and b[k] != a[k]:
        diff_txt += 1
        examples["产物变化"].append((k, b[k][:70], a[k][:70]))
    elif rb:
        same_txt += 1
print(f"配对 {len(b)}：判反应 {sum(reacts(v) for v in b.values())} -> {sum(reacts(v) for v in a.values())}")
print(f"  判不反应 -> 判反应: {nr2r}")
print(f"  判反应 -> 判不反应: {r2nr}")
print(f"  反应结果不变: {same_txt}    反应但产物变化: {diff_txt}")
for key in ("NR-->REACT", "REACT-->NR", "产物变化"):
    print(f"  -- {key} 示例")
    for x in examples[key][:10]:
        print("    ", x[0], "|", x[1], "=>", x[2])
json.dump({k: v for k, v in examples.items()}, open("diff_examples.json", "w", encoding="utf8"),
          ensure_ascii=False, indent=1)
