import json, glob
out = {}
for f in sorted(glob.glob("shard*.json")):
    out.update(json.load(open(f, encoding="utf8")))
json.dump(out, open("after_snapshot.json", "w", encoding="utf8"), ensure_ascii=False, indent=0)
print("merged", len(out))
