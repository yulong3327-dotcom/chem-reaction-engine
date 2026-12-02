import sys,time,json,collections; sys.path.insert(0,"."); from universe import *
cond=Condition(); subs=universe()
# drop composer artefacts: H+ with oxo-metal anions etc. keep real ones
def real(f,s):
    if s.cation and s.cation.formula=="H+" and f not in kb.strong_acids and f not in kb.molecular_substances and f not in kb.weak_electrolytes and f not in ("HNO2","HClO3","HSCN","HMnO4"): return False
    return True
subs={f:s for f,s in subs.items() if real(f,s)}
unavail=[f for f,s in subs.items() if s.is_ionic and not eng._ions_available(s,cond)]
avail=[f for f,s in subs.items() if s.is_ionic and eng._ions_available(s,cond)]
print(len(subs),len(unavail),len(avail))
res=[];t=time.time()
for x in unavail:
    for y in avail+list(kb.molecular_substances):
        try: r=eng.predict(x,y)
        except Exception as e: res.append((x,y,'EXC',str(e)[:60]));continue
        if r.can_react:
            br=r.branches[0]; st=br.steps[0]
            res.append((x,y,st.tier if hasattr(st,'tier') else '?', str(br.overall or st)))
print(time.time()-t)
json.dump(res,open('./sweep.json','w',encoding='utf8'),ensure_ascii=False)
c=collections.Counter(r[2] for r in res); print(c)
