import sys; sys.path.insert(0,"."); from universe import *
cond=Condition(); subs=universe(); print("universe",len(subs))
rows=[]
for f,s in subs.items():
    av=eng._ions_available(s,cond); sp=eng._split_for_ionic(f,cond) is not None
    sol = kb.solubility(s.cation.formula,s.anion.formula) if s.cation and s.anion else None
    if av!=sp: rows.append((f,s.category,sol,av,sp, f in kb.weak_electrolytes))
for r in rows: print(r)
print(len(rows))
