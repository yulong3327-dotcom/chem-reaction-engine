import sys; sys.path.insert(0,"."); from universe import *; from oracle import oracle
M={"soluble":"s","slightly":"sl","insoluble":"i"}
cats=[i.formula for i in kb.ions.values() if i.charge>0]; ans=[i.formula for i in kb.ions.values() if i.charge<0]
fn=[];fp=[];tot=0
for c in cats:
  for a in ans:
    o=oracle(c,a)
    if o is None: continue
    tot+=1; e=M[kb.solubility(c,a)]
    av_e = e in("s","sl"); av_o=o in("s","sl")
    if av_e and not av_o: fp.append((c,a,e,o))
    elif av_o and not av_e: fn.append((c,a,e,o))
print("pairs judged",tot)
print("假阳性(引擎认为可电离,实为难溶):",len(fp));[print("  ",x) for x in fp]
print("假阴性(引擎认为难溶,实为可溶):",len(fn));[print("  ",x) for x in fn]
