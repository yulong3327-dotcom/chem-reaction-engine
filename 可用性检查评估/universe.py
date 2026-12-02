import sys; sys.path.insert(0, r"E:/15引擎设计库")
from chemengine import ReactionEngine, KnowledgeBase
from chemengine.models import Condition
eng = ReactionEngine(KnowledgeBase()); kb = eng.kb
def universe():
    cats=[i for i in kb.ions.values() if i.charge>0]; ans=[i for i in kb.ions.values() if i.charge<0]
    out=set()
    for c in cats:
        for a in ans:
            f=eng._compose_salt(c,a)
            out.add(f)
    out |= set(kb.molecular_substances) | set(kb.weak_electrolytes) | set(kb.strong_acids)|set(kb.strong_bases)
    subs={}
    for f in sorted(out):
        try:
            s=eng.parser.parse(f); subs[f]=s
        except Exception as e: pass
    return subs
