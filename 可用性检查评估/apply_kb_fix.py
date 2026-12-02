"""一次性数据修复：可用性（溶解度/酸强度）事实表的域缺口与错误。"""
import json, collections
p = 'chemengine/data/knowledge.json'
d = json.load(open(p, encoding='utf8'), object_pairs_hook=collections.OrderedDict)
ions = {i['formula']: i for i in d['ions']}
sr = d['solubility_rules']
# 0. 溶解性表只允许以阴离子为键（"Sn4+": {} 会让 solubility() 抛 KeyError）
for k in [k for k in sr if k not in ions or ions[k]['charge'] >= 0]:
    del sr[k]
# 1. 全表通行规律单点声明
d['always_soluble_cations'] = ["Na+", "K+", "Rb+", "Cs+", "NH4+"]
d['always_soluble_exempt_anions'] = []
def exc(an):
    return sr[an].setdefault('exceptions', {})
for an in sr:                       # 被通行规律覆盖的冗余例外
    for c in ('Rb+', 'Cs+'):
        exc(an).pop(c, None)
# 2. 具体数据错误（与独立基准 oracle.py 逐条核对）
exc('CO3^2-').update({'Mg2+': 'slightly', 'Li+': 'slightly'})
exc('SO3^2-').update({'Li+': 'soluble'})
exc('S2-').update({'Li+': 'soluble'})
exc('SiO3^2-').update({'Li+': 'insoluble'})
exc('PO4^3-').update({'Li+': 'insoluble'})
exc('C2O4^2-').update({'Li+': 'soluble'})
exc('F-').update({'Li+': 'slightly', 'Pb2+': 'insoluble'})
exc('I-').update({'Hg2+': 'insoluble'})
exc('SCN-').update({'Hg2+': 'insoluble'})
exc('S2O3^2-').update({'Ag+': 'insoluble', 'Pb2+': 'insoluble'})
# 3. 缺失的阴离子规则（缺规则 = 默认全溶，AgIO3、Ba(IO3)2 被当成可溶）
sr['NO2-'] = {'default': 'soluble', 'exceptions': {'Ag+': 'slightly'}}
sr['BrO3-'] = {'default': 'soluble', 'exceptions': {'Ag+': 'slightly', 'Ba2+': 'slightly', 'Pb2+': 'slightly'}}
sr['IO3-'] = {'default': 'soluble', 'exceptions': {'Ag+': 'insoluble', 'Ba2+': 'insoluble', 'Pb2+': 'insoluble', 'Hg2+': 'insoluble', 'Ca2+': 'slightly'}}
# 4. 酸强度表的域缺口：凡离子表里 H+ 能与之成酸的阴离子，都必须明确是强酸还是弱酸
for a in ('HClO3', 'HBrO3', 'HIO3', 'HMnO4', 'H2Cr2O7', 'HSCN'):
    if a not in d['strong_acids']:
        d['strong_acids'].append(a)
d['molecular_substances']['HNO2'] = 'weak_acid'
if 'HNO2' not in d['weak_electrolytes']:
    d['weak_electrolytes'].append('HNO2')
d['anion_to_acid']['NO2-'] = 'HNO2'
d['anion_pka']['NO2-'] = 3.3
for an, ac in (('ClO3-', 'HClO3'), ('BrO3-', 'HBrO3'), ('IO3-', 'HIO3'), ('MnO4-', 'HMnO4'),
               ('Cr2O7^2-', 'H2Cr2O7')):
    d['anion_to_acid'].setdefault(an, ac)
# 5. Ksp 补齐（新难溶物的沉淀转化方向）
d['ksp'].update({'AgIO3': 3.0e-8, 'Ba(IO3)2': 1.5e-9, 'Pb(IO3)2': 2.5e-13, 'Li2CO3': 8.2e-4,
                 'Li3PO4': 2.4e-11, 'PbF2': 3.3e-8, 'HgI2': 2.9e-29, 'Ag2S2O3': 1e-13})
json.dump(d, open(p, 'w', encoding='utf8'), ensure_ascii=False, indent=2)
print('ok')
