"""化学式解析器与条件解析。

- parse_formula: 状态机/递归下降解析带括号化学式 -> 元素组成
- FormulaParser.parse: 化学式 -> Substance（自动拆离子、分类、标化合价）
不依赖硬编码的"化学式->组成"字典；离子拆分依据知识库中的离子表自动匹配。
"""
from __future__ import annotations

import re

from .models import (
    AMOUNT_EQUAL, AMOUNT_EXCESS, AMOUNT_LITTLE,
    Composition, Condition, Ion, Substance,
    TEMP_HEAT, TEMP_HIGH, TEMP_IGNITE, TEMP_ROOM,
)
from .knowledge import KnowledgeBase

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)|(\()|(\))(\d*)|(\[)|(\])(\d*)")


class FormulaError(ValueError):
    pass


def parse_formula(formula: str) -> Composition:
    """递归下降解析化学式（支持 () 与 [] 嵌套）为元素组成。

    示例: "Al2(SO4)3" -> {"Al": 2, "S": 3, "O": 12}
    """
    s = formula.strip()
    # 去掉结晶水的点号写法: CuSO4·5H2O
    if "·" in s or "." in s:
        parts = re.split(r"[·.]", s)
        total: Composition = {}
        for p in parts:
            m = re.match(r"^(\d+)(.+)$", p)
            mult, body = (int(m.group(1)), m.group(2)) if m else (1, p)
            for el, n in parse_formula(body).items():
                total[el] = total.get(el, 0) + n * mult
        return total

    pos = 0

    def parse_group(end: str | None) -> Composition:
        nonlocal pos
        comp: Composition = {}

        def add(sub: Composition, mult: int) -> None:
            for el, n in sub.items():
                comp[el] = comp.get(el, 0) + n * mult

        while pos < len(s):
            ch = s[pos]
            if ch in ")]":
                if end is None or ch != end:
                    raise FormulaError(f"括号不匹配: {formula}")
                return comp
            if ch == "(":
                pos += 1
                inner = parse_group(")")
                pos += 1  # 吃掉 ')'
                mult, pos2 = _read_int(s, pos)
                pos = pos2
                add(inner, mult)
            elif ch == "[":
                pos += 1
                inner = parse_group("]")
                pos += 1
                mult, pos2 = _read_int(s, pos)
                pos = pos2
                add(inner, mult)
            elif ch.isupper():
                m = re.match(r"([A-Z][a-z]?)(\d*)", s[pos:])
                if not m:
                    raise FormulaError(f"无法解析: {formula} 位置 {pos}")
                el = m.group(1)
                n = int(m.group(2)) if m.group(2) else 1
                pos += m.end()
                comp[el] = comp.get(el, 0) + n
            else:
                raise FormulaError(f"非法字符 '{ch}' 于 {formula}")
        if end is not None:
            raise FormulaError(f"括号未闭合: {formula}")
        return comp

    result = parse_group(None)
    if not result:
        raise FormulaError(f"空化学式: {formula}")
    return result


def _read_int(s: str, pos: int) -> tuple[int, int]:
    m = re.match(r"\d+", s[pos:])
    if m:
        return int(m.group(0)), pos + m.end()
    return 1, pos


def _comp_sub(a: Composition, b: Composition, times: int) -> Composition | None:
    """a - b*times；任一元素不足返回 None。"""
    out = dict(a)
    for el, n in b.items():
        have = out.get(el, 0) - n * times
        if have < 0:
            return None
        if have == 0:
            out.pop(el, None)
        else:
            out[el] = have
    return out


class FormulaParser:
    """化学式 -> Substance。离子拆分通过"组成匹配"自动完成。"""

    # 常见的非规范书写：NH3H2O / NH3.H2O 都是一水合氨（弱碱），不能拆成 NH4+ + OH- 的强碱
    _ALIASES = {
        "NH3H2O": "NH3·H2O", "NH3.H2O": "NH3·H2O", "NH4OH": "NH3·H2O",
        "CuCO3·Cu(OH)2": "Cu2(OH)2CO3", "CuCO3.Cu(OH)2": "Cu2(OH)2CO3",
    }

    def __init__(self, kb: KnowledgeBase) -> None:
        self.kb = kb
        self._cache: dict[str, Substance] = {}

    def canonical(self, formula: str) -> str:
        """别名归一化为知识库中的规范写法（NH4OH -> NH3·H2O）。"""
        return self._ALIASES.get(formula.strip(), formula.strip())

    def parse(self, formula: str) -> Substance:
        formula = self.canonical(formula)
        # 反应网络会对同一化学式反复解析（多步推理里上千次）；
        # Substance 解析后只读，缓存共享安全。
        cached = self._cache.get(formula)
        if cached is not None:
            return cached
        comp = parse_formula(formula)
        sub = Substance(formula=formula, composition=comp)
        self._classify_and_split(sub)
        self._cache[formula] = sub
        return sub

    # ------------------------------------------------------------------
    def _classify_and_split(self, sub: Substance) -> None:
        comp = sub.composition
        f = sub.formula
        if len(comp) == 1:
            sub.category = "element"
            return
        if f == "H2O":
            sub.category = "water"
            return
        # 碱式碳酸盐的晶格含有两种阴离子，不能按普通二元盐拆分。
        lattice = self.kb.basic_carbonates.get(f)
        if lattice is not None:
            sub.ions = [(self.kb.ion(formula), count) for formula, count in lattice.items()]
            sub.category = "basic_salt"
            return
        if f in self.kb.molecular_substances:
            sub.category = self.kb.molecular_substances[f]
            # 分子态弱酸等不拆离子
            return
        # 尝试用知识库离子表做"阳离子 x a + 阴离子 x b == 组成 且 电荷守恒"的拆分
        split = self._split_ions(comp, f)
        if split is not None:
            cat_ion, a, an_ion, b = split
            sub.ions = [(cat_ion, a), (an_ion, b)]
            sub.category = self._ionic_category(cat_ion, an_ion)
        # 拆不开则保持 molecular（如 CO2、NH3 等已在表中，兜底不报错）

    def _split_ions(
        self, comp: Composition, formula: str
    ) -> tuple[Ion, int, Ion, int] | None:
        cations = [i for i in self.kb.ions.values() if i.charge > 0]
        anions = [i for i in self.kb.ions.values() if i.charge < 0]
        # 优先尝试多原子离子（组成更大的优先），避免 NH4+ 被拆成 N+H
        cations.sort(key=lambda i: -sum(i.composition.values()))
        anions.sort(key=lambda i: -sum(i.composition.values()))
        # 含碳离子（CH3COO-、HCO3-、C2O4^2- …）必须在化学式中按原样出现：
        # 否则葡萄糖 C6H12O6 会按组成被拆成 3H+ + 3CH3COO-
        def _literal_ok(ion: Ion) -> bool:
            return "C" not in ion.composition or ion.group in formula
        cations = [i for i in cations if _literal_ok(i)]
        anions = [i for i in anions if _literal_ok(i)]
        best: tuple[Ion, int, Ion, int] | None = None
        for cat in cations:
            for a in range(1, 13):
                rest = _comp_sub(comp, cat.composition, a)
                if rest is None:
                    break
                for an in anions:
                    for b in range(1, 13):
                        rest2 = _comp_sub(rest, an.composition, b)
                        if rest2 is None:
                            break
                        if not rest2 and cat.charge * a + an.charge * b == 0:
                            # 强酸应取完全电离形式（H2SO4 -> 2H+ + SO4^2-）
                            acid_form = (cat.formula == "H+"
                                         and an.formula in self.kb.acid_anion_to_normal)
                            # 两性氢氧化物写作 M(OH)n 时按碱拆分（Zn(OH)2 -> Zn2+ + 2OH-），
                            # 不能拆成 2H+ + ZnO2^2- 的"锌酸"
                            meta_acid = (cat.formula == "H+" and "(OH)" in formula)
                            key = (1 if acid_form or meta_acid else 0, a + b)
                            if best is None or key < best_key:
                                best = (cat, a, an, b)
                                best_key = key
        return best

    @staticmethod
    def _ionic_category(cat: Ion, an: Ion) -> str:
        if an.formula == "OH-":
            return "base"
        if cat.formula == "H+":
            return "acid"
        if an.formula == "O2-":
            return "oxide"
        return "salt"


# ----------------------------------------------------------------------
# 条件解析：从自由文本片段归一化为 Condition
_TEMP_WORDS = {
    "常温": TEMP_ROOM, "加热": TEMP_HEAT, "高温": TEMP_HIGH,
    "点燃": TEMP_IGNITE, "Δ": TEMP_HEAT, "煮沸": TEMP_HEAT,
}


def parse_condition(
    a: str,
    b: str,
    temperature: str | None = None,
    medium: str | None = None,
    concentration: dict[str, str] | None = None,
    amounts: dict[str, str] | None = None,
) -> Condition:
    """构造 Condition；temperature 支持别名归一化。

    也支持在物质名里内联书写，如 "浓HNO3"、"过量NaOH"，由 strip_inline_markers 处理。
    """
    cond = Condition()
    if temperature:
        cond.temperature = _TEMP_WORDS.get(temperature, temperature)
    if medium:
        cond.medium = medium
    if concentration:
        cond.concentration.update(concentration)
    if amounts:
        for k, v in amounts.items():
            if v in (AMOUNT_EXCESS, AMOUNT_LITTLE, AMOUNT_EQUAL):
                cond.amounts[k] = v
    return cond


def strip_inline_markers(name: str, cond: Condition) -> str:
    """剥离 "浓/稀/过量/少量" 等内联前缀并写入 Condition，返回纯化学式。"""
    s = name.strip()
    changed = True
    while changed:
        changed = False
        for marker in ("过量", "少量", "足量"):
            if s.startswith(marker):
                s = s[len(marker):].strip()
                cond.amounts[s] = AMOUNT_EXCESS if marker in ("过量", "足量") else AMOUNT_LITTLE
                changed = True
        for marker in ("浓", "稀"):
            if s.startswith(marker):
                s = s[len(marker):].strip()
                cond.concentration[s] = marker
                changed = True
    return s
