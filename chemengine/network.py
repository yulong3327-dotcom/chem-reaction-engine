# -*- coding: utf-8 -*-
"""多反应物反应网络求解。

三种及以上物质在同一溶液中混合时，教材按"粒子之间按反应优先级依次反应"来分析：

    1. 酸碱中和最先发生（H+ 与 OH-）
    2. 酸溶解碱性氧化物 / 难溶碱 / 难溶盐
    3. 氧化还原：氧化性最强的氧化剂先反应（Fe3+ 先于 H+ 氧化 Fe）
    4. 复分解（沉淀、气体、弱电解质）
    5. 物质与溶剂水反应（Na2O2、CaO、Na 等）

求解器把"反应物 + 已生成的产物"视为当前体系中的物质，按上述优先级
反复挑选一对可以反应的物质（调用双反应物推理 `_react_once`），直到每种
给定反应物都至少参与过一次反应；之后再"沉降"：若最终产物两两之间还能
反应（Fe(OH)2 与 O2、Mg(OH)2 与剩余酸……），继续追加反应步骤。

接受一个解需同时满足：
  - 每种给定的非水反应物都出现在总方程式的反应物中（不丢反应物）
  - 总方程式中不剩余彼此能反应的产物（逸出的气体与 H2O 除外）
  - 所有步骤都是水溶液反应（不混入点燃、高温、气相特例）
"""
from __future__ import annotations

from typing import TYPE_CHECKING

from .models import Condition, Equation, ReactionBranch, TEMP_ROOM

if TYPE_CHECKING:  # pragma: no cover
    from .engine import ReactionEngine
    from .models import Substance

_MAX_EXPANSIONS = 400       # 搜索节点上限，防止组合爆炸
_MAX_SETTLE = 3             # 沉降阶段最多追加的步骤数
_BRANCH_WIDTH = 4           # 每个节点最多尝试的候选步骤数

# 与 H2O 反应才有意义的物质：生成强碱或放出气体（Na2O2、Na、CaO、CaC2 …）
_WATER_TIERS = {"special", "binary_hydrolysis", "basic_oxide"}


class ReactionNetwork:
    def __init__(self, engine: "ReactionEngine", cond: Condition) -> None:
        self.e = engine
        self.kb = engine.kb
        self.cond = cond
        self._cache: dict[tuple[str, str], Equation | None] = {}
        self._subs: dict[str, "Substance | None"] = {}
        self._expansions = 0

    # ------------------------------------------------------------ 基础工具
    def _sub(self, f: str):
        if f not in self._subs:
            try:
                self._subs[f] = self.e.parser.parse(f)
            except Exception:  # noqa: BLE001
                self._subs[f] = None
        return self._subs[f]

    def _step(self, x: str, y: str) -> Equation | None:
        """x 与 y 在水溶液中的单步反应（缓存）；排除非水体系与需要加热的步骤。"""
        key = (x, y) if x <= y else (y, x)
        if key in self._cache:
            return self._cache[key]
        from .engine import _NoReaction  # 延迟导入避免环
        eq = None
        sx, sy = self._sub(x), self._sub(y)
        # K/Na/Ca/Ba 投入溶液先与水反应：与盐/碱的直接反应不成立（须经 H2O 一步生成强碱）
        for m, o in ((sx, sy), (sy, sx)):
            if (m is not None and o is not None and m.category == "element"
                    and m.formula in self.kb.active_metals_water_first
                    and o.formula != "H2O"
                    and not (o.cation is not None and o.cation.formula == "H+")):
                self._cache[key] = None
                return None
        if sx is not None and sy is not None:
            try:
                eq = self.e._react_once(sx, sy, self.cond)
            except Exception:  # noqa: BLE001
                eq = None
            if isinstance(eq, _NoReaction) or eq is None or eq.non_aqueous:
                eq = None
            elif eq.condition_label and self.cond.temperature == TEMP_ROOM:
                eq = None
            elif eq is not None and not (set(eq.reactant_dict()) & {x, y}):
                eq = None
        self._cache[key] = eq
        return eq

    def settle(self, eq: Equation, reactants: list[str]) -> ReactionBranch:
        """对已得到的单步结果做沉降：产物之间若还能反应，追加步骤并重算总式。"""
        targets = [f for f in dict.fromkeys(reactants) if f != "H2O"
                   and f in eq.reactant_dict()]
        br = self._finish(targets, [eq])
        return br if br is not None else ReactionBranch(steps=[eq])

    def solve_with_spectators(self, reactants: list[str]) -> ReactionBranch | None:
        """部分反应物完全不参与反应时（KNO3 + FeCl3 + Zn 中的 KNO3），对其余反应物求解。

        被排除的物质必须与其他反应物、水以及求解所得的全部产物都不反应，
        结果中注明它是旁观物质。
        """
        targets = [f for f in dict.fromkeys(reactants) if f != "H2O"]
        if len(targets) < 3:
            return None
        for idle in targets:
            # 只有知识库能完整判断其反应性的物质（离子化合物、单质、已收录分子）才能判为旁观；
            # 未收录的有机物等"不认识"不等于"不反应"
            sub = self._sub(idle)
            if sub is None or (not sub.is_ionic and sub.category not in ("element", "water")
                               and idle not in self.kb.molecular_substances):
                continue
            if sub.category == "element" and len(sub.composition) == 1                     and idle not in self.kb.metal_activity and idle not in self.kb.gases:
                continue
            rest = [t for t in targets if t != idle]
            if any(self._step(idle, x) is not None for x in rest + ["H2O"]):
                continue
            self._expansions = 0
            br = self._dfs(rest, [], set())
            if br is None:
                continue
            final = br.overall or br.steps[-1]
            if any(self._step(idle, p) is not None for p in final.product_dict()):
                continue
            note = f"{idle} 不参与反应（与体系中其他物质及生成物均不反应，作旁观物质）"
            final.notes = list(final.notes) + [note]
            br.description = note
            return br
        return None

    def _is_acid(self, s) -> bool:
        return (s.category in ("acid", "weak_acid")
                or (s.cation is not None and s.cation.formula == "H+"))

    def _is_base(self, s) -> bool:
        return (s.category in ("base", "weak_base")
                or (s.anion is not None and s.anion.formula == "OH-"))

    def _oxidant_rank(self, *formulas: str) -> float:
        best = 99.0
        for f in formulas:
            s = self._sub(f)
            if s is None:
                continue
            parts = [i.formula for i, _ in s.ions] if s.is_ionic else [f]
            for p in parts:
                for c in self.kb.couples_by_ox(p):
                    if c.ox_active:
                        best = min(best, c.rank)
        return best

    def _priority(self, x: str, y: str, eq: Equation) -> float:
        sx, sy = self._sub(x), self._sub(y)
        if "H2O" in (x, y):
            return 6.0
        tier = eq.tier
        products = eq.product_dict()
        if ("H2O" in products and sx is not None and sy is not None
                and ((self._is_acid(sx) and self._is_base(sy))
                     or (self._is_acid(sy) and self._is_base(sx)))
                and tier not in ("redox", "oxidizing_acid")):
            return 0.0
        if tier in ("basic_oxide", "insoluble_salt_acid", "amphoteric"):
            return 1.0
        if tier in ("redox", "oxidizing_acid", "comproportionation"):
            return 2.0 + self._oxidant_rank(x, y) / 100.0
        return 3.0

    def _gaseous(self, f: str) -> bool:
        return f in self.kb.gases

    def _incompatible_pair(self, products: list[str]) -> tuple[str, str] | None:
        """返回总式产物中仍能彼此反应的一对（逸出气体、H2O 不计）。"""
        pool = [p for p in products if p != "H2O"]
        for i, x in enumerate(pool):
            for y in pool[i + 1:]:
                eq = self._step(x, y)
                if eq is None:
                    continue
                # 逸出的气体只在发生氧化还原时才算与溶液中的物质"共存冲突"
                # （Na2O2 放出的 O2 把 Fe(OH)2 氧化；CO2 与碳酸盐的转化取决于用量，不追加）
                if (self._gaseous(x) or self._gaseous(y)) and eq.tier not in ("redox", "special"):
                    continue
                if (self._gaseous(x) or self._gaseous(y)) and eq.tier == "special"                         and not any(self.kb.couples_by_ox(g) for g in (x, y) if self._gaseous(g)):
                    continue
                return x, y
        return None

    # ------------------------------------------------------------ 搜索
    def solve(self, reactants: list[str]) -> ReactionBranch | None:
        targets = [f for f in dict.fromkeys(reactants) if f != "H2O"]
        if len(targets) < 2:
            return None
        return self._dfs(targets, [], set())

    def _candidates(self, targets: list[str], steps: list[Equation],
                    used: set[str]) -> list[tuple[float, str, str, Equation]]:
        produced: list[str] = []
        for eq in steps:
            for f in eq.product_dict():
                if f != "H2O" and f not in produced:
                    produced.append(f)
        available = list(dict.fromkeys(targets + produced))
        out: list[tuple[float, str, str, Equation]] = []
        seen: set[tuple[str, str]] = set()
        for u in targets:
            if u in used:
                continue
            partners = [v for v in available if v != u] + ["H2O"]
            for v in partners:
                key = (u, v) if u <= v else (v, u)
                if key in seen:
                    continue
                seen.add(key)
                eq = self._step(u, v)
                if eq is None:
                    continue
                if v == "H2O" and not self._water_step_ok(eq):
                    continue
                out.append((self._priority(u, v, eq), u, v, eq))
        out.sort(key=lambda t: t[0])
        return out

    def _water_step_ok(self, eq: Equation) -> bool:
        if eq.tier not in _WATER_TIERS:
            return False
        products = eq.product_dict()
        return (any(p in self.kb.strong_bases for p in products)
                or any(p in ("H2", "O2", "C2H2", "NH3", "PH3", "H2S") for p in products))

    def _dfs(self, targets: list[str], steps: list[Equation],
             used: set[str]) -> ReactionBranch | None:
        self._expansions += 1
        if self._expansions > _MAX_EXPANSIONS or len(steps) > len(targets) + 1:
            return None
        if all(t in used for t in targets):
            return self._finish(targets, steps)
        for _, u, v, eq in self._candidates(targets, steps, used)[:_BRANCH_WIDTH]:
            new_used = used | ({u, v} & set(targets))
            res = self._dfs(targets, steps + [eq], new_used)
            if res is not None:
                return res
        return None

    @staticmethod
    def _futile(steps: list[Equation]) -> bool:
        """后一步重新生成前一步的两种及以上反应物，说明两步互为逆过程（无效循环）。"""
        for i, early in enumerate(steps):
            consumed = set(early.reactant_dict()) - {"H2O"}
            for late in steps[i + 1:]:
                if len(consumed & set(late.product_dict())) >= 2:
                    return True
        return False

    def _finish(self, targets: list[str], steps: list[Equation]) -> ReactionBranch | None:
        steps = list(steps)
        if self._futile(steps):
            return None
        for _ in range(_MAX_SETTLE + 1):
            overall = self._overall(steps, targets)
            if overall is None:
                return None
            if not all(t in overall.reactant_dict() for t in targets):
                return None
            pair = self._incompatible_pair(list(overall.product_dict()))
            if pair is None:
                if len(steps) == 1:
                    return ReactionBranch(steps=steps)
                return ReactionBranch(steps=steps, overall=overall)
            eq = self._step(*pair)
            if eq is None or len(steps) >= len(targets) + _MAX_SETTLE:
                return None
            steps.append(eq)
        return None

    def _overall(self, steps: list[Equation], targets: list[str] | None = None
                 ) -> Equation | None:
        """把各步按正整数倍数叠加成总式。

        顺序合并只按一个共享物质缩放，遇到"一步同时消耗两种中间产物"
        （O2 + 4Fe(OH)2）或"反应物被后续步骤重新生成"（NaHCO3）时会算错。
        这里枚举每步倍数 k_i ∈ [1, 6]，要求：
          - 每种给定反应物净消耗（> 0）
          - 中间产物净量 ≥ 0（不能凭空出现在反应物一侧）
        在满足条件的组合中取剩余中间产物最少、倍数之和最小者。
        """
        if len(steps) == 1:
            return steps[0]
        from collections import Counter
        from itertools import product as iproduct
        targets = targets or []
        vecs = []
        for st in steps:
            v = Counter()
            for c, f in st.reactants:
                v[f] -= c
            for c, f in st.products:
                v[f] += c
            vecs.append(v)
        species = set().union(*vecs)
        produced = {f for st in steps for f in st.product_dict()}
        best = None
        for ks in iproduct(range(1, 7), repeat=len(steps)):
            net = Counter()
            for k, v in zip(ks, vecs):
                for f, n in v.items():
                    net[f] += k * n
            if any(net[t] >= 0 for t in targets):
                continue
            if any(net[f] < 0 for f in species
                   if f not in targets and f != "H2O"):
                continue
            leftover = sum(net[f] for f in produced
                           if f not in targets and f != "H2O" and net[f] > 0
                           and any(f in st.reactant_dict() for st in steps))
            key = (leftover, sum(ks))
            if best is None or key < best[0]:
                best = (key, net)
        if best is None:
            return None
        net = best[1]
        acc_r = Counter({f: -n for f, n in net.items() if n < 0})
        acc_p = Counter({f: n for f, n in net.items() if n > 0})
        try:
            return self.e._equation_from_counts(acc_r, acc_p, steps, self.cond)
        except Exception:  # noqa: BLE001
            return None
