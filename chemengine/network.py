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

from .models import AMOUNT_EXCESS, Condition, Equation, ReactionBranch, TEMP_ROOM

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
        self.search_limited = False
        self.partial: ReactionBranch | None = None

    # ------------------------------------------------------------ 基础工具
    def _sub(self, f: str):
        if f not in self._subs:
            try:
                self._subs[f] = self.e.parser.parse(f)
            except ValueError:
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
            eq = self.e._react_once(sx, sy, self.cond)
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
        """排除可旁观的强电解质后，验证完整反应及产物的相容性。"""
        targets = [f for f in dict.fromkeys(reactants) if f != "H2O"]
        inert = [f for f in targets if self._compatible_electrolyte(f, reactants)]
        if not inert or len(inert) == len(targets):
            return None
        rest = [f for f in targets if f not in inert]
        br: ReactionBranch | None
        if len(rest) == 1 and "H2O" in reactants:
            # 剩下唯一的反应物只是"与水反应"（CaO + H2O + KNO3）
            eq = self._step(rest[0], "H2O")
            br = self._finish(rest, [eq]) if eq is not None else None
        elif len(rest) >= 2:
            self._expansions = 0
            br = self._dfs(rest, [], set())
        else:
            br = None
        if br is None:
            return None
        return br if self.account_for_feeds(br, reactants) else None

    def _compatible_electrolyte(self, formula: str, context: list[str]) -> bool:
        ions = self.e._split_for_ionic(formula, self.cond)
        if not ions or any(f not in self.kb.spectator_ions for f, _ in ions):
            return False
        targets = sorted((set(context) | {"H2O"}) - {formula})
        if any(self._step(formula, f) is not None for f in targets):
            return False
        subs = [self._sub(f) for f in targets]
        subs = [sub for sub in subs if sub is not None]
        pool = {p for p, _ in self.e._particle_pool(*subs, self.cond)}
        # 两两检查会漏掉由其他给料提供酸性的氧化还原路径。
        for ion, _ in ions:
            for donor in self.kb.couples_by_red(ion):
                if not donor.red_active:
                    continue
                for particle in pool:
                    if donor.ox_in and particle not in donor.ox_in:
                        continue
                    for acceptor in self.kb.couples_by_ox(particle):
                        if (acceptor.ox_active and acceptor.rank < donor.rank
                                and (not acceptor.red_in or ion in acceptor.red_in)
                                and (not acceptor.requires or acceptor.requires in pool
                                     or self.e._proton_source(*subs, acceptor.requires, self.cond))
                                and self.e._couple_allowed(acceptor, *subs, self.cond)):
                            return False
        return True

    def account_for_feeds(self, branch: ReactionBranch, reactants: list[str]) -> bool:
        """用可旁观离子和体系相容性解释净反应未消耗的给料。"""
        final = branch.final_equation
        if final is None:
            return False
        context = [*reactants, *final.product_dict()]
        excluded = set(reactants) - {"H2O"} - final.reactant_dict().keys()
        branch.spectators = sorted(f for f in excluded if self._compatible_electrolyte(f, context))
        branch.unresolved = sorted(excluded - set(branch.spectators))
        if branch.spectators:
            branch.description = f"旁观物质：{'、'.join(branch.spectators)}"
        if branch.unresolved:
            if self.partial is None or len(branch.unresolved) < len(self.partial.unresolved):
                self.partial = branch
            return False
        return True

    def find_partial(self, reactants: list[str]) -> ReactionBranch | None:
        if self.partial is None:
            for _, _, _, equation in self._candidates(sorted(set(reactants)), [], set()):
                if len(set(equation.reactant_dict()) & set(reactants)) < 2:
                    continue
                branch = ReactionBranch(steps=[equation])
                if self.account_for_feeds(branch, reactants):
                    return branch
                if self.partial is not None:
                    break
        return self.partial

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
        out.sort(key=lambda t: (t[0], min(t[1], t[2]), max(t[1], t[2])))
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
            self.search_limited = True
            return None
        if all(t in used for t in targets):
            return self._finish(targets, steps)
        candidates = self._candidates(targets, steps, used)
        for _, u, v, eq in candidates[:_BRANCH_WIDTH]:
            new_used = used | ({u, v} & set(targets))
            res = self._dfs(targets, steps + [eq], new_used)
            if res is not None:
                return res
        self.search_limited |= len(candidates) > _BRANCH_WIDTH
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
        # 被显式标为过量的反应物必须真的过量：它不能停在"已经被消耗的产物"上，
        # 例如 N08/N10 里过量盐酸不会让 Mg(OH)2、Fe(OH)3 留在最终产物中。
        excess = {t for t in targets if self.cond.amount_of(t) == AMOUNT_EXCESS}
        for _ in range(_MAX_SETTLE + 1):
            overall = self._overall(steps, targets)
            if overall is None:
                return None
            products = list(overall.product_dict())
            pair = self._incompatible_pair(products)
            if pair is None:
                pair = self._excess_conflict(products, excess)
            if pair is None:
                if len(steps) == 1:
                    return ReactionBranch(steps=steps)
                return ReactionBranch(steps=steps, overall=overall)
            eq = self._step(*pair)
            if eq is None or len(steps) >= len(targets) + _MAX_SETTLE:
                return None
            steps.append(eq)
            if self._futile(steps):
                return None
        return None

    def _excess_conflict(self, products: list[str],
                         excess: set[str]) -> tuple[str, str] | None:
        """总式产物中仍会被过量反应物消耗的一种（过量盐酸溶解 Mg(OH)2）。"""
        if not excess:
            return None
        for p in products:
            if p == "H2O" or self._gaseous(p):
                continue
            for x in excess:
                if p != x and self._step(p, x) is not None:
                    return p, x
        return None

    def _overall_linear(self, steps: list[Equation], vecs, species, targets,
                        zero_allowed: bool) -> Equation | None:
        """把各步系数当作有理数未知量，求"中间体净变化为 0"的唯一方向。"""
        from collections import Counter
        from fractions import Fraction
        from .balancer import _nullspace_1d, _to_min_integers

        # 只有"会被后续步骤消耗的中间体"需要净变为 0；最终产物只出现在产物侧，不受约束
        consumed = {f for st in steps for f in st.reactant_dict()}
        rows_species = [f for f in species
                        if f not in targets and f != "H2O" and f in consumed]
        matrix = [[Fraction(v.get(s, 0)) for v in vecs] for s in rows_species]
        if not matrix:
            return None
        basis = _nullspace_1d(matrix, len(steps))
        if basis is None:
            return None
        ks = _to_min_integers(basis)
        if any(k <= 0 for k in ks):
            return None
        net: Counter = Counter()
        for k, v in zip(ks, vecs):
            for f, n in v.items():
                net[f] += k * n
        for t in targets:
            if zero_allowed:
                if net[t] > 0:
                    return None
            elif net[t] >= 0:
                return None
        if any(net[f] < 0 for f in rows_species):
            return None
        acc_r = Counter({f: -n for f, n in net.items() if n < 0})
        acc_p = Counter({f: n for f, n in net.items() if n > 0})
        if not acc_r or not acc_p:
            return None
        try:
            return self.e._equation_from_counts(acc_r, acc_p, steps, self.cond)
        except Exception:  # noqa: BLE001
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
        participated = {f for st in steps for f in st.reactant_dict()}
        zero_allowed = any(self.cond.amount_of(t) == AMOUNT_EXCESS for t in targets)

        # 快速路径：把"中间体净变化为 0"当作精确等式，用有理数高斯消元求系数。
        # 常见链式反应的零空间恰好一维，一步就能得到系数，不必枚举 6^k 种倍数
        # （8 步时是 160 万种组合，占总耗时的大头）。
        linear = self._overall_linear(steps, vecs, species, targets, zero_allowed)
        if linear is not None:
            return linear

        # 回退路径：零空间不止一维时逐个枚举倍数，但带剪枝。
        # 纯 itertools.product 在 8 步时是 160 万种组合；这里一旦某条中间体
        # 变成负值且后续没有步骤能再生成它，整棵子树就不必展开。
        n_steps = len(steps)
        check_species = [f for f in species if f not in targets and f != "H2O"]
        consumed = participated
        suffix: list[set[str]] = [set() for _ in range(n_steps + 1)]
        for i in range(n_steps - 1, -1, -1):
            suffix[i] = suffix[i + 1] | {f for f, n in vecs[i].items() if n > 0}
        best: tuple[tuple[int, int], Counter] | None = None

        def search(i: int, net: Counter, total: int) -> None:
            nonlocal best
            # 已经找到"无残留"的解时，系数和只增不减，系数和更大的分支不可能更优
            if best is not None and best[0][0] == 0 and total >= best[0][1]:
                return
            if i == n_steps:
                if any(net[t] > 0 for t in targets):
                    return
                if zero_allowed:
                    if any(net[t] == 0 and t not in consumed for t in targets):
                        return
                elif any(net[t] >= 0 for t in targets):
                    return
                if any(net[f] < 0 for f in check_species):
                    return
                leftover = sum(net[f] for f in produced
                               if f not in targets and f != "H2O" and net[f] > 0
                               and f in consumed)
                key = (leftover, total)
                if best is None or key < best[0]:
                    best = (key, Counter(net))
                return
            v = vecs[i]
            for k in range(1, 7):
                nxt = Counter(net)
                for f, n in v.items():
                    nxt[f] += k * n
                if any(nxt[t] > 0 for t in targets):
                    continue
                if any(nxt[f] < 0 and f not in suffix[i + 1] for f in check_species):
                    continue
                search(i + 1, nxt, total + k)

        search(0, Counter(), 0)

        if best is None:
            return None
        net = best[1]
        acc_r = Counter({f: -n for f, n in net.items() if n < 0})
        acc_p = Counter({f: n for f, n in net.items() if n > 0})
        try:
            return self.e._equation_from_counts(acc_r, acc_p, steps, self.cond)
        except Exception:  # noqa: BLE001
            return None
