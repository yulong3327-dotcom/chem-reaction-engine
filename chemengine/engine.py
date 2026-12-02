"""多级推理机管线。

Tier 0: 状态与特例拦截（特例表、干燥态不反应）
Tier 1: 氧化还原引擎（氧化性/还原性顺序表驱动，优先于复分解）
Tier 2: 双水解 / 酸性氧化物 / 复分解引擎
Tier 3: 两性氢氧化物（Al(OH)3 + 强酸/强碱）
Tier 4: 链式迭代（过量/少量 -> 产物回喂）

新增反应规律只需扩充 data/knowledge.json，本模块不含具体化学事实。
"""
from __future__ import annotations

import re
from collections import Counter
from collections.abc import Mapping
from copy import deepcopy
from math import gcd, lcm

from .aqueous_models import AqueousMixture, AqueousResult
from .balancer import BalanceError, balance, format_equation
from .knowledge import KnowledgeBase, RedoxCouple, SpecialReaction
from .network import ReactionNetwork
from .models import (
    AMOUNT_EXCESS, AMOUNT_LITTLE,
    Condition, Equation, Ion, MEDIUM_AQUEOUS, MEDIUM_DRY, MEDIUM_MOLTEN,
    ReactionBranch, ReactionResult, Substance, TEMP_HEAT, TEMP_HIGH, TEMP_IGNITE, TEMP_ROOM,
)
from .parser import FormulaParser, parse_formula, strip_inline_markers
from .validate import split_side

_MAX_CHAIN_ROUNDS = 5


class _NoReaction:
    """特例表命中"明确不反应"（如钝化）时的哨兵。"""

    def __init__(self, reason: str) -> None:
        self.reason = reason


class ReactionEngine:
    def __init__(self, kb: KnowledgeBase | None = None) -> None:
        self.kb = kb or KnowledgeBase()
        self.parser = FormulaParser(self.kb)

    # ==================================================================
    # 对外入口
    # ==================================================================
    def simulate_aqueous(self, mixture: AqueousMixture | Mapping) -> AqueousResult:
        """求解水溶液终态。JSON 投料使用 mL、mol/L 和 mmol。"""
        from .aqueous import simulate

        batch = mixture if isinstance(mixture, AqueousMixture) else AqueousMixture.from_payload(mixture)
        return simulate(batch, self)

    def predict(
        self,
        a: str,
        b: str,
        temperature: str | None = None,
        medium: str | None = None,
        concentration: dict[str, str] | None = None,
        amounts: dict[str, str] | None = None,
        ratio: str | None = None,
        *,
        infer_conditions: bool = True,
    ) -> ReactionResult:
        cond = Condition()
        if temperature:
            cond.temperature = temperature
        if medium:
            cond.medium = medium
        if concentration:
            cond.concentration.update(concentration)
        if amounts:
            cond.amounts.update(amounts)
        if ratio:
            cond.ratio = ratio
        # 支持 "浓HNO3"、"过量NaOH" 内联写法
        fa = strip_inline_markers(a, cond)
        fb = strip_inline_markers(b, cond)
        # 别名统一到规范式，用量与浓度条件跟着迁移：否则 "过量NH4OH" 写的条件
        # 对不上规则里的 NH3·H2O，配位溶解会被漏判。
        if cond.amounts:
            cond.amounts = {self.parser.canonical(k): v for k, v in cond.amounts.items()}
        if cond.concentration:
            cond.concentration = {self.parser.canonical(k): v
                                  for k, v in cond.concentration.items()}
        fa, fb = self.parser.canonical(fa), self.parser.canonical(fb)
        sub_a = self.parser.parse(fa)
        sub_b = self.parser.parse(fb)
        invalid = self._invalid_inputs([fa, fb], cond)
        if invalid:
            return ReactionResult(can_react=False, reason=invalid)

        # --- 条件歧义枚举（目前针对特例表的浓/稀维度）
        cond_variants = self._enumerate_condition_branches(sub_a, sub_b, cond)

        branches: list[ReactionBranch] = []
        any_react = False
        for assumed, c in cond_variants:
            for br in self._run_branch(sub_a, sub_b, c, assumed):
                branches.append(br)
                if br.reacts:
                    any_react = True

        ambiguous = len(branches) > 1
        if infer_conditions:
            for option in self._special_condition_options([fa, fb], cond, temperature, medium):
                if any_react and temperature is not None:
                    break
                alternate = self.predict(fa, fb, **option, amounts=cond.amounts,
                                         ratio=ratio, infer_conditions=False)
                self._add_condition_branches(branches, alternate, option, cond.concentration)
            if not any_react and not any(br.reacts for br in branches):
                if {sub_a.category, sub_b.category} == {"element"} or (
                    any(f in self.kb.basic_oxides for f in (fa, fb))
                    and any(f in self.kb.acidic_oxides for f in (fa, fb))
                ):
                    for heat in self._other_temperatures(temperature):
                        option = {"temperature": heat, "medium": medium,
                                  "concentration": cond.concentration}
                        alternate = self.predict(fa, fb, **option, amounts=cond.amounts,
                                                 ratio=ratio, infer_conditions=False)
                        self._add_condition_branches(branches, alternate, option, cond.concentration)
                        if temperature is not None and alternate.can_react:
                            break
            any_react = any(br.reacts for br in branches)
            if any_react and not ambiguous:
                branches = [br for br in branches if br.reacts or br.confirmed_no_reaction]
            ambiguous = len(branches) > 1
        if not any_react:
            reason = branches[0].description if branches and branches[0].description else (
                "混合后无沉淀、气体、弱电解质生成，也无氧化还原反应发生"
            )
            return ReactionResult(can_react=False, reason=reason, branches=branches,
                                  ambiguous=ambiguous, status=(
                                      "no_reaction" if branches and all(
                                          branch.confirmed_no_reaction for branch in branches
                                      ) else "unsupported"
                                  ))
        return ReactionResult(can_react=True, branches=branches, ambiguous=ambiguous)

    def predict_many(
        self,
        reactants: list[str],
        temperature: str | None = None,
        medium: str | None = None,
        concentration: dict[str, str] | None = None,
        amounts: dict[str, str] | None = None,
        ratio: str | None = None,
        *,
        infer_conditions: bool = True,
    ) -> ReactionResult:
        """三种及以上反应物同时参与的反应（介质酸/碱参与的氧化还原、侯氏制碱等）。

        先查特例表（反应物集合精确匹配，允许条目额外声明 H2O），
        再把全部反应物的粒子合并进同一个粒子池做氧化还原推理：
        第三方反应物（H2SO4、HCl、NaOH）提供 H+/OH- 介质和成盐酸根。
        两种反应物时等价于 predict()。
        """
        if len(reactants) == 2:
            return self.predict(reactants[0], reactants[1], temperature=temperature,
                                medium=medium, concentration=concentration,
                                amounts=amounts, ratio=ratio, infer_conditions=infer_conditions)
        if infer_conditions:
            base = self.predict_many(reactants, temperature, medium, concentration, amounts,
                                     ratio, infer_conditions=False)
            parsed = Condition(concentration=dict(concentration or {}))
            formulas = [self.parser.canonical(strip_inline_markers(f, parsed)) for f in reactants]
            branches = list(base.branches) if base.can_react else []
            if not (base.can_react and temperature is not None):
                for option in self._special_condition_options(formulas, parsed, temperature, medium):
                    alternate = self.predict_many(reactants, **option, amounts=amounts, ratio=ratio,
                                                  infer_conditions=False)
                    self._add_condition_branches(branches, alternate, option, parsed.concentration)
            if branches:
                return ReactionResult(True, branches=branches, ambiguous=len(branches) > 1)
            if temperature is None and base.status == "unsupported" and medium != MEDIUM_AQUEOUS:
                partial = self._non_aqueous_partial(formulas, parsed, None, medium)
                if partial is not None:
                    return self._partial_result(partial)
            return base
        cond = Condition()
        if temperature:
            cond.temperature = temperature
        if medium:
            cond.medium = medium
        if concentration:
            cond.concentration.update(concentration)
        if amounts:
            cond.amounts.update(amounts)
        if ratio:
            cond.ratio = ratio
        formulas = [strip_inline_markers(f, cond) for f in reactants]
        cond.amounts = {self.parser.canonical(k): v for k, v in cond.amounts.items()}
        cond.concentration = {self.parser.canonical(k): v
                              for k, v in cond.concentration.items()}
        formulas = [self.parser.canonical(f) for f in formulas]
        subs = [self.parser.parse(f) for f in formulas]
        given = set(formulas)
        invalid = self._invalid_inputs(formulas, cond)
        if invalid:
            return ReactionResult(can_react=False, reason=invalid)

        eq: Equation | _NoReaction | None = None
        missing_conditions: set[str] = set()
        cands = [s for s in self.kb.special_reactions
                 if set(s.reactants) == given
                 or ("H2O" not in given and set(s.reactants) - {"H2O"} == given
                     and not s.explicit_water)]
        cands.sort(key=lambda s: 0 if set(s.reactants) == given else 1)
        for s in cands:
            needed = []
            if s.temperature and cond.temperature not in s.temperature:
                needed.append("温度")
            if not self._medium_matches(s, cond):
                needed.append("介质")
            if any(cond.concentration.get(k) != v for k, v in s.concentration.items()):
                needed.append("浓度")
            if any(cond.amount_of(k) != v for k, v in s.amounts.items()):
                needed.append("用量")
            if s.ratio and s.ratio != cond.ratio:
                needed.append("计量比")
            if needed:
                if not s.no_reaction:
                    missing_conditions.update(needed)
                continue
            if s.no_reaction:
                eq = _NoReaction(s.reason)
                break
            products = s.products
            if isinstance(products, dict):
                products = products[self.kb.aluminate_mode]
            extras = [f for f in s.reactants if f not in formulas]
            try:
                if s.coeffs:
                    eq = self._explicit_equation(
                        list(s.reactants), list(products), s.coeffs, cond,
                        notes=list(s.notes), condition_label=self._special_label(s, cond),
                        non_aqueous=s.non_aqueous, display_order=[*formulas, *extras])
                else:
                    eq = self._make_equation(
                        [*formulas, *extras], list(products), cond, tier="special",
                        notes=list(s.notes), condition_label=self._special_label(s, cond),
                        no_ionic=s.no_ionic, non_aqueous=s.non_aqueous,
                        precipitates=s.precipitates)
            except BalanceError:
                continue      # 该条目在当前写法下无法配平，尝试其余条目/通用推理
            if (cond.medium == MEDIUM_DRY and "H2O" in eq.reactant_dict()
                    and "H2O" not in given):
                eq = None
                continue      # 干燥介质不可能靠配平器自行补水；用户显式给出的水不算
            break
        if eq is None and cond.medium == MEDIUM_AQUEOUS:
            network = ReactionNetwork(self, cond)
            pooled = self._redox_multi(subs, cond, network=network)
            if pooled is not None:
                settled = network.settle(pooled, formulas)
                if network.account_for_feeds(settled, formulas):
                    return ReactionResult(can_react=True, branches=[settled])
            chained = network.solve(formulas) or network.solve_with_spectators(formulas)
            if chained is not None:
                return ReactionResult(can_react=True, branches=[chained])
            partial = network.find_partial(formulas)
            if partial is not None:
                if not partial.unresolved:
                    return ReactionResult(can_react=True, branches=[partial])
                return self._partial_result(partial)
            if network.search_limited:
                return ReactionResult(False, "已达到多反应物搜索上限")
        if isinstance(eq, _NoReaction):
            return ReactionResult(False, eq.reason, status="no_reaction")
        if eq is None:
            if missing_conditions:
                return ReactionResult(False, f"请核对{'、'.join(sorted(missing_conditions))}",
                                      status="insufficient_conditions")
            if cond.medium != MEDIUM_AQUEOUS or medium is None:
                partial = self._non_aqueous_partial(formulas, cond, temperature, medium) if temperature else None
                if partial is not None:
                    return self._partial_result(partial)
            return ReactionResult(False, "当前规则未覆盖该介质下的完整反应")
        return ReactionResult(can_react=True, branches=[ReactionBranch(steps=[eq])])

    @staticmethod
    def _other_temperatures(temperature: str | None) -> tuple[str, ...]:
        if temperature is None:
            return TEMP_HEAT, TEMP_HIGH, TEMP_IGNITE
        if temperature == TEMP_HEAT:
            return (TEMP_HIGH,)
        if temperature == TEMP_HIGH:
            return (TEMP_HEAT,)
        return ()

    def _special_condition_options(
        self, formulas: list[str], cond: Condition, temperature: str | None, medium: str | None,
    ):
        given = set(formulas)
        for entry in self.kb.special_reactions:
            participants = set(entry.reactants)
            if (entry.no_reaction or (participants != given and (
                    entry.explicit_water or participants - {"H2O"} != given))):
                continue
            if entry.medium and medium and entry.medium != medium:
                continue
            if any(k in cond.concentration and cond.concentration[k] != v
                   for k, v in entry.concentration.items()):
                continue
            effective_temperature = temperature
            if entry.temperature and temperature not in entry.temperature:
                effective_temperature = next(
                    (value for value in entry.temperature
                     if value in self._other_temperatures(temperature)), None
                )
                if effective_temperature is None:
                    continue
            effective_medium = medium or entry.medium
            concentrations = {**cond.concentration, **entry.concentration}
            if (effective_temperature, effective_medium, concentrations) != (
                    temperature, medium, cond.concentration):
                yield {"temperature": effective_temperature, "medium": effective_medium,
                       "concentration": concentrations}

    @staticmethod
    def _add_condition_branches(branches, alternate, option, initial_concentrations) -> None:
        def signature(branch):
            eq = branch.final_equation
            if eq is None:
                return None
            label = eq.condition_label
            if label in ("Δ", TEMP_HEAT, TEMP_HIGH):
                label = TEMP_HEAT
            return frozenset(eq.reactants), frozenset(eq.products), eq.non_aqueous, label

        known = {signature(branch) for branch in branches}
        for branch in alternate.branches:
            result = signature(branch)
            if not branch.reacts or result is None or result in known:
                continue
            assumptions = {label: option[field] for field, label in (
                ("temperature", "温度"), ("medium", "介质"), ("condition", "反应条件"),
            ) if option.get(field)}
            assumptions.update({f: v for f, v in (option.get("concentration") or {}).items()
                                if f not in initial_concentrations})
            branch.assumed = {**assumptions, **branch.assumed}
            branches.append(branch)
            known.add(result)

    @staticmethod
    def _partial_result(branch: ReactionBranch) -> ReactionResult:
        unresolved = "、".join(branch.unresolved)
        return ReactionResult(False, f"尚未确定 {unresolved} 在该体系中的反应",
                              branches=[branch], status="partial")

    def _non_aqueous_partial(
        self, formulas: list[str], cond: Condition, temperature: str | None, medium: str | None,
    ) -> ReactionBranch | None:
        """复用已知的气固相规则给出有明确条件依据的子反应。"""
        given = set(formulas)
        for entry in self.kb.special_reactions:
            participants = set(entry.reactants)
            if (not entry.non_aqueous or len(participants) < 2 or not participants < given
                    or (medium and not self._medium_matches(entry, cond))):
                continue
            required_temp = temperature
            if entry.temperature and temperature not in entry.temperature:
                required_temp = next((temp for temp in entry.temperature
                                      if temp in self._other_temperatures(temperature)), None)
                if required_temp is None:
                    continue
            result = self.predict_many(
                [f for f in formulas if f in participants], temperature=required_temp,
                medium=entry.medium or medium or MEDIUM_DRY,
                concentration=cond.concentration, amounts=cond.amounts, infer_conditions=False,
            )
            if result.can_react:
                for branch in result.branches:
                    if branch.reacts and branch.final_equation and branch.final_equation.non_aqueous:
                        branch.assumed["介质"] = entry.medium or medium or MEDIUM_DRY
                        if required_temp:
                            branch.assumed["温度"] = required_temp
                        branch.unresolved = sorted(given - branch.final_equation.reactant_dict().keys())
                        return branch
        return None

    def predict_decomposition(
        self,
        formula: str,
        temperature: str | None = None,
        condition: str | None = None,
        *,
        medium: str | None = None,
        concentration: str | None = None,
        infer_conditions: bool = True,
    ) -> ReactionResult:
        """单反应物分解反应。

        condition 用于「通电 / 光照 / 放电 / 撞击 / 催化」这类非温度条件；
        条目若声明了 conditions，则必须显式给出其中之一才匹配，避免把
        「常温」输入误判成电解水一类的反应。
        """
        cond = Condition()
        cond.medium = medium or MEDIUM_DRY
        if temperature:
            cond.temperature = temperature
        given = {x for x in (temperature, condition) if x}
        target = strip_inline_markers(formula, cond)
        if infer_conditions:
            base = self.predict_decomposition(formula, temperature, condition, medium=medium,
                                              concentration=concentration, infer_conditions=False)
            return self._infer_decomposition_conditions(
                base, formula, target, temperature, condition, medium,
                concentration or cond.concentration.get(target),
            )
        if {"通电", "电解"} & given:
            electrolysis = self._predict_electrolysis(target, cond, medium, concentration)
            if electrolysis is not None:
                return electrolysis
        br = ReactionBranch()
        missing_conditions: set[str] = set()
        for entry in self.kb.decomposition_reactions:
            if entry["reactant"] != target:
                continue
            required = entry.get("conditions")
            if required and not (set(required) & given):
                if not condition:
                    missing_conditions.add("反应条件")
                continue
            temps = entry.get("temperature")
            if temps and cond.temperature not in temps:
                if not temperature:
                    missing_conditions.add("温度")
                continue
            if medium and entry.get("medium") and medium != entry["medium"]:
                continue
            if {"通电", "电解"} & given and not (required and set(required) & given):
                continue
            cond.medium = entry.get("medium", cond.medium)
            br.steps.append(self._make_equation(
                [target], list(entry["products"]), cond, tier="decomposition",
                no_ionic=entry.get("no_ionic", False),
                notes=list(entry.get("notes", [])),
                condition_label=entry.get("condition_label", ""),
                non_aqueous=entry.get("non_aqueous", False),
            ))
            return ReactionResult(can_react=True, branches=[br])
        if {"通电", "电解"} & given:
            return ReactionResult(False, f"{target} 在给定介质下的电解规则尚未收录")
        generic = self._generic_decomposition(target, cond, given)
        if generic is not None:
            br.steps.append(generic)
            return ReactionResult(can_react=True, branches=[br])
        if missing_conditions:
            return ReactionResult(False, f"请补充{'、'.join(sorted(missing_conditions))}",
                                  status="insufficient_conditions")
        return ReactionResult(
            can_react=False,
            reason=f"{target} 未收录分解反应规律（或缺少加热/催化条件）",
        )

    def _infer_decomposition_conditions(
        self, base: ReactionResult, formula: str, target: str, temperature: str | None,
        condition: str | None, medium: str | None, concentration: str | None,
    ) -> ReactionResult:
        if base.can_react:
            return base
        options = []
        if condition in (None, "通电", "电解"):
            for rule in self.kb.electrolysis_rules:
                if (target in rule["formulas"] and medium in (None, rule["medium"])
                        and (not rule.get("concentration") or
                             concentration in (None, rule["concentration"]))):
                    options.append((temperature, condition or "通电", rule["medium"],
                                    concentration or rule.get("concentration")))
        if condition not in ("通电", "电解"):
            options.extend((heat, condition, medium, concentration)
                           for heat in self._other_temperatures(temperature))
        if temperature is None and condition is None:
            for entry in self.kb.decomposition_reactions:
                if entry["reactant"] == target and entry.get("conditions"):
                    options.append((None, entry["conditions"][0], medium, concentration))
        branches: list[ReactionBranch] = []
        for heat, trigger, phase, strength in dict.fromkeys(options):
            alternate = self.predict_decomposition(formula, heat, trigger, medium=phase,
                                                   concentration=strength, infer_conditions=False)
            option = {"temperature": heat, "condition": trigger, "medium": phase,
                      "concentration": {target: strength} if strength else {}}
            self._add_condition_branches(branches, alternate, option,
                                         {target: concentration} if concentration else {})
        if branches:
            return ReactionResult(True, branches=branches, ambiguous=len(branches) > 1)
        return base

    def _predict_electrolysis(
        self, formula: str, cond: Condition, medium: str | None, concentration: str | None,
    ) -> ReactionResult | None:
        rules = [r for r in self.kb.electrolysis_rules if formula in r["formulas"]]
        if not rules:
            return None
        if not medium:
            return ReactionResult(False, "请指定熔融态或水溶液", status="insufficient_conditions")
        for rule in rules:
            if medium != rule["medium"]:
                continue
            strength = rule.get("concentration")
            actual_concentration = concentration or cond.concentration.get(formula)
            if strength and actual_concentration != strength:
                if not actual_concentration:
                    return ReactionResult(False, "请指定溶液浓度描述", status="insufficient_conditions")
                continue
            if medium == MEDIUM_MOLTEN:
                salt = self.parser.parse(formula)
                if salt.cation is None or salt.anion is None or salt.anion.formula != rule["anion"]:
                    continue
                products = [salt.cation.group, rule["anode_product"]]
            else:
                products = rule["products"]
            label = "熔融、电解" if medium == MEDIUM_MOLTEN else "电解"
            eq = self._make_equation(
                [formula], products, cond, tier="electrolysis", condition_label=label,
                non_aqueous=medium != MEDIUM_AQUEOUS, notes=list(rule.get("notes", [])),
            )
            return ReactionResult(True, branches=[ReactionBranch(
                steps=[eq], assumed=dict(rule.get("assumed", {})),
            )])
        return ReactionResult(False, f"{formula} 在给定介质与浓度下的电解规则尚未收录")

    def _generic_decomposition(
        self, formula: str, cond: Condition, given: set[str]
    ) -> Equation | None:
        """分解通用规律（分解表未收录时兜底）：

        - 硝酸盐按金属活动性三档：K~Na -> 亚硝酸盐 + O2；Mg~Cu -> 氧化物 + NO2 + O2；
          Hg 以后 -> 金属 + NO2 + O2（加热）
        - 难溶碱受热 -> 氧化物 + H2O；Ca(OH)2/Ba(OH)2 需高温
        - 难溶碳酸盐高温 -> 氧化物 + CO2；酸式碳酸盐加热 -> 正盐 + CO2 + H2O
        - 卤化银见光 -> Ag + X2；H2SiO3 加热 -> SiO2 + H2O
        - 次卤酸盐受热歧化：3XO- -> 2X- + XO3-
        """
        kb = self.kb
        try:
            sub = self.parser.parse(formula)
        except Exception:
            return None
        heat = cond.temperature in ("加热", "高温", "点燃")
        light = bool(given & {"光照", "见光"})
        label = "高温" if cond.temperature == "高温" else ("光照" if light else "Δ")

        def mk(products: list[str], note: str) -> Equation | None:
            try:
                return self._make_equation([formula], products, cond, tier="decomposition",
                                           non_aqueous=True, condition_label=label,
                                           notes=[note])
            except BalanceError:
                return None

        if formula == "H2SiO3" and heat:
            return mk(["SiO2", "H2O"], "硅酸受热失水")
        cat, an = sub.cation, sub.anion
        if cat is None or an is None:
            return None
        metal = cat.group if cat.formula != "NH4+" else None
        # 卤化银见光分解
        if cat.formula == "Ag+" and an.formula in ("Cl-", "Br-", "I-") and (light or heat):
            x2 = {"Cl-": "Cl2", "Br-": "Br2", "I-": "I2"}[an.formula]
            return mk(["Ag", x2], "卤化银见光分解（感光材料原理）")
        if not heat or metal is None:
            # 次卤酸盐歧化可在溶液中受热发生
            return None
        if an.formula == "NO3-":
            band = kb.nitrate_band(metal)
            oxide = kb.metal_oxide(cat)
            if band == "nitrite":
                return mk([self._compose_salt(cat, kb.ion("NO2-")), "O2"], "活泼金属硝酸盐分解为亚硝酸盐和氧气")
            if band == "oxide" and oxide:
                return mk([oxide, "NO2", "O2"], "中等活泼金属硝酸盐分解为金属氧化物、NO2 和 O2")
            if band == "metal":
                return mk([metal, "NO2", "O2"], "不活泼金属硝酸盐分解为金属、NO2 和 O2")
            return None
        if an.formula == "OH-":
            oxide = kb.metal_oxide(cat)
            if oxide is None:
                return None
            if formula in kb.strong_bases and formula not in ("Ca(OH)2", "Ba(OH)2"):
                return None                 # NaOH、KOH 受热不分解
            if formula in ("Ca(OH)2", "Ba(OH)2") and cond.temperature != "高温":
                return None
            if cat.formula == "Ag+":
                return mk(["Ag2O", "H2O"], "AgOH 极不稳定，分解为 Ag2O")
            return mk([oxide, "H2O"], "难溶性碱受热分解为金属氧化物和水")
        if an.formula == "CO3^2-":
            if formula in ("Na2CO3", "K2CO3"):
                return None
            oxide = kb.metal_oxide(cat)
            if oxide and (cond.temperature == "高温" or cat.formula in ("Ag+", "Cu2+", "Zn2+")):
                return mk([oxide, "CO2"], "碳酸盐受热分解为金属氧化物和 CO2")
            return None
        if an.formula == "HCO3-":
            normal = self._compose_salt(cat, kb.ion("CO3^2-"))
            return mk([normal, "CO2", "H2O"], "酸式碳酸盐受热分解为正盐、CO2 和水")
        if an.formula in ("ClO-", "BrO-"):
            x_minus = "Cl-" if an.formula == "ClO-" else "Br-"
            xo3 = "ClO3-" if an.formula == "ClO-" else "BrO3-"
            if xo3 not in kb.ions:
                return None
            return mk([self._compose_salt(cat, kb.ion(x_minus)), self._compose_salt(cat, kb.ion(xo3))],
                      "次卤酸盐受热歧化为卤化物和卤酸盐")
        if an.formula == "SO4^2-" and cond.temperature == "高温" and cat.formula in ("Cu2+", "Fe2+", "Fe3+", "Zn2+"):
            oxide = kb.metal_oxide(cat)
            if oxide:
                return mk([oxide, "SO2", "O2"], "硫酸盐高温分解为金属氧化物、SO2 和 O2")
        return None

    # ==================================================================
    # 分支与链式迭代（Tier 4）
    # ==================================================================
    def _enumerate_condition_branches(
        self, a: Substance, b: Substance, cond: Condition
    ) -> list[tuple[dict[str, str], Condition]]:
        """针对特例表：收集与输入物质匹配、但"浓/稀"未指定的条目，拆分支。"""
        pair = {a.formula, b.formula}
        # 精确匹配优先；其次允许条目额外声明 H2O（水溶液环境提供）
        candidates = [s for s in self.kb.special_reactions
                      if set(s.reactants) == pair
                      or (set(s.reactants) - {"H2O"} == pair and not s.explicit_water)]
        candidates.sort(key=lambda s: 0 if set(s.reactants) == pair else 1)
        missing: dict[str, list[str]] = {}
        for s in candidates:
            for subst, value in s.concentration.items():
                if subst not in cond.concentration:
                    missing.setdefault(subst, [])
                    if value not in missing[subst]:
                        missing[subst].append(value)
        for c in self.kb.redox_couples:
            acid = (c.conc or {}).get("acid")
            if acid is None or acid not in pair or acid in cond.concentration:
                continue
            other = b if a.formula == acid else a
            if c.ox not in [i.formula for i, _ in other.ions]:
                continue
            missing.setdefault(acid, [])
            for v in ("浓", "稀"):
                if v not in missing[acid]:
                    missing[acid].append(v)
        if not missing:
            return [({}, cond)]
        out: list[tuple[dict[str, str], Condition]] = []
        # 高中场景下通常只有一个物质的浓/稀未指定
        subst, values = next(iter(missing.items()))
        for v in values:
            c2 = deepcopy(cond)
            c2.concentration[subst] = v
            out.append(({f"{subst}": v}, c2))
        return out

    def _run_branch(
        self, a: Substance, b: Substance, cond: Condition, assumed: dict[str, str]
    ) -> list[ReactionBranch]:
        """在确定条件下跑链式推理；用量未指定且会影响结局时再拆分支。"""
        excess = self._excess_substance(a, b, cond)
        if excess is not None or cond.amounts or cond.ratio:
            br = self._chain(a, b, cond, excess)
            br.assumed = dict(assumed)
            return [br]

        # 用量未指定：先跑"基础单步"，再探测"某物过量"是否改变结局
        base = self._chain(a, b, cond, None)
        if not base.reacts or not base.steps:
            base.assumed = dict(assumed)
            return [base]
        extended: list[ReactionBranch] = []
        for sub in (a, b):
            trial = self._chain(a, b, cond, sub.formula)
            if len(trial.steps) > len(base.steps):
                trial.assumed = {**assumed, sub.formula: AMOUNT_EXCESS}
                other = b.formula if sub is a else a.formula
                base_assumed_key = sub.formula
                base.assumed = {**assumed, base_assumed_key: AMOUNT_LITTLE}
                _ = other
                extended.append(trial)
        base.assumed = base.assumed or dict(assumed)
        return [base] + extended

    @staticmethod
    def _excess_substance(a: Substance, b: Substance, cond: Condition) -> str | None:
        """确定"谁过量"：显式过量者；或另一方被标少量。"""
        for sub, other in ((a, b), (b, a)):
            if cond.amount_of(sub.formula) == AMOUNT_EXCESS:
                return sub.formula
            if cond.amount_of(sub.formula) == AMOUNT_LITTLE:
                return other.formula
        return None

    def _chain(
        self, a: Substance, b: Substance, cond: Condition, excess: str | None
    ) -> ReactionBranch:
        br = ReactionBranch()
        water_first = self._active_metal_water_first(a, b, cond)
        if water_first is not None:
            steps, metal_f, base = water_first
            br.steps.extend(steps)
            if excess == metal_f and len(steps) > 1:
                # 金属过量 = 生成的强碱过量（Na 过量投入 AlCl3 溶液 -> Na[Al(OH)4]）
                for _ in range(_MAX_CHAIN_ROUNDS):
                    nxt = self._next_chain_step(base, br.steps, cond)
                    if nxt is None:
                        break
                    br.steps.append(nxt)
            if len(br.steps) > 1:
                br.overall = self._combine_with_source(br.steps, base.formula, cond)
            return br
        first = self._react_once(a, b, cond)
        if isinstance(first, _NoReaction):
            br.reacts = False
            br.description = first.reason
            br.confirmed_no_reaction = True
            return br
        if first is None:
            br.reacts = False
            br.description = self._no_reaction_reason(a, b, cond)
            return br
        br.steps.append(first)

        if excess is not None:
            excess_sub = a if a.formula == excess else b
            for _ in range(_MAX_CHAIN_ROUNDS):
                nxt = self._next_chain_step(excess_sub, br.steps, cond)
                if nxt is None:
                    break
                # 总式里若同时剩下碱和酸（NaOH 与 HClO/H2SO4），说明链式推理顺序有误，止于上一步
                try:
                    trial = self._combine_steps(br.steps + [nxt], cond)
                except Exception:  # noqa: BLE001
                    break
                if self._acid_base_coexist(trial.product_dict()):
                    break
                br.steps.append(nxt)
        if len(br.steps) > 1:
            br.overall = self._combine_steps(br.steps, cond)
        return br

    def _acid_base_coexist(self, products) -> bool:
        kb = self.kb
        acids = kb.strong_acids | {k for k, v in kb.molecular_substances.items()
                                   if v == "weak_acid"}
        has_base = any(p in kb.strong_bases for p in products)
        if not has_base:
            return False
        if any(p in acids for p in products):
            return True
        # 强碱与"氢氧化物难溶"的金属盐共存（KOH 与 MnI2）同样自相矛盾
        for p in products:
            try:
                sp = self.parser.parse(p)
            except Exception:  # noqa: BLE001
                continue
            cat = sp.cation
            if (cat is not None and sp.anion is not None and sp.anion.formula != "OH-"
                    and cat.formula not in ("H+", "NH4+")
                    and kb.solubility(cat.formula, "OH-") == "insoluble"):
                return True
        return False

    def _combine_with_source(
        self, steps: list[Equation], base_f: str, cond: Condition
    ) -> Equation:
        """首步（金属+水）是后续各步所需强碱的唯一来源：按总耗碱量放大首步后再合并。"""
        rest = steps[1:]
        tail = rest[0] if len(rest) == 1 else self._combine_steps(rest, cond)
        need = tail.reactant_dict().get(base_f, 0)
        made = steps[0].product_dict().get(base_f, 0)
        if not need or not made:
            return self._combine_steps(steps, cond)
        lcm = need * made // gcd(need, made)
        k1, k2 = lcm // made, lcm // need

        def scaled(eq: Equation, k: int) -> Equation:
            return Equation(reactants=[(c * k, f) for c, f in eq.reactants],
                            products=[(c * k, f) for c, f in eq.products],
                            condition_label=eq.condition_label)
        return self._combine_steps([scaled(steps[0], k1), scaled(tail, k2)], cond)

    def _active_metal_water_first(
        self, a: Substance, b: Substance, cond: Condition
    ) -> tuple[list[Equation], str, Substance] | None:
        """K/Ca/Na/Ba 投入盐（或碱）溶液：先与水反应生成强碱和 H2，强碱再与溶质反应。

        金属活动性表中 K/Ca/Na 等位于最前，在水溶液中与水剧烈反应，
        不能把盐中的金属置换出来（Na + CuSO4 溶液 -> Cu(OH)2↓ 而非 Cu）。
        遇酸（溶质可提供 H+）时，按惯例仍直接与酸反应，不走此路。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        for metal, other in ((a, b), (b, a)):
            if metal.category != "element" or metal.formula not in self.kb.active_metals_water_first:
                continue
            if other.formula == "H2O" or not other.is_ionic:
                return None
            if other.cation is not None and other.cation.formula == "H+":
                return None      # 与酸直接反应
            water = self.parser.parse("H2O")
            step1 = self._react_once(metal, water, cond)
            if step1 is None or isinstance(step1, _NoReaction):
                return None
            base_f = next((f for _, f in step1.products
                           if f in self.kb.strong_bases), None)
            if base_f is None:
                return None
            base = self.parser.parse(base_f)
            if other.formula == base_f:
                return [step1], metal.formula, base
            step2 = self._react_once(base, other, cond)
            if step2 is None or isinstance(step2, _NoReaction):
                # 碱与溶质不反应（如 Na 投入 NaCl 溶液）：只有金属与水反应
                step1.notes = list(step1.notes) + [
                    f"{metal.formula} 先与水反应，生成的 {base_f} 与 {other.formula} 不反应"]
                return [step1], metal.formula, base
            cat = other.cation
            if cat is not None and self.kb.couples_by_ox(cat.formula):
                step2.notes = list(step2.notes) + [
                    f"{metal.formula} 为活泼金属，在溶液中先与水反应生成 {base_f}，"
                    f"不能置换出 {other.formula} 中的金属"]
            else:
                step2.notes = list(step2.notes) + [
                    f"{metal.formula} 先与水反应生成 {base_f}，{base_f} 再与 {other.formula} 反应"]
            return [step1, step2], metal.formula, base
        return None

    def _next_chain_step(
        self, excess_sub: Substance, steps: list[Equation], cond: Condition
    ) -> Equation | None:
        consumed: set[str] = set()
        for eq in steps:
            consumed |= set(eq.reactant_dict())
        for eq in reversed(steps):
            for _, pf in eq.products:
                if pf in consumed or pf == excess_sub.formula or pf == "H2O":
                    continue
                try:
                    prod_sub = self.parser.parse(pf)
                except Exception:
                    continue
                nxt = self._react_once(excess_sub, prod_sub, cond)
                if nxt is None or isinstance(nxt, _NoReaction):
                    continue
                # 水溶液中的链式后续步骤不能是气相/干态反应
                # （溶液中生成的 SO2 不会再与 NO2 气相化合成 SO3；Na 与水生成的 H2 不会再生成 NaH）
                if (cond.medium == MEDIUM_AQUEOUS and nxt.non_aqueous
                        and not all(st.non_aqueous for st in steps)):
                    continue
                return nxt
        return None

    # ==================================================================
    # 单步推理：Tier 0 -> 3
    # ==================================================================
    def _react_once(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | _NoReaction | None:
        # Tier 0: 特例表
        hit = self._tier0_special(a, b, cond)
        if hit is not None:
            return hit
        # 氧化性酸的通用规律（浓硫酸、极稀硝酸）：特例表未收录时按价态规律推断
        hit = self._tier1_oxidizing_acid(a, b, cond)
        if hit is not None:
            return hit
        # 碱性氧化物 + 酸性氧化物化合（CaO + CO2）：干态常温同样可发生，需排在干态门控之前
        hit = self._tier2_oxide_combination(a, b, cond)
        if hit is not None:
            return hit
        # 单质 + 单质化合（金属/非金属 + O2/卤素/S/H2）：需加热、点燃或卤素常温
        hit = self._tier2_element_combination(a, b, cond)
        if hit is not None:
            return hit
        # Tier 0: 干燥态常温一般不反应
        if cond.medium == MEDIUM_DRY and cond.temperature == TEMP_ROOM:
            return _NoReaction("干燥状态下常温混合，无溶剂离子化环境，通常不发生反应")

        hit = self._tier1_redox(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_binary_hydrolysis(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_double_hydrolysis(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_acidic_oxide(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_basic_oxide(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_oxide_reduction(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_acid_salt_base(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_basic_carbonate_acid(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_insoluble_salt_acid(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_stepwise_acid(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_weak_acid_base(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_sulfur_comproportionation(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_weak_acid_salt(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_metathesis(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_h2s_metal_salt(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_strong_acid_salt(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_aluminate_acid_salt(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_ammonia_acid(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_precipitate_conversion(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier2_hydroxide_ammonium(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier3_amphoteric_metal(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier3_weak_base_precipitate(a, b, cond)
        if hit is not None:
            return hit
        hit = self._tier3_amphoteric(a, b, cond)
        if hit is not None:
            return hit
        return None

    # ------------------------------------------------ Tier 0
    def _tier0_special(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | _NoReaction | None:
        pair = {a.formula, b.formula}
        # 精确匹配优先；其次允许条目额外声明 H2O（水溶液环境提供）
        candidates = [s for s in self.kb.special_reactions
                      if set(s.reactants) == pair
                      or (set(s.reactants) - {"H2O"} == pair and not s.explicit_water)]
        candidates.sort(key=lambda s: 0 if set(s.reactants) == pair else 1)
        # 带用量门控的条目优先：满足条件者先匹配，避免"少量"被普适条目抢先
        def _amount_ok(s) -> bool:
            return all(cond.amount_of(k) == v for k, v in s.amounts.items())
        # 比例 > 用量 > 普适：越具体的条件越先匹配
        candidates.sort(key=lambda s: (0 if s.ratio else 1, 0 if s.amounts else 1))
        for s in candidates:
            if not _amount_ok(s) or not self._medium_matches(s, cond):
                continue
            if s.ratio is not None and not self._ratio_matches(s, a.formula, cond.ratio):
                continue
            if s.temperature and cond.temperature not in s.temperature:
                continue
            if any(cond.concentration.get(k) != v for k, v in s.concentration.items()):
                continue
            if s.no_reaction:
                return _NoReaction(s.reason)
            products = s.products
            if isinstance(products, dict):  # 铝酸盐书写模式切换
                products = products[self.kb.aluminate_mode]
            extras = [f for f in s.reactants if f not in (a.formula, b.formula)]
            try:
                if s.coeffs:
                    eq = self._explicit_equation(
                        list(s.reactants), list(products), s.coeffs, cond,
                        notes=list(s.notes), condition_label=self._special_label(s, cond),
                        non_aqueous=s.non_aqueous,
                        display_order=[a.formula, b.formula, *extras])
                else:
                    eq = self._make_equation(
                        [a.formula, b.formula, *extras], list(products), cond,
                        tier="special", notes=list(s.notes),
                        condition_label=self._special_label(s, cond), no_ionic=s.no_ionic,
                        non_aqueous=s.non_aqueous, precipitates=s.precipitates,
                    )
            except BalanceError:
                continue
            # 干燥介质里不可能有"配平器自行补水"的反应：特例表排在干燥门控之前，
            # 若不作此检查，NaAlO2 + CO2 在干燥条件下会被配平成水溶液反应。
            # 只拦"水不是用户给定的反应物"，否则 CuSO4 + 5H2O = CuSO4·5H2O 这类
            # 明确以水为反应物的特例会一并被误杀。
            if (cond.medium == MEDIUM_DRY and "H2O" in eq.reactant_dict()
                    and "H2O" not in pair):
                continue
            return eq
        if cond.ratio:
            combined = self._ratio_combination(a, b, cond)
            if combined is not None:
                return combined
        return None

    def _invalid_inputs(self, formulas: list[str], cond: Condition) -> str | None:
        """反应物在当前介质中根本不能存在时给出原因（水溶液中的 Al2(CO3)3、FeI3）。"""
        if any(f == "H2O" for f in formulas):
            return None      # 遇水水解正是这类物质应有的反应（Al2S3 + H2O）
        for f in formulas:
            why = self._species_invalid_reason(f, cond)
            if why is not None:
                return why
        return None

    @staticmethod
    def _medium_matches(entry, cond: Condition) -> bool:
        """特例条目的介质门控：medium 未声明表示任意介质。"""
        needed = getattr(entry, "medium", None)
        if needed is None:
            return True
        return cond.medium == needed

    @staticmethod
    def _special_label(entry: SpecialReaction, cond: Condition) -> str:
        labels = []
        if entry.temperature and cond.temperature != TEMP_ROOM:
            labels.append(cond.temperature)
        if entry.medium in (MEDIUM_DRY, MEDIUM_MOLTEN):
            labels.append(entry.medium)
        if entry.condition_label and entry.condition_label not in labels:
            if not labels or entry.condition_label not in ("Δ", TEMP_HEAT, TEMP_HIGH, TEMP_IGNITE):
                labels.append(entry.condition_label)
        return "、".join(labels)

    def _ratio_combination(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """把两条已知计量反应按比例线性组合（CO2:NaOH = 3:5 -> 2Na2CO3+NaHCO3）。

        仅在特例表没有精确比例条目时启用；组合结果须为非负整数计量且守恒。
        """
        from fractions import Fraction

        pair = {a.formula, b.formula}
        entries = [
            s for s in self.kb.special_reactions
            if set(s.reactants) - {"H2O"} == pair and s.ratio
            and (not s.temperature or cond.temperature in s.temperature)
            and all(cond.concentration.get(k) == v
                    for k, v in s.concentration.items())
        ]
        user = self._parse_ratio(cond.ratio)
        if not user or len(entries) < 2:
            return None

        def vec(entry) -> tuple[int, int]:
            p_, q_ = self._parse_ratio(entry.ratio)
            return (p_, q_) if entry.reactants[0] == a.formula else (q_, p_)

        for i in range(len(entries)):
            for j in range(i + 1, len(entries)):
                r1, r2 = vec(entries[i]), vec(entries[j])
                det = r1[0] * r2[1] - r2[0] * r1[1]
                if det == 0:
                    continue
                x = Fraction(user[0] * r2[1] - r2[0] * user[1], det)
                y = Fraction(r1[0] * user[1] - user[0] * r1[1], det)
                if x.denominator != 1 or y.denominator != 1 or x < 0 or y < 0:
                    continue
                if x == 0 and y == 0:
                    continue
                eq = self._compose_combination(
                    entries[i], int(x), entries[j], int(y), cond)
                if eq is not None:
                    return eq
        return None

    def _compose_combination(
        self, e1, k1: int, e2, k2: int, cond: Condition,
    ) -> Equation | None:
        """k1*反应1 + k2*反应2，消去共有物种后成形。"""
        try:
            r1, p1 = balance(list(e1.reactants), list(e1.products))
            r2, p2 = balance(list(e2.reactants), list(e2.products))
        except BalanceError:
            return None
        left: Counter = Counter()
        right: Counter = Counter()
        for k, terms in ((k1, r1), (k2, r2)):
            for coef, f in terms:
                left[f] += coef * k
        for k, terms in ((k1, p1), (k2, p2)):
            for coef, f in terms:
                right[f] += coef * k
        for key in set(left) & set(right):
            m = min(left[key], right[key])
            left[key] -= m
            right[key] -= m
        left = Counter({k: v for k, v in left.items() if v > 0})
        right = Counter({k: v for k, v in right.items() if v > 0})
        if not left or not right:
            return None
        g = 0
        for v in list(left.values()) + list(right.values()):
            g = gcd(g, v)
        if g > 1:
            left = Counter({k: v // g for k, v in left.items()})
            right = Counter({k: v // g for k, v in right.items()})
        bal_r = [(v, k) for k, v in left.items()]
        bal_p = [(v, k) for k, v in right.items()]
        try:
            self._validate_conservation(bal_r, bal_p)
        except BalanceError:
            return None
        markers = self._markers(bal_r, bal_p, cond)
        text = format_equation(bal_r, bal_p, "", markers=markers)
        ionic = self._ionic_equation(bal_r, bal_p, markers, cond)
        return Equation(reactants=bal_r, products=bal_p, text=text,
                        ionic_text=ionic,
                        notes=["按给定摩尔比由两条计量反应组合得到"],
                        tier="special")

    @staticmethod
    def _parse_ratio(text: str | None) -> tuple[int, int] | None:
        """把 '3:1' / '6:2' 解析并约分为最简整数比。"""
        if not text:
            return None
        m = re.match(r"^\s*(\d+)\s*:\s*(\d+)\s*$", text)
        if not m:
            return None
        p, q = int(m.group(1)), int(m.group(2))
        if p <= 0 or q <= 0:
            return None
        g = gcd(p, q)
        return p // g, q // g

    def _ratio_matches(
        self, entry: SpecialReaction, a_formula: str, cond_ratio: str | None
    ) -> bool:
        """条目比例按知识库反应物顺序书写；用户比例按输入顺序，交换时需取倒数。"""
        want = self._parse_ratio(entry.ratio)
        got = self._parse_ratio(cond_ratio)
        if want is None:
            return True
        if got is None:
            return False
        if entry.reactants[0] != a_formula:  # 用户把 B 写在了前面
            got = (got[1], got[0])
        return got == want

    # ------------------------------------------------ Tier 1
    def _couple_allowed(self, c, *args) -> bool:
        """浓度门控：浓硝酸->NO2 / 稀硝酸->NO / 浓硫酸->SO2。"""
        if c.conc is None:
            return True
        *subs, cond = args
        want = c.conc["value"]
        formulas = [s.formula for s in subs]
        # 找到提供该氧化型的酸，取其浓度标注；未标注时走 default 分支
        src = None
        acid = c.conc.get("acid")
        if acid is not None:
            # 门控由指定的酸决定（ClO- 氧化 Cl- 取决于盐酸浓/稀）
            src = acid if acid in formulas else None
            if src is None:
                return True
        for sub in subs if src is None else ():
            if sub.formula in self.kb.oxidizing_acids and self.kb.ions.get(c.ox):
                if c.ox in [i.formula for i, _ in sub.ions]:
                    src = sub.formula
                    break
        actual = cond.concentration.get(src) if src else None
        if actual is None:
            # 硝酸、过氧化氢等浓度会改变产物，未标注浓度时不默认按某一档推定
            if c.conc.get("explicit_only"):
                return False
            return bool(c.conc.get("default"))
        return actual == want

    def _tier1_redox(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        return self._redox_multi([a, b], cond)

    def _redox_multi(
        self, subs: list[Substance], cond: Condition, *, network: ReactionNetwork | None = None,
    ) -> Equation | None:
        """任意数目反应物的氧化还原：合并全部粒子池，第三方可提供 H+ 介质。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        pool = self._particle_pool(*subs, cond)
        particles = {p for p, _ in pool}
        # 最强氧化剂（rank 最小的可用氧化型）
        oxidants = []
        for p, src in pool:
            for c in self.kb.couples_by_ox(p):
                if not c.ox_active:
                    continue
                if c.requires and c.requires not in particles \
                        and not self._proton_source(*subs, c.requires, cond):
                    continue
                if c.acid_only and not self._has_nonoxidizing_acid(*subs, cond):
                    continue
                if not (c.conc or {}).get("when_red")                         and not self._couple_allowed(c, *subs, cond):
                    continue
                oxidants.append((c, src))
        reductants = []
        for p, src in pool:
            for c in self.kb.couples_by_red(p):
                if not c.red_active:
                    continue
                reductants.append((c, src))
        if not oxidants or not reductants:
            return None
        oxidants.sort(key=lambda t: (t[0].rank, subs[t[1]].formula))
        reductants.sort(key=lambda t: (-t[0].rank, subs[t[1]].formula))
        for ox_c, ox_src in oxidants:
            for red_c, red_src in reductants:
                if ox_src == red_src or ox_c.rank >= red_c.rank:
                    continue
                # 只对特定还原剂显效的电对（O2 氧化 S(-2) 为 S，不把 S 继续氧化为 +6）
                if ox_c.red_in and red_c.red not in ox_c.red_in:
                    continue
                # 动力学惰性的还原剂（单质 S、H2）只被强氧化剂氧化
                if red_c.ox_in and ox_c.ox not in red_c.ox_in:
                    continue
                gate = (ox_c.conc or {}).get("when_red")
                if gate and red_c.red in gate                         and not self._couple_allowed(ox_c, *subs, cond):
                    continue
                # 沉淀优先于弱氧化还原：Ag+ + I- 生成极难溶 AgI 而非氧化还原
                if self._precipitation_beats_redox(ox_c.ox, red_c.red):
                    continue
                participants = subs
                if len(subs) > 2:
                    # K/Na/Ca 等在水溶液中先与水反应，不作为溶液中氧化还原的还原剂（与酸除外）
                    if (red_c.red in self.kb.active_metals_water_first and ox_c.ox != "H+"):
                        continue
                    participants = [sub for i, sub in enumerate(subs)
                                    if i in (ox_src, red_src) or self._is_medium(sub, cond)]
                    if network is None and len(participants) != len(subs):
                        continue
                eq = self._build_redox(participants, ox_c, red_c, cond)
                if eq is not None and (network is None or network.account_for_feeds(
                        ReactionBranch(steps=[eq]), [sub.formula for sub in subs])):
                    return eq
        return None

    def _is_medium(self, sub: Substance, cond: Condition) -> bool:
        """能为溶液提供 H+ / OH- 介质的物质（强酸、弱酸、强碱、氨水）或水。"""
        kb = self.kb
        if sub.formula == "H2O" or sub.formula in kb.strong_acids or sub.formula in kb.strong_bases:
            return True
        if kb.molecular_substances.get(sub.formula) in ("weak_acid", "weak_base"):
            return True
        return sub.category in ("acid", "weak_acid")

    def _has_nonoxidizing_acid(self, *args) -> bool:
        *subs, cond = args
        for sub in subs:
            if sub.formula in self.kb.nonoxidizing_acids:
                if cond.concentration.get(sub.formula) == "浓" and sub.formula == "H2SO4":
                    return False
                return True
        return False

    def _proton_source(self, *args) -> bool:
        """弱酸也能提供 H+ 介质（H2SO3 + KMnO4 无需另加强酸）。"""
        *subs, need, cond = args
        if need != "H+" or cond.medium != MEDIUM_AQUEOUS:
            return False
        acids = self.kb.strong_acids | {k for k, v in self.kb.molecular_substances.items()
                                        if v in ("weak_acid",)}
        return any(sub.formula in acids for sub in subs)

    def _precipitation_beats_redox(self, ox: str, red: str) -> bool:
        """氧化型阳离子与还原型阴离子若生成难溶盐，应走复分解而非氧化还原。"""
        if red in ("H2S", "HS-"):
            red = "S2-"            # Ag+、Cu2+、Pb2+ 遇 H2S 生成硫化物沉淀
        ox_i = self.kb.ions.get(ox)
        red_i = self.kb.ions.get(red)
        if ox_i is None or red_i is None:
            return False
        if ox_i.charge <= 0 or red_i.charge >= 0:
            return False
        if [ox, red] in self.kb.redox_beats_precipitation:
            return False    # Fe3+ + S2-：氧化还原优先（2Fe3+ + S2- = 2Fe2+ + S↓）
        return self.kb.solubility(ox_i.formula, red_i.formula) == "insoluble"

    def _paired_half_reactions(
        self, oxidant: RedoxCouple, reductant: RedoxCouple, cond: Condition,
    ) -> tuple[Counter, Counter] | None:
        reduction, oxidation = oxidant.half_reaction, reductant.half_reaction
        if not reduction or not oxidation:
            return None
        reduce_e, oxidize_e = -reduction["e-"], -oxidation["e-"]
        electrons = lcm(reduce_e, oxidize_e)
        net = Counter({f: n * (electrons // reduce_e) for f, n in reduction.items()})
        net.subtract({f: n * (electrons // oxidize_e) for f, n in oxidation.items()})
        lhs, rhs = -net, +net
        self._validate_ionic(lhs, rhs, cond)
        return lhs, rhs

    def _build_redox(
        self, subs: list[Substance], ox_c: RedoxCouple, red_c: RedoxCouple, cond: Condition,
    ) -> Equation | None:
        expected = self._paired_half_reactions(ox_c, red_c, cond)
        # 强氧化剂变价递升：若氧化剂强到足以继续氧化"还原剂的氧化产物"，
        # 则最终停在更高价态（Fe --Cl2--> Fe3+ 而非 Fe2+；I2 氧化不了 Fe2+ 故停在 Fe2+）
        red_product = red_c.ox
        seen = {red_product}
        while True:
            nxt = self.kb.couple_by_red(red_product)
            if nxt is None or not nxt.ox_active or not nxt.red_active                     or ox_c.rank >= nxt.rank:
                break
            if nxt.ox in seen:
                break
            if not self._couple_allowed(nxt, *subs, cond):
                break
            if nxt.ox_in and ox_c.ox not in nxt.ox_in:
                break
            red_product = nxt.ox
            seen.add(red_product)
        # 深度氧化：强氧化剂把低价态一次推到高价态（浓硝酸把S直接氧化为SO4^2-）
        # 还原剂自身的条目优先（酸性 KMnO4 把 H2S 氧化到 S，而 S 单质另有条目）
        deep = ox_c.deep_oxidation.get(red_c.red)
        if deep is None:
            deep = ox_c.deep_oxidation.get(red_product)
        if deep is not None:
            red_product = deep
        new_particles = [ox_c.red, red_product]    # 氧化剂被还原、还原剂被氧化
        consumed = {ox_c.ox, red_c.red}
        # 旁观离子
        spectators: list[str] = []
        for sub in subs:
            for ion, _ in sub.ions:
                if ion.formula not in consumed:
                    spectators.append(ion.formula)
        # MnO4- 需要 H+ 介质时，H+ 参与成水，由配平器补 H2O，不作旁观
        if ox_c.requires:
            spectators = [p for p in spectators if p != ox_c.requires]
        # 氧化性酸"一物多用"：NO3-/SO4^2- 既被还原又作金属离子的成盐阴离子
        if ox_c.ox in self.kb.strong_acid_anions and ox_c.ox not in spectators:
            spectators.append(ox_c.ox)
        products = self._assemble_products(new_particles, spectators)
        if products is None:
            # 阳离子无平衡阴离子时，允许过量的还原剂阴离子作平衡离子
            # （如 KMnO4 + 浓HCl：Cl- 既被氧化又作 MnCl2/KCl 的阴离子）
            red_ion = self.kb.ions.get(red_c.red)
            if red_ion is not None and red_ion.charge < 0:
                products = self._assemble_products(
                    new_particles, spectators + [red_c.red])
        note = ("氧化还原反应：氧化性 "
                f"{ox_c.ox} 强于 {red_c.ox}，故 {ox_c.ox} 氧化 {red_c.red}")
        # 多种产物装配策略依次尝试，由配平器裁决（强酸根优先成酸 vs 优先成盐）
        # 体系中有 H+（酸介质）时不允许"中性介质生成 OH-"的装配；
        # 归中（ClO- + Cl- -> Cl2）也只在酸性条件下发生，中性装配同样禁止
        has_proton = any(ion.formula == "H+" for sub in subs for ion, _ in sub.ions
                         if self._ions_available(sub, cond))
        comproportionation = ox_c.red == red_c.red or red_product == ox_c.red
        # Cl-、Br- 只在酸性条件下才被 H2O2、ClO- 等氧化
        weak_halide = red_c.red in self.kb.acid_only_reductants
        cands = [products] + self._redox_product_strategies(
            new_particles, spectators,
            allow_neutral=not has_proton and not comproportionation and not weak_halide)
        fixed = set(spectators) - {ox_c.ox, red_c.red, "H+", "OH-"} - set(new_particles)
        reactant_formulas = [s.formula for s in subs]
        if len(subs) > 2:
            # 多反应物：酸化剂等第三方的阴离子与旁观阳离子往往同时出现在多种盐中，
            # 盐的搭配需按"介质酸根优先与新生金属离子成盐"的惯例挑选
            cands = self._spanning_salt_sets(subs, new_particles, spectators) + cands
        seen: list[list[str]] = []
        for cand in cands:
            if cand is None or cand in seen:
                continue
            seen.append(cand)
            # 纯元素守恒解不唯一时（多反应物），追加"旁观离子守恒"约束
            ion_rows = self._ion_conservation_rows(reactant_formulas + cand, fixed)                 if fixed else []
            core_row = self._core_tracking_row(subs, red_c.red, red_product, cand)
            sets = [r for r in (ion_rows, ion_rows + ([core_row] if core_row else []))
                    if r] or None
            try:
                eq = self._make_equation(
                    reactant_formulas, cand, cond, tier="redox", notes=[note],
                    condition_label=cond.temperature if (
                        expected is not None and cond.temperature in (TEMP_HEAT, TEMP_HIGH)
                    ) else "",
                    constraint_sets=sets,
                )
            except BalanceError:
                continue
            if not self._spectators_conserved(eq, fixed):
                continue
            if eq.ionic_text and self._products_precipitate_each_other(cand):
                continue
            if expected is not None:
                if not eq.ionic_text:
                    continue
                left, right = eq.ionic_text.split("=")
                actual = tuple(Counter({f: n for n, f in split_side(side)}) for side in (left, right))
                if actual != expected:
                    continue
            return eq
        return None

    def _products_precipitate_each_other(self, products: list[str]) -> bool:
        """产物两两之间若还能生成更难溶的沉淀（AgOH 与 NaCl -> AgCl），该装配方案自相矛盾。"""
        kb = self.kb
        subs = []
        for p in products:
            try:
                sp = self.parser.parse(p)
            except Exception:  # noqa: BLE001
                continue
            if sp.cation is not None and sp.anion is not None:
                subs.append(sp)
        for x in subs:
            for y in subs:
                if x is y or x.cation.formula == "H+":
                    continue
                if y.anion.formula == x.anion.formula or y.cation.formula == x.cation.formula:
                    continue
                if y.anion.formula == "OH-":
                    continue        # 新生成的 OH- 化合物本身就是氢氧化物沉淀/强碱，不再判"互相沉淀"
                if kb.solubility(x.cation.formula, y.anion.formula) != "insoluble":
                    continue
                if kb.solubility(x.cation.formula, x.anion.formula) == "insoluble":
                    new_k = kb.ksp_key(x.cation.formula, y.anion.formula)
                    old_k = kb.ksp_key(x.cation.formula, x.anion.formula)
                    if new_k is None or old_k is None or new_k >= old_k:
                        continue
                return True
        return False

    def _core_tracking_row(
        self, subs: list[Substance], red: str, red_product: str, products: list[str],
    ) -> dict[str, int] | None:
        """还原剂中变价的核心原子全部进入其氧化产物（H2O2 的 O 全部成 O2、H2S 的 S 成 S）。

        多反应物时 O、H 等可同时来自介质与水，纯元素守恒解不唯一，需此约束定解。
        """
        from .parser import parse_formula as _pf

        def core_element(f: str) -> str | None:
            ion = self.kb.ions.get(f)
            comp = dict(ion.composition) if ion else _pf(f)
            heavy = [e for e in comp if e not in ("H", "O")]
            if len(heavy) == 1:
                return heavy[0]
            return "O" if not heavy and "O" in comp else None

        el = core_element(red)
        if el is None or core_element(red_product) != el:
            return None
        row: dict[str, int] = {}
        for sub in subs:
            if sub.formula == red:
                row[sub.formula] = _pf(red).get(el, 0)
            for ion, n in sub.ions:
                if ion.formula == red:
                    row[sub.formula] = row.get(sub.formula, 0) + n * ion.composition.get(el, 0)
        for f in products:
            if f == red_product:
                row[f] = _pf(f).get(el, 0)
                continue
            try:
                sub = self.parser.parse(f)
            except Exception:  # noqa: BLE001
                continue
            for ion, n in sub.ions:
                if ion.formula == red_product:
                    row[f] = row.get(f, 0) + n * ion.composition.get(el, 0)
        # 约束行以"反应物侧 = 产物侧"书写，产物计数在配平器内部取负
        return row if len(row) >= 2 else None

    def _ion_conservation_rows(
        self, species: list[str], ions: set[str]
    ) -> list[dict[str, int]]:
        """为配平器构造"某离子在两侧数目相等"的附加守恒行。"""
        rows: list[dict[str, int]] = []
        for ion_f in sorted(ions):
            row: dict[str, int] = {}
            for f in species:
                try:
                    sub = self.parser.parse(f)
                except Exception:  # noqa: BLE001
                    continue
                n = sum(k for ion, k in sub.ions if ion.formula == ion_f)
                if n:
                    row[f] = n
            if row:
                rows.append(row)
        return rows

    def _spanning_salt_sets(
        self, subs: list[Substance], new_particles: list[str], spectators: list[str]
    ) -> list[list[str]]:
        """多阳离子 x 多阴离子时，枚举"每种离子恰好出现在某种盐里"的最小盐组合。

        排序惯例（高中书写习惯）：
        1. 新生金属阳离子优先与介质酸（H2SO4 等提供 H+ 的反应物）的酸根成盐（MnSO4）；
        2. 其余离子尽量保持原来的搭配（KNO2 被氧化后写 KNO3）。
        """
        from itertools import combinations

        kb = self.kb
        cats: list[Ion] = []
        ans: list[Ion] = []
        molecules: list[str] = []
        for p in new_particles + spectators:
            ion = kb.ions.get(p)
            if ion is None:
                if p not in molecules:
                    molecules.append(p)
            elif ion.charge > 0 and ion.formula != "H+":
                if ion not in cats:
                    cats.append(ion)
            elif ion.charge < 0 and ion.formula != "OH-":
                if ion not in ans:
                    ans.append(ion)
        if len(cats) == 1 and len(ans) >= 2:
            # 单一阳离子 + 多种阴离子：每种阴离子各成一盐（6FeSO4 + 3H2O2 + 6HCl ->
            # 2Fe2(SO4)3 + 2FeCl3 + 6H2O）
            return [molecules + [self._compose_salt(cats[0], a) for a in ans]]
        if len(cats) < 2 or len(ans) < 2:
            return []
        # 每种离子的"来源物质"；新生粒子沿用其前身所在物质
        origin: dict[str, set[int]] = {}
        for idx, sub in enumerate(subs):
            for ion, _ in sub.ions:
                origin.setdefault(ion.formula, set()).add(idx)
        acid_idx = {i for i, sub in enumerate(subs)
                    if sub.cation is not None and sub.cation.formula == "H+"}
        new_set = set(new_particles)
        pairs = [(c, a) for c in cats for a in ans]
        need = len(cats) + len(ans) - 1
        scored: list[tuple[int, int, list[str]]] = []
        for order, combo in enumerate(combinations(pairs, need)):
            used_c = {c.formula for c, _ in combo}
            used_a = {a.formula for _, a in combo}
            if len(used_c) != len(cats) or len(used_a) != len(ans):
                continue
            score = 0
            for c, a in combo:
                if c.formula in new_set and origin.get(a.formula, set()) & acid_idx:
                    score += 2
                if c.formula in new_set and a.formula in new_set:
                    score -= 1
                src_c = origin.get(c.formula, set())
                src_a = origin.get(a.formula, set())
                if a.formula in new_set:
                    # 新生阴离子沿用其还原剂前身（NO2- -> NO3-）所在物质的阳离子
                    src_a = {i for i, sub in enumerate(subs)
                             for ion, _ in sub.ions
                             if ion.charge < 0 and ion.formula not in origin.get(
                                 a.formula, set()) and ion.formula not in spectators}
                if src_c & src_a:
                    score += 1
            salts = molecules + [self._compose_salt(c, a) for c, a in combo]
            scored.append((-score, order, salts))
        scored.sort(key=lambda t: (t[0], t[1]))
        return [salts for _, _, salts in scored]

    def _spectators_conserved(self, eq: Equation, fixed: set[str]) -> bool:
        """旁观离子（未参与得失电子者）在方程两侧的数目必须相等。

        防止配平器借"可变价"零空间解把旁观的 SO4^2- 等也拉进氧化还原
        （如 H2S + Fe2(SO4)3 被配成 5S，等于稀溶液中的硫酸根被还原）。
        """
        if not fixed:
            return True

        def tally(terms: list[tuple[int, str]]) -> Counter:
            out: Counter = Counter()
            for coef, f in terms:
                try:
                    sub = self.parser.parse(f)
                except Exception:  # noqa: BLE001
                    continue
                for ion, n in sub.ions:
                    if ion.formula in fixed:
                        out[ion.formula] += coef * n
            return out

        return tally(eq.reactants) == tally(eq.products)

    def _redox_product_strategies(
        self, new_particles: list[str], spectators: list[str], allow_neutral: bool = True
    ) -> list[list[str]]:
        """生成候选产物集合：默认装配，以及"强酸根优先与 H+ 成酸"的装配。"""
        out: list[list[str]] = []
        base = self._assemble_products(new_particles, spectators)
        if base:
            out.append(base)
        # 无阳离子（两端都是分子/阴离子）时，阴离子与 H+ 结合成酸：Cl2+SO2 -> HCl+H2SO4
        if not out:
            acid_only: list[str] = []
            for p in new_particles + spectators:
                ion = self.kb.ions.get(p)
                if ion is not None and ion.charge < 0:
                    acid = self.kb.anion_to_acid.get(ion.formula)
                    if acid and acid not in acid_only:
                        acid_only.append(acid)
                elif ion is None:
                    acid_only.append(p)
            if acid_only:
                out.append(acid_only)
        # 强酸根（SO4^2- 等）由分子还原剂氧化而来时，优先生成对应强酸
        acids: list[str] = []
        rest_new: list[str] = []
        for p in new_particles:
            acid = self.kb.anion_to_acid.get(p)
            if p in self.kb.strong_acid_anions and acid in self.kb.strong_acids:
                acids.append(acid)
            else:
                rest_new.append(p)
        if acids:
            alt = self._assemble_products(rest_new, spectators, extra=acids)
            if alt and alt not in out:
                out.append(alt)
        # 旁观粒子只有阳离子、没有可用于成盐的阴离子时：
        #   (a) 氧化剂被还原出的卤离子写成氢卤酸（Cl2 + Na2SO3 + H2O -> 2HCl + Na2SO4）
        #   (b) 其余阳离子配 OH- 成碱（H2O2 + 2KI -> I2 + 2KOH）
        only_cations = bool(spectators) and all(
            (self.kb.ions.get(s) is not None and self.kb.ions[s].charge > 0) for s in spectators)
        new_anions = [p for p in new_particles
                      if self.kb.ions.get(p) is not None and self.kb.ions[p].charge < 0]
        new_cations = [p for p in new_particles
                       if self.kb.ions.get(p) is not None and self.kb.ions[p].charge > 0]
        new_neutral = [p for p in new_particles if self.kb.ions.get(p) is None]
        if only_cations and len(new_anions) >= 2:
            # (a) 两种新生阴离子：其一写成酸（Cl2 + Na2SO3 + H2O -> 2HCl + Na2SO4）
            for acid_an in new_anions:
                acid = self.kb.anion_to_acid.get(acid_an)
                if acid is None:
                    continue
                rest = [p for p in new_particles if p != acid_an]
                cand = self._assemble_products(rest, spectators, extra=[acid])
                if cand and cand not in out:
                    out.append(cand)
        if only_cations and allow_neutral:
            # (b) 中性条件下氧化剂得电子生成 OH-：其中一种阳离子成碱，其余与新生阴离子成盐
            #     H2O2 + 2KI -> I2 + 2KOH；NaClO + 2KI + H2O -> NaCl + I2 + 2KOH
            for base_cat in dict.fromkeys(spectators):
                cand = list(new_neutral)
                cand.append(self._compose_salt(self.kb.ions[base_cat], self.kb.ion("OH-")))
                others = [s for s in dict.fromkeys(spectators) if s != base_cat]
                for an_f in new_anions:
                    for s in others or [base_cat]:
                        cand.append(self._compose_salt(self.kb.ions[s], self.kb.ions[an_f]))
                cand = list(dict.fromkeys(cand))
                if cand and cand not in out:
                    out.append(cand)
        if new_cations and not any(self.kb.ions.get(s) is not None
                                   and self.kb.ions[s].formula == "H+" for s in spectators):
            # (c) 无酸介质时被氧化生成的高价阳离子部分以氢氧化物析出
            #     6FeSO4 + 3H2O2 -> 2Fe2(SO4)3 + 2Fe(OH)3↓
            base = self._assemble_products(new_particles, spectators)
            if base:
                extra = [self._compose_salt(self.kb.ions[c], self.kb.ion("OH-"))
                         for c in new_cations]
                cand = list(dict.fromkeys(base + extra))
                if cand not in out:
                    out.append(cand)
        # 超集策略：同时给出全部可能的盐与酸，由配平器剔除零系数物种
        # （Fe3+ 氧化 SO2 -> FeCl2 + H2SO4 + HCl 这类需要"盐+酸"共存的情形）
        cats: list[Ion] = []
        ans: list[Ion] = []
        for p in rest_new + spectators:
            ion = self.kb.ions.get(p)
            if ion is None:
                continue
            (cats if ion.charge > 0 else ans).append(ion)
        if cats and ans:
            superset: list[str] = []
            # 保留分子产物（S、I2 等），否则超集会丢失被氧化的单质
            for p in new_particles:
                if self.kb.ions.get(p) is None and p not in superset:
                    superset.append(p)
            for cat in cats:
                for an in ans:
                    superset.append(self._compose_salt(cat, an))
            for an in ans:
                acid = self.kb.anion_to_acid.get(an.formula)
                if an.formula in self.kb.strong_acid_anions and acid:
                    superset.append(acid)
            superset.extend(a for a in acids if a not in superset)
            superset = list(dict.fromkeys(superset))
            if superset and superset not in out:
                out.append(superset)
        return out

    # ------------------------------------------------ Tier 2
    def _tier2_double_hydrolysis(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        for s1, s2 in ((a, b), (b, a)):
            if not self._ions_available(s1, cond) or not self._ions_available(s2, cond):
                continue
            cat, an = s1.cation, s2.anion
            if cat is None or an is None:
                continue
            key = (cat.formula, an.formula)
            if key not in self.kb.double_hydrolysis:
                continue
            driven = list(self.kb.double_hydrolysis[key])
            spectators = [i.formula for sub in (s1, s2) for i, _ in sub.ions
                          if i.formula not in (cat.formula, an.formula)]
            products = self._assemble_products([], spectators, extra=driven)
            if products is None:
                continue
            try:
                return self._make_equation(
                    [a.formula, b.formula], products, cond, tier="double_hydrolysis",
                    notes=[f"{cat.formula} 与 {an.formula} 发生完全双水解，相互促进至完全"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_acidic_oxide(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        for oxide, other in ((a, b), (b, a)):
            rule = self.kb.acidic_oxides.get(oxide.formula)
            if rule is None:
                continue
            # 规则1：酸性氧化物 + 碱 -> 正盐 + 水
            if other.anion is not None and other.anion.formula == "OH-":
                cat = other.cation
                if cat is None:
                    continue
                if self.kb.solubility(cat.formula, "OH-") == "insoluble":
                    # 难溶碱（Al(OH)3、Fe(OH)3、Cu(OH)2 等）一般不吸收 CO2/SO2：
                    # 对应的弱酸盐难溶、不会完全双水解。
                    # 例外：碱土金属氢氧化物（Mg(OH)2）能与过量 CO2 生成可溶酸式盐，
                    # 判据是"该阳离子的酸式盐可溶"，不是逐物质写死。
                    acid_an = rule.get("acid_anion")
                    if not (acid_an
                            and cond.amount_of(oxide.formula) == AMOUNT_EXCESS
                            and self.kb.solubility(cat.formula, acid_an) == "soluble"):
                        continue
                    salt = self._compose_salt(self.kb.ion(cat.formula), self.kb.ion(acid_an))
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], [salt], cond,
                            tier="acidic_oxide",
                            notes=[f"过量 {oxide.formula} 把难溶氢氧化物 {other.formula} "
                                   f"转化为可溶酸式盐 {salt}"],
                        )
                    except BalanceError:
                        continue
                salt = self._compose_salt(self.kb.ion(cat.formula),
                                          self.kb.ion(rule["normal_anion"]))
                try:
                    return self._make_equation(
                        [a.formula, b.formula], [salt, "H2O"], cond,
                        tier="acidic_oxide",
                        notes=[f"酸性氧化物 {oxide.formula} 与碱反应生成正盐"],
                    )
                except BalanceError:
                    continue
            # 规则3：偏铝酸盐 + 酸性氧化物 -> Al(OH)3 + 正盐/酸式盐。
            # 特例表只收了钠盐；钾、铷、铯的偏铝酸盐同一化学行为，按阳离子通用处理。
            al_an = other.anion
            if (al_an is not None and al_an.formula in ("AlO2-", "[Al(OH)4]-")
                    and other.cation is not None and rule.get("acid_anion")
                    and self.kb.solubility(other.cation.formula, rule["normal_anion"]) == "soluble"):
                excess = cond.amount_of(oxide.formula) == AMOUNT_EXCESS
                anion = rule["acid_anion"] if excess else rule["normal_anion"]
                salt = self._compose_salt(self.kb.ion(other.cation.formula), self.kb.ion(anion))
                try:
                    return self._make_equation(
                        [a.formula, b.formula], ["Al(OH)3", salt], cond,
                        tier="acidic_oxide",
                        notes=[f"{al_an.formula} 夺取 {oxide.formula} 形成的酸根，析出 Al(OH)3"],
                    )
                except BalanceError:
                    continue
            # 规则2：酸性氧化物 + 对应正盐(+水) -> 酸式盐（CO2+CaCO3+H2O 型）
            if (rule.get("acid_anion")
                    and other.anion is not None
                    and other.anion.formula == rule["normal_anion"]):
                cat = other.cation
                if cat is None:
                    continue
                salt = self._compose_salt(self.kb.ion(cat.formula),
                                          self.kb.ion(rule["acid_anion"]))
                try:
                    return self._make_equation(
                        [a.formula, b.formula], [salt], cond,
                        tier="acidic_oxide",
                        notes=["过量酸性氧化物把正盐转化为酸式盐"],
                    )
                except BalanceError:
                    continue
        return None

    def _tier2_oxide_reduction(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """金属氧化物被 H2/CO/C 还原：CuO+H2、Fe2O3+CO、CuO+C。"""
        kb = self.kb
        for oxide, reducer in ((a, b), (b, a)):
            metal = kb.reducible_oxides.get(oxide.formula)
            byp = kb.reducing_agents.get(reducer.formula)
            if metal is None or byp is None:
                continue
            if cond.temperature == TEMP_ROOM:
                continue
            try:
                return self._make_equation(
                    [a.formula, b.formula], [metal, byp], cond,
                    tier="oxide_reduction", non_aqueous=True,
                    notes=[f"{reducer.formula} 还原 {oxide.formula} 制得 {metal}"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_basic_oxide(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """碱性/两性氧化物：+ 水 -> 可溶碱；+ 酸 -> 盐 + 水；两性氧化物 + 强碱。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for oxide, other in ((a, b), (b, a)):
            # 两性表优先：ZnO/Al2O3 同时在碱性表里时要取到两性阴离子
            info = kb.amphoteric_oxides.get(oxide.formula) or kb.basic_oxides.get(oxide.formula)
            if info is None:
                continue
            cat = kb.ion(info["cation"])
            amphoteric = oxide.formula in kb.amphoteric_oxides
            # 氧化物 + 水 -> 碱（仅当对应碱可溶，即强碱）
            if other.formula == "H2O":
                base = self._compose_salt(cat, kb.ion("OH-"))
                if base in kb.strong_bases:
                    try:
                        return self._make_equation(
                            [oxide.formula, "H2O"], [base], cond, tier="basic_oxide",
                            notes=[f"活泼金属氧化物与水化合生成碱 {base}"],
                        )
                    except BalanceError:
                        continue
                return None  # CuO 等不与水反应
            # 氧化物 + 酸 -> 盐 + 水
            acid_anion = self._basic_solid_acid_anion(other, cond)
            if acid_anion is not None:
                salt = self._compose_salt(cat, acid_anion)
                try:
                    return self._make_equation(
                        [a.formula, b.formula], [salt, "H2O"], cond, tier="basic_oxide",
                        notes=[f"金属氧化物溶于酸生成盐 {salt}"],
                    )
                except BalanceError:
                    continue
            # 两性氧化物 + 强碱 -> 锌酸盐/铍酸盐/铝酸盐
            if (amphoteric and other.formula in kb.strong_bases
                    and other.cation is not None):
                amp_anion = info.get("anion")
                if amp_anion:
                    an_ion = kb.ion(amp_anion)
                else:
                    an_ion = kb.aluminate_ion()
                salt = self._compose_salt(kb.ion(other.cation.formula), an_ion)
                products = [salt] if an_ion.formula != "AlO2-" else [salt, "H2O"]
                try:
                    return self._make_equation(
                        [a.formula, b.formula], products, cond, tier="amphoteric",
                        notes=[f"{oxide.formula} 为两性氧化物，溶于强碱"],
                    )
                except BalanceError:
                    continue
        return None

    def _tier2_acid_salt_base(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """酸式盐 + 强碱 -> 正盐 + 水（NaHCO3+NaOH、Ca(HCO3)2+NaOH 等）。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for salt, base in ((a, b), (b, a)):
            if base.formula not in kb.strong_bases:
                continue
            an = salt.anion
            if an is None or an.formula not in kb.acid_anion_to_normal:
                continue
            if not self._ions_available(salt, cond):
                continue
            normal_an = kb.ion(kb.acid_anion_to_normal[an.formula])
            base_cat, salt_cat = base.cation, salt.cation
            if base_cat is None or salt_cat is None:
                continue
            # 正盐优先与"沉淀组合"的阳离子结合（Ca(HCO3)2+NaOH -> CaCO3↓）
            cats = [salt_cat, base_cat]
            cats.sort(key=lambda c: 0 if kb.solubility(c.formula, normal_an.formula)
                      in ("insoluble", "slightly") else 1)
            base_ppt = kb.solubility(base_cat.formula, normal_an.formula) in ("insoluble", "slightly")
            driven: list[str] = [self._compose_salt(kb.ion(cats[0].formula), normal_an), "H2O"]
            used = {an.formula, "OH-", cats[0].formula}
            spectators = [i.formula for sub in (a, b) for i, _ in sub.ions
                          if i.formula not in used]
            candidates: list[list[str]] = []
            first = self._assemble_products([], spectators, extra=driven)
            if first:
                candidates.append(first)
            # 剩余阳离子与未反应完的酸式酸根配对
            # （Ca(HCO3)2 + 少量NaOH -> CaCO3 + NaHCO3 + H2O）
            second = self._assemble_products([an.formula], spectators, extra=driven)
            # 碱的阳离子自身也与正酸根沉淀时（Ca(OH)2 + NaHSO4、Ba(OH)2 + Ca(HCO3)2），
            # 不能把它留成酸式盐，优先"两种阳离子都成正盐"
            if second and second not in candidates and not base_ppt:
                candidates.append(second)
            # 两种阳离子都与正酸根成盐（NaHSO4+Ba(OH)2 -> BaSO4+Na2SO4+H2O）
            multi = []
            for cat in dict.fromkeys([salt_cat.formula, base_cat.formula]):
                s_ = self._compose_salt(kb.ion(cat), normal_an)
                if s_ not in multi:
                    multi.append(s_)
            multi.append("H2O")
            if multi not in candidates:
                candidates.append(multi)
            if driven not in candidates:
                candidates.append(driven)
            for cand_products in candidates:
                try:
                    return self._make_equation(
                        [a.formula, b.formula], cand_products, cond,
                        tier="acid_salt_base",
                        notes=["酸式酸根与 OH- 中和生成正盐和水"],
                    )
                except BalanceError:
                    continue
        return None

    def _tier1_oxidizing_acid(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | _NoReaction | None:
        """浓硫酸 / 极稀硝酸的通用规律（特例表优先，这里只兜底）。

        浓 H2SO4：
          - 活泼金属及 H 之后的金属（Fe/Al 常温钝化另有特例）加热 -> 硫酸盐 + SO2 + H2O
          - 非金属 P -> H3PO4 + SO2；
          - 卤化物：Cl- / F- 只做高沸点酸制挥发性酸；Br- / I- 被氧化 -> X2 + SO2
        极稀 HNO3 + 活泼金属（Mg、Zn、Al 等，排在 H 前且非钝化）-> 硝酸盐 + NH4NO3 + H2O
        """
        kb = self.kb
        for metal, acid in ((a, b), (b, a)):
            conc = cond.concentration.get(acid.formula)
            if acid.formula == "H2SO4" and conc == "浓":
                if metal.category == "element" and metal.formula in kb.metal_activity:
                    if metal.formula in ("Au", "Pt"):
                        return _NoReaction("金、铂不与浓硫酸反应")
                    if cond.temperature == TEMP_ROOM and metal.formula in kb.passivating_metals:
                        return _NoReaction(f"常温下 {metal.formula} 在浓硫酸中钝化")
                    act = kb.metal_activity
                    if (cond.temperature == TEMP_ROOM and "H" in act
                            and act.index(metal.formula) > act.index("H")):
                        return _NoReaction(f"{metal.formula} 与浓硫酸需加热才反应")
                    ion = kb.metal_common_ion.get(metal.formula)
                    if ion is None:
                        continue
                    salt = self._compose_salt(kb.ion(ion), kb.ion("SO4^2-"))
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], [salt, "SO2", "H2O"], cond,
                            tier="oxidizing_acid", non_aqueous=True,
                            condition_label="Δ" if cond.temperature != TEMP_ROOM else "",
                            notes=["浓硫酸表现强氧化性，还原产物为 SO2"])
                    except BalanceError:
                        continue
                if metal.formula == "P":
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], ["H3PO4", "SO2", "H2O"], cond,
                            tier="oxidizing_acid", non_aqueous=True, condition_label="Δ",
                            notes=["浓硫酸把磷氧化为磷酸"])
                    except BalanceError:
                        continue
                # 卤化物 + 浓硫酸
                an = metal.anion
                cat = metal.cation
                if metal.is_ionic and an is not None and cat is not None and cat.formula != "H+":
                    if an.formula in ("Br-", "I-"):
                        x2 = "Br2" if an.formula == "Br-" else "I2"
                        bisulfate = self._compose_salt(kb.ion(cat.formula), kb.ion("HSO4-"))
                        try:
                            return self._make_equation(
                                [a.formula, b.formula], [bisulfate, "SO2", x2, "H2O"], cond,
                                tier="oxidizing_acid", non_aqueous=True,
                                notes=[f"浓硫酸把 {an.formula} 氧化为 {x2}，自身被还原为 SO2"])
                        except BalanceError:
                            continue
                    if an.formula in ("Cl-", "F-"):
                        hx = kb.anion_to_acid[an.formula]
                        normal = cond.temperature == "高温"
                        salt = self._compose_salt(kb.ion(cat.formula),
                                                  kb.ion("SO4^2-" if normal else "HSO4-"))
                        try:
                            return self._make_equation(
                                [a.formula, b.formula], [salt, hx], cond,
                                tier="oxidizing_acid", non_aqueous=True,
                                notes=["高沸点酸制低沸点（挥发性）酸"])
                        except BalanceError:
                            continue
            # 不溶于非氧化性酸的硫化物（Ag2S、PbS、CuS、HgS 除外）被硝酸氧化溶解：
            # 稀 HNO3 -> 硝酸盐 + S + NO；浓 HNO3 -> 硫酸(盐) + NO2
            if (acid.formula == "HNO3" and metal.is_ionic and metal.anion is not None
                    and metal.anion.formula == "S2-" and metal.formula in kb.acid_insoluble_salts
                    and metal.formula != "HgS" and cond.medium == MEDIUM_AQUEOUS):
                m_cat = metal.cation
                nitrate = self._compose_salt(kb.ion(m_cat.formula), kb.ion("NO3-"))
                if conc == "浓":
                    sulf_sol = kb.solubility(m_cat.formula, "SO4^2-")
                    if sulf_sol == "insoluble":
                        prods = [self._compose_salt(kb.ion(m_cat.formula), kb.ion("SO4^2-")),
                                 "NO2", "H2O"]
                    else:
                        prods = [nitrate, "H2SO4", "NO2", "H2O"]
                    note = "浓硝酸把难溶硫化物中的 S(-2) 氧化为 SO4^2-，自身还原为 NO2"
                else:
                    prods = [nitrate, "S", "NO", "H2O"]
                    note = "稀硝酸把难溶硫化物中的 S(-2) 氧化为单质硫，自身还原为 NO"
                try:
                    return self._make_equation(
                        [a.formula, b.formula], prods, cond, tier="oxidizing_acid",
                        notes=[note])
                except BalanceError:
                    pass
            if acid.formula == "HNO3" and conc == "极稀":
                if (metal.category == "element" and metal.formula in kb.ammonium_reducing_metals):
                    ion = kb.metal_common_ion.get(metal.formula)
                    salt = self._compose_salt(kb.ion(ion), kb.ion("NO3-"))
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], [salt, "NH4NO3", "H2O"], cond,
                            tier="oxidizing_acid",
                            notes=["极稀硝酸与活泼金属反应，还原产物为 NH4+"])
                    except BalanceError:
                        continue
        return None

    def _tier2_element_combination(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """单质 + 单质 -> 二元化合物（价态取知识库 element_combination 表）。

        表结构：{非金属单质: {"anion_group": 阴离子基团, "charge": 价态,
                             "temperature": [可发生的温度], 金属: 覆盖价态}}
        Ca + O2 -> CaO；Zn + O2 -> ZnO；Ag + S -> Ag2S；Hg + S -> HgS（常温研磨）；
        Fe + S -> FeS（低价）、Fe + Cl2 -> FeCl3（高价）；Cs + Br2 -> CsBr。
        """
        if a.category != "element" or b.category != "element":
            return None
        table = self.kb.element_combination
        for metal, nonmetal in ((a, b), (b, a)):
            rule = table.get(nonmetal.formula)
            if rule is None:
                continue
            temps = rule.get("temperature")
            ov = rule.get("overrides", {}).get(metal.formula)
            if ov is not None and ov.get("temperature"):
                temps = ov["temperature"]
            if temps and cond.temperature not in temps:
                continue
            if metal.formula in rule.get("exclude", []):
                continue
            product = (ov or {}).get("product")
            if product is None:
                charge = (ov or {}).get("charge") or self.kb.element_default_charge(metal.formula)
                if charge is None:
                    continue
                product = self._binary_formula(metal.formula, charge,
                                               rule["anion_group"], rule["charge"])
            label = {"点燃": "点燃", "高温": "高温", "加热": "Δ"}.get(cond.temperature, "")
            try:
                return self._make_equation(
                    [a.formula, b.formula], [product], cond, tier="element_combination",
                    non_aqueous=True, condition_label=label,
                    notes=[f"{metal.formula} 与 {nonmetal.formula} 化合生成 {product}"],
                )
            except BalanceError:
                continue
        return None

    @staticmethod
    def _binary_formula(metal: str, m_charge: int, group: str, n_charge: int) -> str:
        g = gcd(m_charge, n_charge)
        nm, nn = n_charge // g, m_charge // g
        return f"{metal}{nm if nm > 1 else ''}{group}{nn if nn > 1 else ''}"

    def _tier2_oxide_combination(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """碱性氧化物 + 酸性氧化物 -> 含氧酸盐（CaO+CO2、Na2O+SO2、CaO+SiO2 高温）。"""
        kb = self.kb
        for basic, acidic in ((a, b), (b, a)):
            b_info = kb.basic_oxides.get(basic.formula)
            a_info = kb.acidic_oxides.get(acidic.formula)
            if b_info is None or a_info is None:
                continue
            # 只有强碱性氧化物（碱金属、Ca/Ba）能与 CO2/SO2 直接化合；MgO、CuO、Fe2O3 不行
            if not b_info.get("strong"):
                continue
            need = a_info.get("combine_temperature")
            if need and cond.temperature not in need:
                continue
            salt = self._compose_salt(kb.ion(b_info["cation"]), kb.ion(a_info["normal_anion"]))
            label = "高温" if cond.temperature == "高温" else (
                "Δ" if cond.temperature == "加热" else "")
            try:
                return self._make_equation(
                    [a.formula, b.formula], [salt], cond, tier="oxide_combination",
                    non_aqueous=True, condition_label=label,
                    notes=[f"碱性氧化物 {basic.formula} 与酸性氧化物 {acidic.formula} 化合生成 {salt}"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_weak_acid_salt(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """较强的弱酸（或其酸酐）+ 更弱酸的盐 -> 更弱的酸 + 新盐（强酸制弱酸的弱酸版）。

        CH3COOH + Na2CO3 -> CH3COONa + CO2 + H2O；CO2 + Na2SiO3 -> H2SiO3 + Na2CO3；
        CO2 + Ca(ClO)2 -> CaCO3 + HClO；CO2 + NaClO -> NaHCO3 + HClO。
        donor 的 pKa1 必须比被置换弱酸小 1 以上才判反应（避免 CH3COOH 与 HF 这类相近者误判）。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for donor, salt in ((a, b), (b, a)):
            info = kb.weak_acid_donors.get(donor.formula)
            if info is None or not salt.is_ionic:
                continue
            s_cat, s_an = salt.cation, salt.anion
            if s_cat is None or s_an is None or s_cat.formula == "H+":
                continue
            target = kb.anion_pka.get(s_an.formula)
            if target is None:
                continue
            pkas = info["pka"]
            if pkas[0] > target - 1.0:
                continue
            acid_an, normal_an = info.get("acid_anion"), info["normal_anion"]
            use = normal_an
            # 二元酸：被置换酸比 donor 的第二步更强时只能给出酸式盐（NaClO + CO2 -> NaHCO3），
            # 但正盐难溶时析出正盐（Ca(ClO)2 + CO2 -> CaCO3↓）
            if (acid_an and len(pkas) > 1 and target < pkas[1] - 1.0
                    and kb.solubility(s_cat.formula, normal_an) != "insoluble"):
                use = acid_an
            new_salt = self._compose_salt(kb.ion(s_cat.formula), kb.ion(use))
            weak = kb.anion_to_acid.get(s_an.formula)
            if weak is None:
                continue
            # 难溶的原盐需生成可溶的新盐才有驱动力（CaCO3 + CH3COOH 可溶解）
            if (not self._ions_available(salt, cond)
                    and kb.solubility(s_cat.formula, use) == "insoluble"):
                continue
            try:
                return self._make_equation(
                    [a.formula, b.formula], [weak, new_salt], cond,
                    tier="weak_acid_salt",
                    notes=[f"{donor.formula} 的酸性强于 {weak}，可从其盐中制得 {weak}"],
                )
            except BalanceError:
                continue
        return None

    def _basic_solid_acid_anion(self, acid: Substance, cond: Condition) -> Ion | None:
        """返回可溶解碱性固体的酸成盐时对应的阴离子。"""
        if acid.formula in self.kb.strong_acids and self._ions_available(acid, cond):
            return acid.anion
        donor = self.kb.weak_acid_donors.get(acid.formula)
        if donor and donor.get("dissolves_basic_solids"):
            return self.kb.ion(donor["normal_anion"])
        return None

    def _tier2_basic_carbonate_acid(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """碱式碳酸盐遇酸，晶格内的 OH- 和 CO3^2- 都消耗质子。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        for solid, acid in ((a, b), (b, a)):
            if solid.category != "basic_salt" or solid.cation is None:
                continue
            an = self._basic_solid_acid_anion(acid, cond)
            if an is None or self.kb.solubility(solid.cation.formula, an.formula) == "insoluble":
                continue
            salt = self._compose_salt(solid.cation, an)
            try:
                return self._make_equation(
                    [a.formula, b.formula], [salt, "H2O", "CO2"], cond,
                    tier="basic_carbonate_acid",
                    notes=["酸消耗晶格内的氢氧根和碳酸根，固体溶解并放出二氧化碳"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_insoluble_salt_acid(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """难溶盐遇强酸或难溶氢氧化物遇适用的酸，生成可溶盐。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for solid, acid in ((a, b), (b, a)):
            if (not solid.is_ionic or solid.category == "basic_salt"
                    or self._ions_available(solid, cond)):
                continue  # 可溶者走普通复分解
            if solid.formula in kb.acid_insoluble_salts:
                continue  # CuS、AgCl 等不溶于非氧化性稀酸
            s_cat, s_an = solid.cation, solid.anion
            if s_cat is None or s_an is None:
                continue
            if s_an.formula != "OH-" and acid.formula not in kb.strong_acids:
                continue  # 弱酸置换普通盐仍由 pKa 判据处理
            an = self._basic_solid_acid_anion(acid, cond)
            if an is None:
                continue
            # 生成的盐必须可溶（驱动力：弱电解质/气体生成 + 固体溶解）
            if kb.solubility(s_cat.formula, an.formula) == "insoluble":
                continue
            driven = self._metathesis_driver(kb.ion("H+"), s_an, cond)
            if driven is None:
                continue
            new_salt = self._compose_salt(kb.ion(s_cat.formula), kb.ion(an.formula))
            products = driven + [new_salt]
            try:
                return self._make_equation(
                    [a.formula, b.formula], products, cond, tier="insoluble_salt_acid",
                    notes=[f"难溶物 {solid.formula} 溶于 {acid.formula}"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_stepwise_acid(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """少量酸使多质子酸盐生成酸式盐或中性酸。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for salt, acid in ((a, b), (b, a)):
            if salt.anion is None or acid.cation is None:
                continue
            if acid.cation.formula != "H+" or acid.formula not in kb.strong_acids:
                continue
            if not self._ions_available(salt, cond) or not self._ions_available(acid, cond):
                continue
            # 逐步转移的触发：酸被显式标注少量，或题设给出 1:1 计量比
            # （1:1 意味着只有一半质子可用，K2CO3 + HBr 1:1 -> KHCO3 而不是放完 CO2）。
            one_to_one = False
            got = self._parse_ratio(cond.ratio)
            if got is not None:
                pair = got if salt is a else (got[1], got[0])
                one_to_one = pair == (1, 1)
            if cond.amount_of(acid.formula) != AMOUNT_LITTLE and not one_to_one:
                continue
            an = salt.anion
            step = kb.proton_steps.get(an.formula)
            if step is None or salt.cation is None:
                continue
            acid_an = acid.anion
            if acid_an is None:
                continue
            step_ion = kb.ions.get(step)
            if step_ion is not None:
                product = self._compose_salt(salt.cation, step_ion)
                note = f"酸少量，只发生第一步质子转移，生成酸式盐 {product}"
            elif kb.anion_to_acid.get(an.formula) == step:
                product = step
                note = f"按可用的酸计，部分或全部 {salt.formula} 转化为 {product}"
            else:
                continue
            # 旁观离子是原盐的阳离子（Na3PO4 + HCl -> Na2HPO4 + NaCl）
            other = self._compose_salt(salt.cation, acid_an)
            try:
                return self._make_equation(
                    [a.formula, b.formula], [product, other], cond,
                    tier="stepwise",
                    notes=[note],
                )
            except BalanceError:
                continue
        return None

    def _tier2_weak_acid_base(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """分子态弱酸 + 强碱 -> 盐 + 水（H3PO4、H2SO3、H2CO3、HClO、HF、H2S、CH3COOH）。

        这些酸在溶液中主要保持分子态，无法走"离子对"复分解，需要单独成盐。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        acid_to_anion: dict[str, str] = {}
        for anion, acid in kb.anion_to_acid.items():
            ion = kb.ions.get(anion)
            if ion is None:
                continue
            cur = acid_to_anion.get(acid)
            if cur is None or ion.charge < kb.ions[cur].charge:
                acid_to_anion[acid] = anion
        for acid, base in ((a, b), (b, a)):
            an_formula = acid_to_anion.get(acid.formula)
            if an_formula is None or base.formula not in kb.strong_bases:
                continue
            if acid.formula in kb.strong_acids:
                continue
            cat = base.cation
            if cat is None:
                continue
            salt = self._compose_salt(kb.ion(cat.formula), kb.ion(an_formula))
            try:
                return self._make_equation(
                    [a.formula, b.formula], [salt, "H2O"], cond,
                    tier="weak_acid_base",
                    notes=[f"{acid.formula} 为弱酸，与强碱中和生成盐 {salt}"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_metathesis(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        if not self._ions_available(a, cond) or not self._ions_available(b, cond):
            return None
        driven: list[str] = []
        notes: list[str] = []
        used: set[str] = set()
        for s1, s2 in ((a, b), (b, a)):
            cat, an = s1.cation, s2.anion
            if cat is None or an is None:
                continue
            prods = self._metathesis_driver(cat, an, cond)
            if prods:
                driven.extend(prods)
                used |= {cat.formula, an.formula}
                for p in prods:
                    color = self.kb.precipitate_colors.get(p)
                    if color:
                        notes.append(f"生成{color}沉淀 {p}")
        if not driven:
            return None
        spectators = [i.formula for sub in (a, b) for i, _ in sub.ions
                      if i.formula not in used]
        products = self._assemble_products([], spectators, extra=driven)
        if products is None:
            return None
        try:
            return self._make_equation(
                [a.formula, b.formula], products, cond, tier="metathesis", notes=notes,
            )
        except BalanceError:
            return None

    def _metathesis_driver(
        self, cat: Ion, an: Ion, cond: Condition
    ) -> list[str] | None:
        """判断阳/阴离子组合是否构成复分解驱动力，返回其产物。"""
        kb = self.kb
        if cat.formula == "H+" and an.formula == "OH-":
            return ["H2O"]
        if cat.formula == "H+" and an.formula in ("AlO2-", "[Al(OH)4]-"):
            return ["Al(OH)3"]          # 少量强酸：偏铝酸根结合 H+ 析出 Al(OH)3
        if cat.formula == "H+":
            acid = kb.anion_to_acid.get(an.formula)
            if acid is None:
                return None
            if acid in kb.unstable_products:
                return list(kb.unstable_products[acid]["products"])
            if acid in kb.weak_electrolytes:
                return [acid]
            return None
        if an.formula == "OH-" and cat.formula == "NH4+":
            entry = kb.unstable_products.get("NH3·H2O")
            if entry and cond.temperature in entry.get("when", {}).get("temperature", []):
                return list(entry["products"])
            return ["NH3·H2O"]
        salt = self._compose_salt(cat, an)
        sol = kb.solubility(cat.formula, an.formula)
        if sol == "insoluble":
            return [salt]
        # 微溶物作为生成物按沉淀处理（CaSO4、PbCl2、Ag2SO4），
        # 但两种强电解质的“可溶”阳离子与 OH- 生成微溶 Ca(OH)2 属于中学常见例外，不作为驱动力
        if sol == "slightly" and an.formula != "OH-":
            return [salt]
        return None

    def _tier2_binary_hydrolysis(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """离子型二元化合物水解：碳化物/氮化物/磷化物/硫化物/氢化物 + 水。

        CaC2 + 2H2O -> C2H2 + Ca(OH)2；Li3N + 3H2O -> 3LiOH + NH3；
        Al2S3 + 6H2O -> 2Al(OH)3 + 3H2S；Ca3P2 + 6H2O -> 3Ca(OH)2 + 2PH3。
        规律：阴离子取氢生成氢化物（C2H2 / NH3 / PH3 / H2S），阳离子生成氢氧化物。
        """
        if cond.medium == MEDIUM_DRY:
            return None
        kb = self.kb
        for salt, water in ((a, b), (b, a)):
            if water.formula != "H2O":
                continue
            entry = kb.binary_hydrolysis.get(salt.formula)
            if entry is None:
                continue
            cat = kb.ions.get(entry["cation"])
            if cat is None:
                continue
            hydroxy = self._compose_salt(cat, kb.ion("OH-"))
            hydride = entry["hydride"]
            extra = list(entry.get("extra", []))
            try:
                return self._make_equation(
                    [a.formula, b.formula], [hydroxy, hydride, *extra], cond,
                    tier="binary_hydrolysis",
                    notes=[f"{salt.formula} 遇水水解，生成 {hydride}"],
                )
            except BalanceError:
                continue
        return None

    def _tier2_aluminate_acid_salt(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """偏铝酸根夺取酸式酸根的 H+：AlO2- + HCO3- + H2O -> Al(OH)3 + CO3^2-。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for alu, acid_salt in ((a, b), (b, a)):
            al_an = alu.anion
            if al_an is None or al_an.formula not in ("AlO2-", "[Al(OH)4]-"):
                continue
            an = acid_salt.anion
            if an is None or an.formula not in ("HCO3-", "HSO3-"):
                continue
            normal = kb.ion(kb.acid_anion_to_normal[an.formula])
            cats = list(dict.fromkeys([alu.cation.formula, acid_salt.cation.formula]))
            cats.sort(key=lambda c: 0 if kb.solubility(c, normal.formula) == "insoluble" else 1)
            products = ["Al(OH)3"] + [self._compose_salt(kb.ion(c), normal) for c in cats]
            try:
                return self._make_equation(
                    [a.formula, b.formula], products, cond, tier="aluminate_acid_salt",
                    notes=[f"{al_an.formula} 结合 {an.formula} 电离出的 H+，析出 Al(OH)3"])
            except BalanceError:
                continue
        return None

    def _tier2_sulfur_comproportionation(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """S(-2) 与 S(+4) 归中析出单质硫：SO2/H2SO3 + 可溶硫化物（或硫氢化物）。

        2Na2S + 3SO2 -> 2Na2SO3 + 3S↓；SO2 过量时 SO3^2- 进一步变成 HSO3-（由链式推理完成）。
        这一步必须排在"弱酸制更弱酸"之前，否则会被误判为 SO2 置换出 H2S。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for ox, sulfide in ((a, b), (b, a)):
            if ox.formula not in ("SO2", "H2SO3"):
                continue
            an, cat = sulfide.anion, sulfide.cation
            if an is None or cat is None or an.formula not in ("S2-", "HS-"):
                continue
            if cat.formula == "H+" or not self._ions_available(sulfide, cond):
                continue
            sulfite = self._compose_salt(kb.ion(cat.formula), kb.ion("SO3^2-"))
            try:
                return self._make_equation(
                    [a.formula, b.formula], [sulfite, "S", "H2O"], cond,
                    tier="comproportionation",
                    notes=["S(-2) 与 S(+4) 发生归中反应，析出淡黄色单质硫"])
            except BalanceError:
                continue
        return None

    def _tier2_h2s_metal_salt(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """H2S + 重金属盐 -> 不溶于酸的硫化物 + 强酸（弱酸制强酸的特例）。

        CuSO4 + H2S -> CuS↓ + H2SO4；Ag2SO4 + H2S -> Ag2S↓ + H2SO4；
        FeS、ZnS 可溶于稀强酸，故 FeSO4/ZnSO4 + H2S 不反应。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for h2s, salt in ((a, b), (b, a)):
            if h2s.formula != "H2S" or not self._ions_available(salt, cond):
                continue
            cat, an = salt.cation, salt.anion
            if cat is None or an is None or cat.formula == "H+":
                continue
            sulfide = self._compose_salt(cat, kb.ion("S2-"))
            if sulfide not in kb.acid_insoluble_salts:
                continue
            acid = kb.anion_to_acid.get(an.formula)
            if acid is None:
                continue
            try:
                return self._make_equation(
                    [a.formula, b.formula], [sulfide, acid], cond, tier="h2s_metal_salt",
                    notes=[f"{sulfide} 极难溶且不溶于稀强酸，H2S 可从其盐溶液中沉淀出 {sulfide}"])
            except BalanceError:
                continue
        return None

    def _tier2_strong_acid_salt(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """强酸的酸式盐（NaHSO4）在水中完全电离出 H+，按"一元强酸 + 正盐"处理。

        NaHSO4 + Na2CO3 -> Na2SO4 + CO2 + H2O；NaHSO4 + BaCl2 -> BaSO4 + NaCl + HCl；
        NaHSO4 + Zn -> ZnSO4 + Na2SO4 + H2。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for acid_salt, other in ((a, b), (b, a)):
            an = acid_salt.anion
            cat = acid_salt.cation
            if an is None or cat is None or an.formula != "HSO4-":
                continue
            normal = kb.ion("SO4^2-")
            # (1) 与弱酸盐：H+ 置换弱酸
            #     难溶碳酸盐/亚硫酸盐/硫化物同样能被 H+ 溶解（CaCO3 + NaHSO4），
            #     判据是"阴离子可被 H+ 质子化生成弱酸或气体"，而不是"原盐能否电离"。
            o_cat, o_an = other.cation, other.anion
            protonatable = (o_an is not None and o_an.formula in kb.proton_steps
                            and other.formula not in kb.acid_insoluble_salts)
            if (other.is_ionic and o_an is not None
                    and (self._ions_available(other, cond) or protonatable)):
                driven = self._metathesis_driver(kb.ion("H+"), o_an, cond)
                if driven:
                    products = list(driven)
                    for c in dict.fromkeys([cat.formula, o_cat.formula]):
                        products.append(self._compose_salt(kb.ion(c), normal))
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], products, cond, tier="strong_acid_salt",
                            notes=[f"{acid_salt.formula} 完全电离出 H+，表现强酸性"])
                    except BalanceError:
                        pass
                # (2) 与可沉淀 SO4^2- 的阳离子：生成硫酸盐沉淀 + 原阳离子盐 + 酸
                if o_cat is not None and kb.solubility(o_cat.formula, "SO4^2-") == "insoluble":
                    ppt = self._compose_salt(kb.ion(o_cat.formula), normal)
                    side_salt = self._compose_salt(kb.ion(cat.formula), kb.ion(o_an.formula))
                    acid = kb.anion_to_acid.get(o_an.formula)
                    prods = [ppt, side_salt] + ([acid] if acid else [])
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], prods, cond, tier="strong_acid_salt",
                            notes=[f"SO4^2- 与 {o_cat.formula} 生成 {ppt} 沉淀"])
                    except BalanceError:
                        pass
            # (3) 与活泼金属：放出 H2
            if other.category == "element" and other.formula in kb.metal_activity:
                act = kb.metal_activity
                if "H" in act and act.index(other.formula) < act.index("H"):
                    ion = kb.metal_common_ion.get(other.formula)
                    if other.formula == "Fe":
                        ion = "Fe2+"
                    if ion is None:
                        continue
                    salt = self._compose_salt(kb.ion(ion), normal)
                    side = self._compose_salt(kb.ion(cat.formula), normal)
                    try:
                        return self._make_equation(
                            [a.formula, b.formula], [salt, side, "H2"], cond,
                            tier="strong_acid_salt",
                            notes=[f"{acid_salt.formula} 电离出的 H+ 与活泼金属反应放出 H2"])
                    except BalanceError:
                        pass
        return None

    def _tier2_ammonia_acid(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """NH3 + 强酸 -> 铵盐，水相中氨分子接受质子。"""
        kb = self.kb
        for nh3, acid in ((a, b), (b, a)):
            if nh3.formula != "NH3" or acid.formula not in kb.strong_acids:
                continue
            an = acid.anion
            if an is None:
                continue
            salt = self._compose_salt(kb.ion("NH4+"), kb.ion(an.formula))
            if cond.medium == MEDIUM_AQUEOUS:
                note = "水溶液中氨分子接受质子生成铵离子"
            else:
                note = "氨与强酸化合生成铵盐"
            try:
                return self._make_equation(
                    [a.formula, b.formula], [salt], cond, tier="ammonia_acid",
                    notes=[note])
            except BalanceError:
                continue
        return None

    def _tier2_precipitate_conversion(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """沉淀转化：难溶盐 + 可溶盐 -> 更难溶盐（Ksp 由小到大推进）。

        AgCl + KI -> AgI + KCl；AgCl + KSCN -> AgSCN + KCl；ZnS + CuSO4 -> CuS + ZnSO4；
        Mg(OH)2 + FeCl3 -> Fe(OH)3 + MgCl2。
        """
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for solid, soln in ((a, b), (b, a)):
            s_cat, s_an = solid.cation, solid.anion
            if s_cat is None or s_an is None:
                continue
            if kb.solubility(s_cat.formula, s_an.formula) != "insoluble":
                continue
            if not self._ions_available(soln, cond):
                continue
            # 难溶物不能是弱酸（H2SiO3 等）
            if solid.category in ("acid", "weak_acid"):
                continue
            for new_cat, new_an in ((soln.cation, s_an), (s_cat, soln.anion)):
                if new_cat is None or new_an is None:
                    continue
                if kb.solubility(new_cat.formula, new_an.formula) != "insoluble":
                    continue
                old_k = kb.ksp_key(s_cat.formula, s_an.formula)
                new_k = kb.ksp_key(new_cat.formula, new_an.formula)
                if old_k is None or new_k is None or new_k >= old_k:
                    continue      # 只能向更难溶（Ksp 更小）方向转化
                new_salt = self._compose_salt(kb.ion(new_cat.formula), kb.ion(new_an.formula))
                used = {new_cat.formula, new_an.formula}
                spectators = [i.formula for sub in (solid, soln) for i, _ in sub.ions
                              if i.formula not in used]
                products = self._assemble_products([], spectators, extra=[new_salt])
                if products is None:
                    continue
                try:
                    return self._make_equation(
                        [a.formula, b.formula], products, cond,
                        tier="precipitate_conversion",
                        notes=[f"由较易溶的 {solid.formula} 转化为更难溶的 {new_salt}"],
                    )
                except BalanceError:
                    continue
        return None

    def _tier2_hydroxide_ammonium(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """难溶氢氧化物 + 铵盐 -> 弱碱溶解沉淀（Mg(OH)2 + 2NH4Cl -> MgCl2 + 2NH3·H2O）。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for hydroxy, salt in ((a, b), (b, a)):
            cat = hydroxy.cation
            an = hydroxy.anion
            if cat is None or an is None or an.formula != "OH-":
                continue
            if kb.solubility(cat.formula, "OH-") != "insoluble":
                continue
            # 只有溶解度较大的氢氧化物（Mg(OH)2、Mn(OH)2）能被铵盐溶解；Fe(OH)3、Cu(OH)2 不能
            s = kb.ksp_key(cat.formula, "OH-")
            if s is None or s < 1e-5:
                continue
            if salt.cation is None or salt.cation.formula != "NH4+" or not salt.is_ionic:
                continue
            if not self._ions_available(salt, cond):
                continue
            new_salt = self._compose_salt(kb.ion(cat.formula), kb.ion(salt.anion.formula))
            ammonia = "NH3·H2O"
            try:
                return self._make_equation(
                    [a.formula, b.formula], [new_salt, ammonia], cond,
                    tier="hydroxide_ammonium",
                    notes=[f"铵盐与难溶碱 {hydroxy.formula} 反应，析出氨水"],
                )
            except BalanceError:
                continue
        return None

    def _tier3_amphoteric_metal(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """两性金属 + 强碱 -> 锌酸盐/铍酸盐 + H2。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for metal, base in ((a, b), (b, a)):
            ion_f = kb.amphoteric_metals.get(metal.formula)
            if ion_f is None or base.formula not in kb.strong_bases:
                continue
            cat = base.cation
            if cat is None:
                continue
            salt = self._compose_salt(kb.ion(cat.formula), kb.ion(ion_f))
            try:
                return self._make_equation(
                    [a.formula, b.formula], [salt, "H2"], cond,
                    tier="amphoteric_metal",
                    notes=[f"{metal.formula} 为两性金属，溶于强碱并放出氢气"],
                )
            except BalanceError:
                continue
        return None

    def _tier3_weak_base_precipitate(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        """弱碱（氨水）沉淀金属离子：AlCl3 + NH3·H2O -> Al(OH)3 + NH4Cl。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for salt, base in ((a, b), (b, a)):
            if base.formula != "NH3·H2O" or not self._ions_available(salt, cond):
                continue
            cat, an = salt.cation, salt.anion
            if cat is None or an is None:
                continue
            if cat.formula == "H+":
                # 氨水与强酸中和：H+ 不是金属阳离子，不能套"弱碱沉淀"模板
                if salt.formula not in kb.strong_acids:
                    continue
                ammonium = self._compose_salt(kb.ion("NH4+"), kb.ion(an.formula))
                try:
                    return self._make_equation(
                        [a.formula, b.formula], [ammonium, "H2O"], cond,
                        tier="weak_base", notes=["氨水与强酸发生中和反应，生成铵盐和水"],
                    )
                except BalanceError:
                    continue
            if kb.solubility(cat.formula, "OH-") != "insoluble":
                continue
            if kb.solubility(cat.formula, an.formula) != "soluble":
                continue      # 氨水只能沉淀溶液中的金属离子；微溶固体（MgCO3）不被氨水转化
            hydroxy = self._compose_salt(kb.ion(cat.formula), kb.ion("OH-"))
            ammonium = self._compose_salt(kb.ion("NH4+"), kb.ion(an.formula))
            try:
                return self._make_equation(
                    [a.formula, b.formula], [hydroxy, ammonium], cond,
                    tier="weak_base", notes=["氨水为弱碱，只能沉淀而不溶解该氢氧化物"],
                )
            except BalanceError:
                continue
        return None

    def _tier3_amphoteric(
        self, a: Substance, b: Substance, cond: Condition
    ) -> Equation | None:
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        kb = self.kb
        for amp, other in ((a, b), (b, a)):
            info = kb.amphoteric_hydroxides.get(amp.formula)
            if info is None or not self._ions_available(other, cond):
                continue
            cat, an = other.cation, other.anion
            # 溶于强碱 -> 铝酸盐 / 锌酸盐 / 铍酸盐
            if an is not None and an.formula == "OH-" and other.formula in kb.strong_bases:
                amp_an = (kb.ion(info["anion"]) if info.get("anion")
                          else kb.aluminate_ion())
                salt = self._compose_salt(kb.ion(cat.formula), amp_an)
                products = [salt] if amp_an.formula == "[Al(OH)4]-" else [salt, "H2O"]
                try:
                    return self._make_equation(
                        [a.formula, b.formula], products, cond, tier="amphoteric",
                        notes=[f"{amp.formula} 为两性氢氧化物，溶于强碱"],
                    )
                except BalanceError:
                    continue
            # 溶于强酸 -> 对应盐 + 水
            if cat is not None and cat.formula == "H+" and other.formula in kb.strong_acids:
                amp_cat = kb.ion(info["cation"])
                salt = self._compose_salt(amp_cat, kb.ion(an.formula))
                try:
                    return self._make_equation(
                        [a.formula, b.formula], [salt, "H2O"], cond, tier="amphoteric",
                        notes=[f"{amp.formula} 为两性氢氧化物，溶于强酸"],
                    )
                except BalanceError:
                    continue
        return None

    # ==================================================================
    # 公共装配工具
    # ==================================================================
    def _particle_pool(self, *args) -> list[tuple[str, int]]:
        """(粒子, 来源下标) 列表。可电离者给离子，否则给整体分子/单质。"""
        *subs, cond = args
        pool: list[tuple[str, int]] = []
        for idx, sub in enumerate(subs):
            if self._ions_available(sub, cond):
                for ion, _ in sub.ions:
                    pool.append((ion.formula, idx))
            else:
                pool.append((sub.formula, idx))
        return pool

    def _ions_available(self, sub: Substance, cond: Condition) -> bool:
        """该物质在水溶液中是否以自由离子大量存在——全引擎唯一的"可用性"判据。

        反应规则（复分解/沉淀/氧化还原的粒子池）与离子方程式拆写都必须由这里裁决，
        否则会出现"规则把它当离子用、离子式却写成分子"或反之的不一致。
        """
        if cond.medium != MEDIUM_AQUEOUS or not sub.is_ionic:
            return False
        if sub.category == "basic_salt" or sub.formula in self.kb.weak_electrolytes:
            return False
        cat, an = sub.cation, sub.anion
        if cat is None or an is None:
            return False
        if cat.formula == "H+":
            # 酸：只有强酸完全电离；未登记强弱的 H+ 盐不能默认为强酸
            return sub.formula in self.kb.strong_acids
        if an.formula == "OH-" and sub.formula in self.kb.strong_bases:
            return True
        # 自身离子不能共存的物质（Al2(CO3)3、FeI3）在水中不存在，更谈不上电离
        if self.kb.coexistence_issue(cat.formula, an.formula):
            return False
        # 微溶物（MgCO3、CaSO4、PbCl2）能提供少量自由离子，足够参与 Ksp 驱动的转化；
        # 但"由氨水沉淀"这类需要大量游离阳离子的模板另有更严的门控（见 _tier3_weak_base_precipitate）
        if sub.formula in self.kb.strong_bases:
            return True
        return self.kb.solubility(cat.formula, an.formula) in ("soluble", "slightly")

    def _species_invalid_reason(self, formula: str, cond: Condition) -> str | None:
        """水溶液中不能存在的物质（双水解或自身氧化还原）返回原因，否则 None。"""
        if cond.medium != MEDIUM_AQUEOUS:
            return None
        try:
            sub = self.parser.parse(formula)
        except Exception:  # noqa: BLE001
            return None
        cat, an = sub.cation, sub.anion
        if cat is None or an is None:
            return None
        issue = self.kb.coexistence_issue(cat.formula, an.formula)
        if issue == "hydrolysis":
            return f"{cat.formula} 与 {an.formula} 在水中完全双水解，{formula} 不能在水溶液中存在"
        if issue == "redox":
            return f"{cat.formula} 与 {an.formula} 会发生氧化还原，{formula} 不能在水溶液中存在"
        return None

    def _compose_salt(self, cat: Ion, an: Ion) -> str:
        if cat.formula == "NH4+" and an.formula == "OH-":
            return "NH3·H2O"            # 一水合氨不写作 NH4OH
        g = gcd(cat.charge, -an.charge)
        n_cat = -an.charge // g
        n_an = cat.charge // g

        def part(ion: Ion, n: int) -> str:
            if n == 1:
                return ion.group
            if ion.polyatomic:
                return f"({ion.group}){n}"
            return f"{ion.group}{n}"

        if an.formula in self.kb.anion_first_salts:   # 有机酸盐惯例：CH3COONa、(CH3COO)2Ca
            return part(an, n_an) + part(cat, n_cat)
        return part(cat, n_cat) + part(an, n_an)

    def _assemble_products(
        self, new_particles: list[str], spectators: list[str],
        extra: list[str] | None = None,
    ) -> list[str] | None:
        """把新生成粒子与旁观离子装配为宏观物质列表。"""
        kb = self.kb
        products: list[str] = list(extra or [])
        cations: list[Ion] = []
        anions: list[Ion] = []
        for p in new_particles + spectators:
            ion = kb.ions.get(p)
            if ion is None:
                if p not in products:
                    products.append(p)        # 分子/单质产物（I2、H2 等）
            elif ion.charge > 0:
                if ion not in cations:
                    cations.append(ion)
            else:
                if ion not in anions:
                    anions.append(ion)
        if cations and not anions or anions and not cations:
            return None
        if len(cations) > 1 and len(anions) > 1:
            return None                       # 多对多装配存在歧义，放弃该方案
        for cat in cations:
            for an in anions:
                salt = self._compose_salt(cat, an)
                if salt == "H2O" or salt == "HOH":
                    salt = "H2O"
                if salt not in products:
                    products.append(salt)
        return products or None

    # ------------------------------------------------ 方程式生成
    def _make_equation(
        self,
        reactants: list[str],
        products: list[str],
        cond: Condition,
        tier: str,
        notes: list[str] | None = None,
        condition_label: str = "",
        no_ionic: bool = False,
        non_aqueous: bool = False,
        constraint_sets: list[list[dict[str, int]]] | None = None,
        precipitates: list[str] | None = None,
    ) -> Equation:
        # 不稳定产物替换（H2CO3 -> H2O + CO2 等）
        final_products: list[str] = []
        notes = list(notes or [])
        replaced_from: str | None = None
        for p in products:
            entry = self.kb.unstable_products.get(p)
            if entry and self._unstable_applies(entry, cond):
                for q in entry["products"]:
                    if q not in final_products:
                        final_products.append(q)
                if entry.get("note"):
                    notes.append(entry["note"])
                replaced_from = p
            elif p not in final_products:
                final_products.append(p)
        # 产物若与反应物重复（如双水解装配出同种盐），剔除后无产物则失败
        final_products = [p for p in final_products if p not in reactants]
        if not final_products and replaced_from is not None:
            # 可逆水合（CO2 + H2O = H2CO3）：分解产物即反应物，保留分子式本身
            final_products = [replaced_from]
            notes = [n for n in notes if "不稳定" not in n]
        if not final_products:
            raise BalanceError("产物与反应物相同")
        if (tier != "special" and not non_aqueous and cond.medium == MEDIUM_AQUEOUS):
            for p in final_products:
                why = self._species_invalid_reason(p, cond)
                if why is not None:
                    # 装配出的盐在水中不能存在（Al2(CO3)3、FeI3）：该方案无效，交由其余规律
                    raise BalanceError(f"产物不能在水溶液中存在：{why}")

        bal_r = bal_p = None
        last_err: BalanceError | None = None
        for cs in [None] + list(constraint_sets or []):
            try:
                bal_r, bal_p = balance(reactants, final_products, constraints=cs)
                break
            except BalanceError as err:
                last_err = err
        if bal_r is None:
            raise last_err or BalanceError("无法配平")
        self._validate_conservation(bal_r, bal_p)
        markers = {} if non_aqueous else self._markers(bal_r, bal_p, cond)
        if not non_aqueous:
            # 特例声明的析出物（侯氏制碱中溶解度较小的 NaHCO3）
            markers.update({f: "↓" for f in (precipitates or [])})
        text = format_equation(bal_r, bal_p, condition_label, markers=markers)
        ionic = None
        if not no_ionic and not non_aqueous and cond.medium == MEDIUM_AQUEOUS:
            ionic = self._ionic_equation(bal_r, bal_p, markers, cond)
        eq = Equation(
            reactants=bal_r, products=bal_p, condition_label=condition_label,
            text=text, ionic_text=ionic, notes=notes, tier=tier,
            non_aqueous=non_aqueous,
        )
        return eq

    @staticmethod
    def _unstable_applies(entry: dict, cond: Condition) -> bool:
        when = entry.get("when")
        if not when:
            return True
        temps = when.get("temperature")
        return not temps or cond.temperature in temps

    @staticmethod
    def _validate_conservation(
        bal_r: list[tuple[int, str]], bal_p: list[tuple[int, str]],
    ) -> None:
        """守恒硬断言：两侧每种元素原子数严格相等，否则抛错、拒绝输出。"""
        from .parser import parse_formula as _pf

        tally: dict[str, int] = {}
        for coef, f in bal_r:
            try:
                atoms = _pf(f)
            except Exception as exc:  # noqa: BLE001
                raise BalanceError(f"无法解析物质 {f}: {exc}") from exc
            for el, n in atoms.items():
                tally[el] = tally.get(el, 0) + coef * n
        for coef, f in bal_p:
            try:
                atoms = _pf(f)
            except Exception as exc:  # noqa: BLE001
                raise BalanceError(f"无法解析物质 {f}: {exc}") from exc
            for el, n in atoms.items():
                tally[el] = tally.get(el, 0) - coef * n
        bad = {el: v for el, v in tally.items() if v}
        if bad:
            raise BalanceError(f"方程式不守恒: {bad}")

    def _validate_ionic(self, lhs: Counter, rhs: Counter, cond: Condition) -> None:
        """净离子方程式硬断言：元素守恒 + 电荷守恒。"""
        def tally(counter: Counter) -> tuple[dict[str, int], int]:
            atoms: dict[str, int] = {}
            charge = 0
            for formula, coef in counter.items():
                ion = self.kb.ions.get(formula)
                if ion is None:
                    from .parser import parse_formula as _pf
                    comp, ch = _pf(formula), 0
                else:
                    comp, ch = ion.composition, ion.charge
                for el, n in comp.items():
                    atoms[el] = atoms.get(el, 0) + coef * n
                charge += coef * ch
            return atoms, charge

        a_l, c_l = tally(lhs)
        a_r, c_r = tally(rhs)
        diff = {el: a_l.get(el, 0) - a_r.get(el, 0) for el in set(a_l) | set(a_r)}
        diff = {el: v for el, v in diff.items() if v}
        if diff:
            raise BalanceError(f"离子方程式元素不守恒: {diff}")
        if c_l != c_r:
            raise BalanceError(f"离子方程式电荷不守恒: 左 {c_l} / 右 {c_r}")

    def _explicit_equation(
        self,
        kb_reactants: list[str],
        products: list[str],
        coeffs: dict,
        cond: Condition,
        notes: list[str] | None = None,
        condition_label: str = "",
        non_aqueous: bool = False,
        display_order: list[str] | None = None,
    ) -> Equation:
        """按知识库给定的化学计量直接成形（用于守恒方程不唯一的歧化反应）。

        系数与 kb_reactants 的顺序一一对应；display_order 用于按用户输入顺序展示。
        """
        # 系数按化学式键绑定，与输入顺序无关
        rc_map = dict(coeffs["reactants"])
        pc_map = dict(coeffs["products"])
        if set(rc_map) != set(kb_reactants) or set(pc_map) != set(products):
            raise BalanceError("显式计量的物种集合与声明不一致")
        order = display_order or kb_reactants
        if sorted(order) != sorted(kb_reactants):
            raise BalanceError("展示顺序与计量物种不一致")
        bal_r = [(int(rc_map[f]), f) for f in order]
        bal_p = [(int(pc_map[f]), f) for f in products]
        self._validate_conservation(bal_r, bal_p)
        markers = {} if non_aqueous else self._markers(bal_r, bal_p, cond)
        text = format_equation(bal_r, bal_p, condition_label, markers=markers)
        ionic = None
        if not non_aqueous and cond.medium == MEDIUM_AQUEOUS:
            ionic = self._ionic_equation(bal_r, bal_p, markers, cond)
        return Equation(reactants=bal_r, products=bal_p,
                        condition_label=condition_label, text=text,
                        ionic_text=ionic, notes=list(notes or []), tier="special",
                        non_aqueous=non_aqueous)

    def _markers(
        self, bal_r: list[tuple[int, str]], bal_p: list[tuple[int, str]], cond: Condition
    ) -> dict[str, str]:
        if cond.medium != MEDIUM_AQUEOUS:
            return {}
        reactant_set = {f for _, f in bal_r}
        markers: dict[str, str] = {}
        for _, f in bal_p:
            if f in reactant_set:
                continue
            if f in self.kb.gases:
                markers[f] = "↑"
                continue
            if (f in self.kb.basic_carbonates
                    or f in self.kb.precipitate_colors and (
                        len(parse_formula(f)) == 1
                        or self.kb.molecular_substances.get(f) == "weak_acid"
                    )):
                markers[f] = "↓"           # 单质、分子态硅酸或碱式盐的沉淀
                continue
            try:
                sub = self.parser.parse(f)
            except Exception:
                continue
            cat, an = sub.cation, sub.anion
            if cat and an and self.kb.solubility(cat.formula, an.formula) == "insoluble":
                markers[f] = "↓"
            elif (cat and an and an.formula != "OH-"
                  and self.kb.solubility(cat.formula, an.formula) == "slightly"
                  and f in self.kb.precipitate_colors):
                markers[f] = "↓"           # 微溶物析出（CaSO4、PbCl2、Ag2SO4）
        return markers

    def _ionic_equation(
        self,
        bal_r: list[tuple[int, str]],
        bal_p: list[tuple[int, str]],
        markers: dict[str, str],
        cond: Condition,
    ) -> str | None:
        def expand(terms: list[tuple[int, str]]) -> tuple[Counter, bool]:
            counter: Counter = Counter()
            any_split = False
            for coef, f in terms:
                split = None if markers.get(f) == "↓" else self._split_for_ionic(f, cond)
                if split is None:
                    counter[f] += coef
                else:
                    any_split = True
                    for ion_f, n in split:
                        counter[ion_f] += coef * n
            return counter, any_split

        lhs, split_l = expand(bal_r)
        rhs, split_r = expand(bal_p)
        if not (split_l or split_r):
            return None
        for key in set(lhs) & set(rhs):
            m = min(lhs[key], rhs[key])
            lhs[key] -= m
            rhs[key] -= m
        lhs = Counter({k: v for k, v in lhs.items() if v > 0})
        rhs = Counter({k: v for k, v in rhs.items() if v > 0})
        if not lhs or not rhs:
            return None
        self._validate_ionic(lhs, rhs, cond)
        g = 0
        for v in list(lhs.values()) + list(rhs.values()):
            g = gcd(g, v)
        if g > 1:
            lhs = Counter({k: v // g for k, v in lhs.items()})
            rhs = Counter({k: v // g for k, v in rhs.items()})

        def fmt(counter: Counter, mark: bool) -> str:
            parts = []
            for f, c in counter.items():
                coef = "" if c == 1 else str(c)
                suffix = markers.get(f, "") if mark else ""
                parts.append(f"{coef}{f}{suffix}")
            return " + ".join(parts)

        return f"{fmt(lhs, False)} = {fmt(rhs, True)}"

    def _split_for_ionic(
        self, formula: str, cond: Condition
    ) -> list[tuple[str, int]] | None:
        """离子方程式中是否拆写为离子。

        以 _ions_available（全引擎唯一的可用性判据）为前提，再叠加教材书写惯例：
        微溶盐（CaSO4、Ag2SO4）不拆，微溶强碱 Ca(OH)2 按澄清石灰水拆写。
        """
        kb = self.kb
        if formula == "H2O":
            return None
        try:
            sub = self.parser.parse(formula)
        except Exception:  # noqa: BLE001
            return None
        if not self._ions_available(sub, cond):
            return None
        cat, an = sub.cation, sub.anion
        if (kb.solubility(cat.formula, an.formula) != "soluble"
                and formula not in kb.strong_bases):
            return None
        return [(ion.formula, n) for ion, n in sub.ions]

    # ------------------------------------------------ 多步合并（总方程式）
    def _combine_steps(self, steps: list[Equation], cond: Condition) -> Equation:
        acc_r = Counter(steps[0].reactant_dict())
        acc_p = Counter(steps[0].product_dict())
        for step in steps[1:]:
            s_r = Counter(step.reactant_dict())
            s_p = Counter(step.product_dict())
            shared = [f for f in s_r if f in acc_p]
            if shared:
                f0 = shared[0]
                a_coef, b_coef = s_r[f0], acc_p[f0]
                g = gcd(a_coef, b_coef)
                scale_acc, scale_step = a_coef // g, b_coef // g
                acc_r = Counter({k: v * scale_acc for k, v in acc_r.items()})
                acc_p = Counter({k: v * scale_acc for k, v in acc_p.items()})
                s_r = Counter({k: v * scale_step for k, v in s_r.items()})
                s_p = Counter({k: v * scale_step for k, v in s_p.items()})
            acc_r += s_r
            acc_p += s_p
            for key in set(acc_r) & set(acc_p):
                m = min(acc_r[key], acc_p[key])
                acc_r[key] -= m
                acc_p[key] -= m
            acc_r = Counter({k: v for k, v in acc_r.items() if v > 0})
            acc_p = Counter({k: v for k, v in acc_p.items() if v > 0})
        return self._equation_from_counts(acc_r, acc_p, steps, cond)

    def _equation_from_counts(
        self, acc_r: Counter, acc_p: Counter, steps: list[Equation], cond: Condition
    ) -> Equation:
        """由净计量（反应物/产物计数）生成总方程式：约分、守恒校验、标注与离子式。"""
        g = 0
        for v in list(acc_r.values()) + list(acc_p.values()):
            g = gcd(g, v)
        if g > 1:
            acc_r = Counter({k: v // g for k, v in acc_r.items()})
            acc_p = Counter({k: v // g for k, v in acc_p.items()})
        bal_r = [(v, k) for k, v in acc_r.items()]
        bal_p = [(v, k) for k, v in acc_p.items()]
        self._validate_conservation(bal_r, bal_p)
        markers = self._markers(bal_r, bal_p, cond)
        label = next((s.condition_label for s in steps if s.condition_label), "")
        text = format_equation(bal_r, bal_p, label, markers=markers)
        ionic = self._ionic_equation(bal_r, bal_p, markers, cond) \
            if cond.medium == MEDIUM_AQUEOUS else None
        return Equation(reactants=bal_r, products=bal_p, condition_label=label,
                        text=text, ionic_text=ionic, tier="overall")

    # ------------------------------------------------
    def _no_reaction_reason(self, a: Substance, b: Substance, cond: Condition) -> str:
        if (self._ions_available(a, cond) and self._ions_available(b, cond)):
            return ("混合后无沉淀、气体、弱电解质生成，也无氧化还原反应发生，"
                    "各离子在溶液中大量共存")
        return "未命中任何反应规律：无氧化还原、复分解、双水解或特例反应条件"
