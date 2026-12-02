"""Dispatch a mixed batch to the supported aqueous equilibrium models."""

from __future__ import annotations

from collections import Counter
from dataclasses import replace
from math import isfinite
from typing import TYPE_CHECKING

from .aqueous_models import AqueousMixture, AqueousResult

if TYPE_CHECKING:
    from .engine import ReactionEngine


def _inert_electrolytes(mixture: AqueousMixture, engine: ReactionEngine) -> AqueousResult | None:
    """Full dissociation for alkali halides and nitrates."""
    if mixture.solids or mixture.environment.get("activity_model", "ideal_molar") != "ideal_molar":
        return None
    amounts: Counter = Counter()
    for formula, moles in mixture.solutes.items():
        solute = engine.parser.parse(formula)
        cation, anion = solute.cation, solute.anion
        if not cation or not anion or cation.formula not in {"Li+", "Na+", "K+", "Rb+", "Cs+"}:
            return None
        if anion.formula not in {"Cl-", "Br-", "I-", "NO3-"}:
            return None
        for ion, count in solute.ions:
            charge = abs(ion.charge)
            sign = "+" if ion.charge > 0 else "-"
            name = f"{ion.group}^{charge if charge != 1 else ''}{sign}(aq)"
            amounts[name] += moles * count
    amounts["H^+(aq)"] = amounts["OH^-(aq)"] = 1e-7 * mixture.volume_l
    return AqueousResult(model="ideal_molar", reaction_occurs=False,
                         observables={"pH": 7.0}, final_species_mol=dict(amounts),
                         diagnostics={"method": "完全解离的中性电解质和水的自解离"})


def simulate(mixture: AqueousMixture, engine: ReactionEngine) -> AqueousResult:
    from .aqueous_acidbase import solve as solve_acid_base
    from .aqueous_metals import solve_metal
    from .aqueous_precipitation import solve_precipitation

    env = mixture.environment
    model = env.get("activity_model", "ideal_molar")
    temperature = env.get("temperature_C", 25)
    pressure = env.get("pressure_atm", 1)
    if type(temperature) not in (int, float) or not isinstance(model, str):
        raise ValueError("temperature_C 应为数字，activity_model 应为字符串")
    if type(pressure) not in (int, float) or not 0 < pressure < float("inf"):
        raise ValueError("pressure_atm 应为有限正数")
    exposed_metal = not (mixture.solids.keys() & {"Ag", "Cu", "Fe", "Zn"}) or (
        env.get("metal_surface", "clean_exposed") == "clean_exposed"
        and env.get("atmosphere", "inert") == "inert"
    )
    constraints = (
        (env.get("solvent", "water") == "water", "仅支持以水为溶剂的体系"),
        (temperature == 25, "当前平衡常数适用于 25 °C"),
        (env.get("volume_model", "additive") == "additive", "当前模型采用可加和体积"),
        (env.get("gas_exchange", "none") == "none" and env.get("headspace", "negligible") == "negligible",
         "当前模型适用于无气体交换且顶空可忽略的体系"),
        (exposed_metal, "金属模型要求干净暴露的金属表面和惰性气氛"),
        (model in {"ideal_molar", "phreeqc_dat_3.7.3"}, "未注册此活度模型"),
    )
    for valid, reason in constraints:
        if not valid:
            return AqueousResult(model=model, reaction_occurs=None, status="unsupported",
                                 diagnostics={"reason": reason}, volume_l=mixture.volume_l)

    adapters = (solve_metal, solve_precipitation, lambda batch, _: solve_acid_base(batch),
                _inert_electrolytes)
    for solve in adapters:
        try:
            result = solve(mixture, engine)
        except ArithmeticError as exc:
            return AqueousResult(model=model, reaction_occurs=None, status="failed",
                                 diagnostics={"reason": "数值计算失败", "error": type(exc).__name__},
                                 volume_l=mixture.volume_l)
        if result is None:
            continue
        if (any(not isfinite(value) for value in result.observables.values())
                or any(not isfinite(value) or value < 0 for value in result.final_species_mol.values())):
            return AqueousResult(model=result.model, reaction_occurs=None, status="failed",
                                 diagnostics={"reason": "计算未产生有效的物种库存"},
                                 volume_l=mixture.volume_l)
        return replace(result, volume_l=mixture.volume_l)
    return AqueousResult(model=model, reaction_occurs=None, status="unsupported",
                         diagnostics={"reason": "当前模型未覆盖这一组投料及相态"}, volume_l=mixture.volume_l)
