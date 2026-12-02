"""Ideal 25 °C equilibria for selected ligands, solids and metal couples."""

from __future__ import annotations

import json
from collections.abc import Callable
from itertools import accumulate
from math import lcm, log10, sqrt
from pathlib import Path
from typing import TYPE_CHECKING

from .aqueous_models import AqueousMixture, AqueousResult

if TYPE_CHECKING:
    from .engine import ReactionEngine

_DATA = json.loads((Path(__file__).parent / "data" / "aqueous_metals.json").read_text(encoding="utf-8"))
_KW = 1e-14
_KB = _DATA["ammonia_kb"]
_NERNST = 8.314462618 * 298.15 * 2.302585092994046 / 96485.33212
_HALIDE_KSP = _DATA["halide_ksp"]
_IONS = _DATA["metal_ions"]
_TRACE_SOLID_FRACTION = 0.01
_TRACE_DEPOSIT_FRACTION = 0.001

# These salts supply one metal ion per formula unit in the reduced ideal model.
_SALTS = {
    "AgNO3": ("Ag", "NO3^-(aq)", 1),
    "Cu(NO3)2": ("Cu", "NO3^-(aq)", 2),
    "CuSO4": ("Cu", "SO4^2-(aq)", 1),
    "Fe(NO3)2": ("Fe", "NO3^-(aq)", 2),
    "FeSO4": ("Fe", "SO4^2-(aq)", 1),
    "Zn(NO3)2": ("Zn", "NO3^-(aq)", 2),
    "ZnSO4": ("Zn", "SO4^2-(aq)", 1),
}


def _potential(metal: str) -> float:
    return _IONS[metal]["potential_v"]


_AG_THIO_BETAS = tuple(10 ** power for power in accumulate(_DATA["silver_thiosulfate_stepwise_log_k_20c"]))
_ZN_KSP = 10 ** (2 * (_DATA["zinc_hydroxide_potential_v"] - _potential("Zn")) / _NERNST)
_ZN_OH_BETA = 10 ** (2 * (_potential("Zn") - _DATA["zincate_potential_v"]) / _NERNST)
_ZN_AMMINE_BETA = 10 ** (2 * (_potential("Zn") - _DATA["zinc_ammine_potential_v"]) / _NERNST)
_AG_OXIDE_PRODUCT_LIMIT = 10 ** ((_DATA["silver_oxide_potential_v"] - _potential("Ag")) / _NERNST)
_IRON_SULFATE = {name: 10 ** log_k for name, log_k in _DATA["acidic_iron_sulfate_log_k"].items()}


def _ion(metal: str) -> str:
    charge = _IONS[metal]["charge"]
    return f"{metal}^{charge if charge > 1 else ''}+(aq)"


def _term(coefficient: int, species: str) -> str:
    return f"{coefficient if coefficient != 1 else ''}{species}"


def _zero(residual: Callable[[float], float], low: float, high: float) -> float:
    """Solve an increasing residual on a bracket, including rounded endpoints."""
    for _ in range(80):
        middle = low + (high - low) / 2
        if middle == low or middle == high:
            break
        if residual(middle) > 0:
            high = middle
        else:
            low = middle
    return low + (high - low) / 2


def _ammine(metal: str, coordination: int) -> str:
    charge = _IONS[metal]["charge"]
    return f"[{metal}(NH3){coordination}]^{charge if charge > 1 else ''}+(aq)"


def _silver_halide(mixture: AqueousMixture, solid: str) -> AqueousResult | None:
    halogen = solid[2:]
    salts = {f"Na{halogen}", f"K{halogen}"}
    if mixture.solutes.keys() - salts - {"NH3", "Na2S2O3"}:
        return None
    if "NH3" in mixture.solutes and "Na2S2O3" in mixture.solutes:
        return None
    volume = mixture.volume_l
    common = sum(mixture.solutes.get(salt, 0) for salt in salts) / volume
    loading = mixture.solids[solid] / volume
    ammonia = "NH3" in mixture.solutes
    ligand = "NH3" if ammonia else "Na2S2O3"
    ligand_total = mixture.solutes.get(ligand, 0) / volume
    formations = ({2: _DATA["ammine_beta"]["Ag"]} if ammonia
                  else dict(enumerate(_AG_THIO_BETAS, start=1)))
    ligand_species = "NH3(aq)" if ammonia else "S2O3^2-(aq)"
    halide = f"{halogen}^-(aq)"

    def partition(dissolved: float) -> tuple[float, float, float, float, dict[int, float]]:
        def form(free: float) -> tuple[float, float, float, dict[int, float]]:
            weights = {number: beta * free ** number for number, beta in formations.items()}
            dissolved_ion = dissolved / (1 + sum(weights.values()))
            bound = {number: dissolved_ion * weight for number, weight in weights.items()}
            hydroxide = sqrt(_KW + _KB * free) if ammonia else sqrt(_KW)
            protonated = _KB * free / hydroxide if ammonia else 0.0
            return dissolved_ion, hydroxide, protonated, bound

        def ligand_balance(free: float) -> float:
            _, _, protonated, bound = form(free)
            return free + sum(number * value for number, value in bound.items()) + protonated - ligand_total

        free = _zero(ligand_balance, 0.0, ligand_total) if ligand_total else 0.0
        silver, hydroxide, protonated, bound = form(free)
        return free, silver, hydroxide, protonated, bound

    def saturation(dissolved: float) -> float:
        _, silver, _, _, _ = partition(dissolved)
        return silver * (common + dissolved) - _HALIDE_KSP[solid]

    dissolved = loading if saturation(loading) <= 0 else _zero(saturation, 0, loading)
    free, silver, hydroxide, protonated, bound = partition(dissolved)
    complex_species = ({2: _ammine("Ag", 2)} if ammonia else {
        1: "[Ag(S2O3)]^-(aq)", 2: "[Ag(S2O3)2]^3-(aq)", 3: "[Ag(S2O3)3]^5-(aq)",
    })
    halide_mol = (common + dissolved) * volume
    remaining = (loading - dissolved) * volume
    occurs = dissolved / loading >= _TRACE_SOLID_FRACTION
    dominant_ligand_number = max(bound, key=bound.get)
    if bound[dominant_ligand_number] > silver:
        product = complex_species[dominant_ligand_number]
        equation = f"{solid}(s) + {_term(dominant_ligand_number, ligand_species)} -> {product} + {halide}"
    else:
        product = _ion("Ag")
        equation = f"{solid}(s) -> {product} + {halide}"
    species = {f"{solid}(s)": remaining, _ion("Ag"): silver * volume, halide: halide_mol}
    for salt in salts:
        if amount := mixture.solutes.get(salt, 0):
            species[f"{salt[:-len(halogen)]}^+(aq)"] = amount
    observables = {
        "silver_dissolved_mol": dissolved * volume,
        "starting_solid_remaining_mol": remaining,
    }
    if ligand_total:
        species[ligand_species] = free * volume
        species.update({complex_species[number]: amount * volume for number, amount in bound.items()})
        if ammonia:
            species.update({"NH4^+(aq)": protonated * volume, "OH^-(aq)": hydroxide * volume,
                            "H^+(aq)": _KW / hydroxide * volume})
            observables["pH"] = 14 + log10(hydroxide)
        else:
            species["Na^+(aq)"] = species.get("Na^+(aq)", 0.0) + 2 * ligand_total * volume
    return AqueousResult(
        model="ideal_silver_halide_complexation",
        reaction_occurs=occurs,
        net_ionic_equation=equation if occurs else None,
        species=(product, halide) if occurs else (),
        final_species_mol=species,
        observables=observables,
        diagnostics={
            "method": "单一银卤化物固相，联立配体平衡与物料守恒",
            "significant_dissolution_fraction": _TRACE_SOLID_FRACTION,
            "ligand_constant_temperature_C": 25 if ammonia or not ligand_total else 20,
        },
    )


def _zinc_hydroxide(mixture: AqueousMixture) -> AqueousResult | None:
    if mixture.solutes.keys() - {"NaOH", "KOH"}:
        return None
    volume = mixture.volume_l
    base = sum(mixture.solutes.values()) / volume
    loading = mixture.solids["Zn(OH)2"] / volume

    def partition(hydroxide: float) -> tuple[float, float]:
        hydroxo_ratio = _ZN_OH_BETA * hydroxide ** 4
        zinc = min(loading / (1 + hydroxo_ratio), _ZN_KSP / hydroxide ** 2)
        return zinc, zinc * hydroxo_ratio

    def charge_balance(hydroxide: float) -> float:
        zinc, zincate = partition(hydroxide)
        return hydroxide + 2 * zincate - 2 * zinc - _KW / hydroxide - base

    hydroxide = _zero(charge_balance, 1e-24, max(1.0, base + 2 * loading + 1))
    zinc, zincate = partition(hydroxide)
    dissolved = min(loading, zinc + zincate)
    remaining = (loading - dissolved) * volume
    occurs = dissolved / loading >= _TRACE_SOLID_FRACTION
    products = ("[Zn(OH)4]^2-(aq)",) if zincate >= zinc else ("Zn^2+(aq)", "OH^-(aq)")
    equation = ("Zn(OH)2(s) + 2OH^-(aq) -> [Zn(OH)4]^2-(aq)" if zincate >= zinc
                else "Zn(OH)2(s) -> Zn^2+(aq) + 2OH^-(aq)")
    species = {
        "Zn(OH)2(s)": remaining,
        "Zn^2+(aq)": zinc * volume,
        "[Zn(OH)4]^2-(aq)": zincate * volume,
        "OH^-(aq)": hydroxide * volume,
        "H^+(aq)": _KW / hydroxide * volume,
    }
    species.update({f"{salt[:-2]}^+(aq)": amount for salt, amount in mixture.solutes.items()})
    return AqueousResult(
        model="ideal_zinc_hydroxide",
        reaction_occurs=occurs,
        net_ionic_equation=equation if occurs else None,
        species=products if occurs else (),
        final_species_mol=species,
        observables={"pH": 14 + log10(hydroxide),
                     "zinc_dissolved_mol": dissolved * volume,
                     "starting_solid_remaining_mol": remaining},
        diagnostics={"method": "游离 Zn²⁺、四羟基合锌离子和 Zn(OH)₂ 单固相",
                     "significant_dissolution_fraction": _TRACE_SOLID_FRACTION},
    )


def _metal_ammine(mixture: AqueousMixture, salt: str) -> AqueousResult | None:
    metal, anion, anion_count = _SALTS[salt]
    if metal not in _DATA["ammine_coordination"]:
        return None
    volume = mixture.volume_l
    metal_total = mixture.solutes[salt] / volume
    ligand_total = mixture.solutes["NH3"] / volume
    beta = _ZN_AMMINE_BETA if metal == "Zn" else _DATA["ammine_beta"][metal]
    hydroxide_ksp = (_ZN_KSP if metal == "Zn" else _DATA["hydroxide_ksp"].get(metal))
    coordination = _DATA["ammine_coordination"][metal]

    def partition(free: float) -> tuple[float, float, float, float]:
        weight = beta * free ** coordination
        water_and_ammonia = _KW + _KB * free

        def hydroxide(precipitate: float) -> float:
            # Charge balance after removal of one metal dication per formula unit.
            return water_and_ammonia / (sqrt(precipitate ** 2 + water_and_ammonia) + precipitate)

        precipitate = 0.0
        if hydroxide_ksp is not None and metal_total * water_and_ammonia / (1 + weight) > hydroxide_ksp:
            def saturation(candidate: float) -> float:
                return hydroxide_ksp - (metal_total - candidate) * hydroxide(candidate) ** 2 / (1 + weight)
            precipitate = _zero(saturation, 0, metal_total)
        free_metal = (metal_total - precipitate) / (1 + weight)
        return free_metal, free_metal * weight, precipitate, hydroxide(precipitate)

    def ligand_balance(free: float) -> float:
        _, complexed, _, hydroxide = partition(free)
        return free + _KB * free / hydroxide + coordination * complexed - ligand_total

    free = _zero(ligand_balance, 0, ligand_total)
    metal_free, bound, precipitate, hydroxide = partition(free)
    # A silver oxide phase requires a different speciation branch.
    if metal == "Ag" and metal_free * hydroxide > _AG_OXIDE_PRODUCT_LIMIT:
        return None
    product = _ammine(metal, coordination)
    hydroxide_solid = f"{metal}(OH)2(s)"
    protonated = _KB * free / hydroxide
    occurs = (bound + precipitate) / metal_total >= _TRACE_SOLID_FRACTION
    products = (product,) if bound >= precipitate else (hydroxide_solid, "NH4^+(aq)")
    equation = (f"{_ion(metal)} + {coordination}NH3(aq) -> {product}"
                if bound >= precipitate else
                f"{_ion(metal)} + 2NH3(aq) + 2H2O(l) -> {hydroxide_solid} + 2NH4^+(aq)")
    species = {
        _ion(metal): metal_free * volume,
        product: bound * volume,
        anion: anion_count * mixture.solutes[salt],
        "NH3(aq)": free * volume,
        "NH4^+(aq)": protonated * volume,
        "OH^-(aq)": hydroxide * volume,
        "H^+(aq)": _KW / hydroxide * volume,
    }
    if precipitate:
        species[hydroxide_solid] = precipitate * volume
    observables = {"pH": 14 + log10(hydroxide), "precipitate_amount_mol": precipitate * volume}
    if metal == "Cu":
        observables["copper_ammine_mol"] = bound * volume
    return AqueousResult(
        model="ideal_metal_ammine",
        reaction_occurs=occurs,
        net_ionic_equation=equation if occurs else None,
        species=products if occurs else (),
        final_species_mol=species,
        observables=observables,
        diagnostics={"method": "氨的电离、主要氨配离子及支持的金属氢氧化物固相",
                     "significant_metal_fraction": _TRACE_SOLID_FRACTION},
    )


def _metal_displacement(mixture: AqueousMixture, donor: str, salt: str) -> AqueousResult:
    target, anion, anion_count = _SALTS[salt]
    volume = mixture.volume_l
    start_target = mixture.solutes[salt]
    start_donor = mixture.solids[donor]
    n_electrons = lcm(_IONS[target]["charge"], _IONS[donor]["charge"])
    target_coefficient = n_electrons // _IONS[target]["charge"]
    donor_coefficient = n_electrons // _IONS[donor]["charge"]
    maximum = min(start_target / target_coefficient, start_donor / donor_coefficient)
    log_k = n_electrons * (_potential(target) - _potential(donor)) / _NERNST

    log_volume = log10(volume)

    def reaction_quotient(extent: float) -> float:
        target_remaining = start_target - target_coefficient * extent
        if target_remaining <= 0:
            return float("inf")
        log_target = log10(target_remaining) - log_volume
        log_donor = log10(extent) + log10(donor_coefficient) - log_volume
        return donor_coefficient * log_donor - target_coefficient * log_target - log_k

    extent = maximum if reaction_quotient(maximum) <= 0 else _zero(reaction_quotient, 0, maximum)
    deposited = target_coefficient * extent
    dissolved = donor_coefficient * extent
    occurs = extent / maximum >= _TRACE_DEPOSIT_FRACTION
    equation = None
    if occurs:
        equation = (f"{_term(donor_coefficient, f'{donor}(s)')} + {_term(target_coefficient, _ion(target))}"
                    f" -> {_term(donor_coefficient, _ion(donor))} + {_term(target_coefficient, f'{target}(s)')}")
    return AqueousResult(
        model="ideal_metal_displacement",
        reaction_occurs=occurs,
        net_ionic_equation=equation,
        species=(_ion(donor), f"{target}(s)") if occurs else (),
        final_species_mol={f"{donor}(s)": max(0.0, start_donor - dissolved),
                     f"{target}(s)": deposited,
                     _ion(donor): dissolved,
                     _ion(target): max(0.0, start_target - deposited),
                     anion: anion_count * start_target},
        observables={"target_metal_deposited_mol": deposited,
                     "donor_metal_dissolved_mol": dissolved},
        diagnostics={"method": "单一金属电对的理想平衡",
                     "significant_displacement_fraction": _TRACE_DEPOSIT_FRACTION,
                     "extent_mol": extent},
    )


def _copper_iron_sulfate(mixture: AqueousMixture) -> AqueousResult | None:
    """Couple Fe(III)/Fe(II) and dissolved copper to sulfate speciation."""
    volume = mixture.volume_l
    acid = mixture.solutes["H2SO4"] / volume
    # Concentrated sulfuric acid introduces additional oxidants and nonideal behavior.
    if acid > 0.1:
        return None
    ferric_total = 2 * mixture.solutes.get("Fe2(SO4)3", 0) / volume
    ferrous_total = mixture.solutes.get("FeSO4", 0) / volume
    sulfate_total = acid + 1.5 * ferric_total + ferrous_total
    copper_total = mixture.solids["Cu"] / volume
    maximum = min(ferric_total / 2, copper_total)
    data = _IRON_SULFATE
    redox_k = 10 ** (2 * (_DATA["ferric_to_ferrous_potential_v"] - _potential("Cu")) / _NERNST)

    # Each term names a species, its charge and the number of sulfate units it holds.
    dissolved_species = (
        ("H^+(aq)", 1, 0), ("OH^-(aq)", -1, 0), ("SO4^2-(aq)", -2, 1), ("HSO4^-(aq)", -1, 1),
        ("Fe^3+(aq)", 3, 0), ("FeSO4^+(aq)", 1, 1), ("FeHSO4^2+(aq)", 2, 1),
        ("Fe(SO4)2^-(aq)", -1, 2), ("FeOH^2+(aq)", 2, 0), ("Fe(OH)2^+(aq)", 1, 0),
        ("Fe^2+(aq)", 2, 0), ("FeSO4(aq)", 0, 1), ("FeHSO4^+(aq)", 1, 1),
        ("Cu^2+(aq)", 2, 0), ("CuSO4(aq)", 0, 1),
    )

    def partition(h: float, sulfate: float) -> tuple[float, tuple[float, ...]]:
        bisulfate = data["bisulfate_association"] * h * sulfate
        ferric_weights = (
            1.0,
            data["ferric_sulfate"] * sulfate,
            data["ferric_bisulfate"] * bisulfate,
            data["ferric_disulfate"] * sulfate ** 2,
            data["ferric_hydrolysis_1"] / h,
            data["ferric_hydrolysis_2"] / h ** 2,
        )
        ferrous_weights = (1.0, data["ferrous_sulfate"] * sulfate, data["ferrous_bisulfate"] * bisulfate)
        copper_weights = (1.0, data["cupric_sulfate"] * sulfate)
        ferric_factor, ferrous_factor, copper_factor = (
            sum(ferric_weights), sum(ferrous_weights), sum(copper_weights))
        extent = 0.0
        if maximum:
            ratio = ferric_factor / (ferrous_factor * sqrt(copper_factor * redox_k))

            def redox_balance(candidate: float) -> float:
                converted = 2 * candidate
                # Rearrangement of a(Fe2+)²·a(Cu2+) / a(Fe3+)² = K.
                return converted + (ferrous_total + converted) * sqrt(candidate) * ratio - ferric_total

            extent = maximum if redox_balance(maximum) <= 0 else _zero(redox_balance, 0, maximum)
        free_ferric = max(0.0, ferric_total - 2 * extent) / ferric_factor
        free_ferrous = (ferrous_total + 2 * extent) / ferrous_factor
        free_copper = extent / copper_factor
        concentrations = (h, _KW / h, sulfate, bisulfate,
                          *(free_ferric * weight for weight in ferric_weights),
                          *(free_ferrous * weight for weight in ferrous_weights),
                          *(free_copper * weight for weight in copper_weights))
        return extent, concentrations

    def for_hydrogen(h: float) -> tuple[float, tuple[float, ...]]:
        def sulfate_balance(sulfate: float) -> float:
            _, values = partition(h, sulfate)
            return sum(definition[2] * value for definition, value in zip(dissolved_species, values)) - sulfate_total

        sulfate = _zero(sulfate_balance, 0, sulfate_total)
        return partition(h, sulfate)

    def charge_balance(h: float) -> float:
        _, values = for_hydrogen(h)
        return sum(definition[1] * value for definition, value in zip(dissolved_species, values))

    hydrogen = _zero(charge_balance, 1e-10, 1)
    extent, concentrations = for_hydrogen(hydrogen)
    if hydrogen < 10 ** -2.5:
        return None
    species = {definition[0]: value * volume for definition, value in zip(dissolved_species, concentrations)}
    if species["Fe^3+(aq)"] / volume > data["ferric_amorphous_hydroxide_dissolution"] * hydrogen ** 3:
        return None
    copper_dissolved = extent * volume
    species["Cu(s)"] = max(0.0, mixture.solids["Cu"] - copper_dissolved)
    occurs = maximum > 0 and extent / maximum >= _TRACE_DEPOSIT_FRACTION
    return AqueousResult(
        model="ideal_copper_iron_sulfate",
        reaction_occurs=occurs,
        net_ionic_equation="Cu(s) + 2Fe^3+(aq) -> Cu^2+(aq) + 2Fe^2+(aq)" if occurs else None,
        species=("Cu^2+(aq)", "Fe^2+(aq)") if occurs else (),
        observables={"pH": -log10(hydrogen), "donor_metal_dissolved_mol": copper_dissolved,
                     "ferric_iron_reduced_mol": 2 * copper_dissolved},
        final_species_mol=species,
        diagnostics={"method": "Fe(III)/Fe(II) 与铜的电极平衡，联立硫酸氢根、电荷平衡和主要离子缔合",
                     "charge_balance_residual_mol_L": sum(definition[1] * value
                                                          for definition, value in zip(dissolved_species,
                                                                                       concentrations))},
    )


def solve_metal(mixture: AqueousMixture, engine: ReactionEngine) -> AqueousResult | None:
    """Evaluate narrowly scoped metal systems without guessing absent chemistry."""
    environment = mixture.environment
    if (environment.get("activity_model", "ideal_molar") != "ideal_molar"
            or environment.get("temperature_C", 25) != 25
            or environment.get("gas_exchange", "none") != "none"
            or environment.get("headspace", "negligible") != "negligible"):
        return None
    if not mixture.solids and len(mixture.solutes) == 2 and "NH3" in mixture.solutes:
        salt = next(name for name in mixture.solutes if name != "NH3")
        return _metal_ammine(mixture, salt) if salt in _SALTS else None
    if len(mixture.solids) != 1:
        return None
    solid = next(iter(mixture.solids))
    if solid in _HALIDE_KSP:
        return _silver_halide(mixture, solid)
    if solid == "Zn(OH)2":
        return _zinc_hydroxide(mixture)
    if (solid == "Cu" and "H2SO4" in mixture.solutes and len(mixture.solutes) > 1
            and not (mixture.solutes.keys() - {"H2SO4", "FeSO4", "Fe2(SO4)3"})):
        return _copper_iron_sulfate(mixture)
    if solid in _IONS and len(mixture.solutes) == 1:
        salt = next(iter(mixture.solutes))
        if salt in _SALTS and _SALTS[salt][0] != solid:
            return _metal_displacement(mixture, solid, salt)
    return None
