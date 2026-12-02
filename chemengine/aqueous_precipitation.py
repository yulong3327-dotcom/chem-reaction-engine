"""Single-mineral aqueous precipitation at 25 °C."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass
from math import exp, log10, sqrt

from .aqueous_models import AqueousMixture, AqueousResult


@dataclass(frozen=True)
class _Mineral:
    product: str
    cation: str
    anion: str
    cation_count: int
    anion_count: int
    ksp: float
    waters: int = 0

    @property
    def equation(self) -> str:
        def term(coefficient, species):
            return f"{coefficient if coefficient != 1 else ''}{species}(aq)"

        ions = f"{term(self.cation_count, self.cation)} + {term(self.anion_count, self.anion)}"
        water = f" + {self.waters}H2O(l)" if self.waters else ""
        return f"{ions}{water} → {self.product}(s)"


# Concentration-based constants at 25 °C from LibreTexts E3 and OpenStax
# Chemistry 2e appendix J (gypsum). This model sets water activity to one.
_MINERALS = (
    _Mineral("AgCl", "Ag^+", "Cl^-", 1, 1, 1.77e-10),
    _Mineral("AgBr", "Ag^+", "Br^-", 1, 1, 5.35e-13),
    _Mineral("AgI", "Ag^+", "I^-", 1, 1, 8.52e-17),
    _Mineral("SrSO4", "Sr^2+", "SO4^2-", 1, 1, 3.44e-7),
    _Mineral("BaSO4", "Ba^2+", "SO4^2-", 1, 1, 1.08e-10),
    _Mineral("CaCO3", "Ca^2+", "CO3^2-", 1, 1, 3.36e-9),
    _Mineral("SrCO3", "Sr^2+", "CO3^2-", 1, 1, 5.60e-10),
    _Mineral("CaF2", "Ca^2+", "F^-", 1, 2, 3.45e-11),
    _Mineral("MgF2", "Mg^2+", "F^-", 1, 2, 5.16e-11),
    _Mineral("Mg(OH)2", "Mg^2+", "OH^-", 1, 2, 5.61e-12),
    _Mineral("Ca(OH)2", "Ca^2+", "OH^-", 1, 2, 5.02e-6),
    _Mineral("Ca(IO3)2", "Ca^2+", "IO3^-", 1, 2, 6.47e-6),
    _Mineral("Sr(IO3)2", "Sr^2+", "IO3^-", 1, 2, 1.14e-7),
    _Mineral("Li3PO4", "Li^+", "PO4^3-", 3, 1, 2.37e-11),
    _Mineral("CaSO4·2H2O", "Ca^2+", "SO4^2-", 1, 1, 6.10e-5, 2),
)

# Explicit feed list: only salts taken as fully dissociated in these models.
_DISSOCIATION = {
    "AgNO3": ("Ag^+", 1, "NO3^-", 1),
    "BaCl2": ("Ba^2+", 1, "Cl^-", 2),
    "Ba(NO3)2": ("Ba^2+", 1, "NO3^-", 2),
    "CaCl2": ("Ca^2+", 1, "Cl^-", 2),
    "Ca(NO3)2": ("Ca^2+", 1, "NO3^-", 2),
    "Ca(OH)2": ("Ca^2+", 1, "OH^-", 2),
    "MgCl2": ("Mg^2+", 1, "Cl^-", 2),
    "Mg(NO3)2": ("Mg^2+", 1, "NO3^-", 2),
    "SrCl2": ("Sr^2+", 1, "Cl^-", 2),
    "Sr(NO3)2": ("Sr^2+", 1, "NO3^-", 2),
    "LiNO3": ("Li^+", 1, "NO3^-", 1),
    "LiCl": ("Li^+", 1, "Cl^-", 1),
    "NaNO3": ("Na^+", 1, "NO3^-", 1),
    "NaCl": ("Na^+", 1, "Cl^-", 1),
    "NaBr": ("Na^+", 1, "Br^-", 1),
    "NaI": ("Na^+", 1, "I^-", 1),
    "NaF": ("Na^+", 1, "F^-", 1),
    "Na2SO4": ("Na^+", 2, "SO4^2-", 1),
    "Na2CO3": ("Na^+", 2, "CO3^2-", 1),
    "NaOH": ("Na^+", 1, "OH^-", 1),
    "NaIO3": ("Na^+", 1, "IO3^-", 1),
    "Na3PO4": ("Na^+", 3, "PO4^3-", 1),
    "KNO3": ("K^+", 1, "NO3^-", 1),
    "KCl": ("K^+", 1, "Cl^-", 1),
    "KBr": ("K^+", 1, "Br^-", 1),
    "KI": ("K^+", 1, "I^-", 1),
    "KF": ("K^+", 1, "F^-", 1),
    "K2SO4": ("K^+", 2, "SO4^2-", 1),
    "K2CO3": ("K^+", 2, "CO3^2-", 1),
    "KOH": ("K^+", 1, "OH^-", 1),
    "KIO3": ("K^+", 1, "IO3^-", 1),
    "K3PO4": ("K^+", 3, "PO4^3-", 1),
}

# USGS PHREEQC 3.7.3 phreeqc.dat: metal gamma (ion size Å, linear term),
# log formation constant of neutral MSO4(aq), and mineral log K expression.
_SULFATES = {
    "Ca^2+": (5.0, 0.165, 2.25, (93.7, 0.00599, -4000.0, -35.019, 0.0, 0.0)),
    "Sr^2+": (5.26, 0.121, 2.29, (-7.14, 0.00611, 75.0, 0.0, 0.0, -1.79e-5)),
    "Ba^2+": (4.0, 0.153, 2.7, (-282.43, -0.08972, 5822.0, 113.08, 0.0, 0.0)),
}
_PHREEQC_SOURCE = "https://github.com/usgs-coupled/phreeqc3/blob/v3.7.3/database/phreeqc.dat"
_WATER_KG_PER_MOL = 0.01801528


@dataclass(frozen=True)
class Precipitation:
    """Computed amount in mol and initial saturation, Q/Ksp."""

    phase: _Mineral
    amount_mol: float
    q_over_ksp: float
    activity_model: str
    aqueous_mol: dict[str, float]


class UnsupportedPrecipitation(ValueError):
    """A precipitation candidate lies outside the single-phase model."""


def _ideal_saturation(phase, cation, anion):
    return cation**phase.cation_count * anion**phase.anion_count / phase.ksp


def _gamma(root_ionic_strength, charge, size, linear_term):
    ionic_strength = root_ionic_strength**2
    return 10.0 ** (
        -0.5085 * charge**2 * root_ionic_strength / (1.0 + 0.3281 * size * root_ionic_strength)
        + linear_term * ionic_strength
    )


def _sulfate_speciation(metal, sulfate, sodium, chloride, parameters):
    """Find free ions and ion pairs by alternating mass balance and ionic strength."""
    size, linear_term, log_beta, _ = parameters
    ionic_strength = (4.0 * (metal + sulfate) + sodium + chloride) / 2.0
    for _ in range(40):
        root_strength = sqrt(ionic_strength)
        gamma_metal = _gamma(root_strength, 2, size, linear_term)
        gamma_sulfate = _gamma(root_strength, 2, 5.0, -0.04)
        gamma_sodium = _gamma(root_strength, 1, 4.08, 0.082)
        gamma_na_pair = _gamma(root_strength, 1, 5.4, 0.0)
        beta_metal = 10.0**log_beta * gamma_metal * gamma_sulfate / 10.0**(0.1 * ionic_strength)
        beta_sodium = 10.0**0.7 * gamma_sodium * gamma_sulfate / gamma_na_pair
        lower, upper = 0.0, sulfate
        for _ in range(44):
            free_sulfate = (lower + upper) / 2.0
            free_metal = metal / (1.0 + beta_metal * free_sulfate)
            free_sodium = sodium / (1.0 + beta_sodium * free_sulfate)
            used_sulfate = free_sulfate * (1.0 + beta_metal * free_metal + beta_sodium * free_sodium)
            if used_sulfate > sulfate:
                upper = free_sulfate
            else:
                lower = free_sulfate
        new_strength = (4.0 * (free_metal + free_sulfate) + sodium + chloride) / 2.0
        if abs(new_strength - ionic_strength) <= 1e-10 * ionic_strength:
            # Concentrations here are mol/kg water (mixed volume approximates kg).
            neutral_pair = metal - free_metal
            water_activity = exp(-_WATER_KG_PER_MOL * (
                free_metal + free_sulfate + neutral_pair + sodium + chloride
            ))
            ion_product = gamma_metal * free_metal * gamma_sulfate * free_sulfate
            return ion_product, water_activity, {
                "metal": free_metal,
                "sulfate": free_sulfate,
                "sodium": free_sodium,
                "chloride": chloride,
                "metal_sulfate": neutral_pair,
                "sodium_sulfate": sodium - free_sodium,
            }
        ionic_strength = new_strength
    raise ArithmeticError("硫酸盐溶液的物种平衡未收敛")


def _nonideal_sulfate(phase, cation, anion, ions):
    parameters = _SULFATES.get(phase.cation)
    if phase.anion != "SO4^2-" or parameters is None:
        raise UnsupportedPrecipitation("此活度模型仅支持钙、锶、钡的硫酸盐")
    if set(ions) - {phase.cation, phase.anion, "Na^+", "Cl^-"}:
        raise UnsupportedPrecipitation("硫酸盐活度模型仅允许钠离子和氯离子作为旁观离子")
    sodium = ions.get("Na^+", 0.0)
    chloride = ions.get("Cl^-", 0.0)
    if (4.0 * (cation + anion) + sodium + chloride) / 2.0 > 0.75:
        raise UnsupportedPrecipitation("混合液离子强度超出硫酸盐活度模型范围")
    temperature = 298.15
    a1, a2, a3, a4, a5, a6 = parameters[3]
    ksp = 10.0 ** (
        a1 + a2 * temperature + a3 / temperature + a4 * log10(temperature)
        + a5 / temperature**2 + a6 * temperature**2
    )
    sulfate_pairs = {
        "metal": phase.cation,
        "sulfate": phase.anion,
        "sodium": "Na^+",
        "chloride": "Cl^-",
        "metal_sulfate": f"{phase.cation.removesuffix('^2+')}SO4",
        "sodium_sulfate": "NaSO4^-",
    }

    def state(amount):
        water_fraction = 1.0 - phase.waters * _WATER_KG_PER_MOL * amount
        product, water_activity, speciation = _sulfate_speciation(
            (cation - amount) / water_fraction,
            (anion - amount) / water_fraction,
            sodium / water_fraction,
            chloride / water_fraction,
            parameters,
        )
        return product * water_activity**phase.waters / ksp, {
            sulfate_pairs[name]: value * water_fraction for name, value in speciation.items()
        }

    return state


def equilibrate(
    molarity: Mapping[str, float], volume_l: float, activity_model: str = "ideal_molar"
) -> Precipitation | None:
    """Solve one supported mineral from formula-unit concentrations after mixing."""
    ions = Counter()
    unknown = set()
    for formula, concentration in molarity.items():
        dissociated = _DISSOCIATION.get(formula)
        if dissociated is None:
            unknown.add(formula)
            continue
        cation, cation_count, anion, anion_count = dissociated
        ions[cation] += cation_count * concentration
        ions[anion] += anion_count * concentration

    phases = [phase for phase in _MINERALS if ions[phase.cation] > 0.0 and ions[phase.anion] > 0.0]
    if not phases:
        return None
    if unknown:
        raise UnsupportedPrecipitation(f"单一沉淀模型未覆盖这些共存溶质：{', '.join(sorted(unknown))}")
    if len(phases) > 1:
        raise UnsupportedPrecipitation("存在多个潜在固相，单一沉淀模型无法计算竞争平衡")
    phase = phases[0]
    spectators = {"Li^+", "Na^+", "K^+", "Cl^-", "Br^-", "I^-", "NO3^-"}
    if phase.anion == "CO3^2-":
        spectators.remove("Li^+")
    if set(ions) - spectators - {phase.cation, phase.anion}:
        raise UnsupportedPrecipitation("共存离子可能改变固相或溶液物种平衡")
    if any(concentration > 1.0 for concentration in ions.values()):
        raise UnsupportedPrecipitation("混合液离子浓度超出支持范围")
    cation = ions[phase.cation]
    anion = ions[phase.anion]
    maximum = min(cation / phase.cation_count, anion / phase.anion_count)

    if activity_model == "ideal_molar":
        def state(amount):
            free_cation = cation - phase.cation_count * amount
            free_anion = anion - phase.anion_count * amount
            return _ideal_saturation(phase, free_cation, free_anion), {
                **ions, phase.cation: free_cation, phase.anion: free_anion,
            }
    elif activity_model == "phreeqc_dat_3.7.3":
        state = _nonideal_sulfate(phase, cation, anion, ions)
    else:
        raise UnsupportedPrecipitation(f"沉淀模型不支持活度模型 {activity_model}")

    q_over_ksp, final_dissolved = state(0.0)
    amount_per_l = 0.0
    if q_over_ksp > 1.0:
        lower, upper = 0.0, maximum
        for _ in range(52):
            midpoint = (lower + upper) / 2.0
            if state(midpoint)[0] > 1.0:
                lower = midpoint
            else:
                upper = midpoint
        amount_per_l = (lower + upper) / 2.0
        _, final_dissolved = state(amount_per_l)
    aqueous_mol = {
        f"{species}(aq)": concentration * volume_l
        for species, concentration in final_dissolved.items()
        if concentration > 0.0
    }
    return Precipitation(phase, amount_per_l * volume_l, q_over_ksp, activity_model, aqueous_mol)


def solve_precipitation(mixture: AqueousMixture, engine=None) -> AqueousResult | None:
    """Solve a supported single-mineral system in a mixture without added solids."""
    if mixture.solids:
        return None
    if "Ca(OH)2" in mixture.solutes and mixture.solutes.keys() & {"HCl", "HBr", "HI", "HNO3"}:
        # Strong-acid neutralization changes the hydroxide inventory before saturation can be tested.
        return None

    activity_model = mixture.environment.get("activity_model", "ideal_molar")
    molarity = {formula: moles / mixture.volume_l for formula, moles in mixture.solutes.items()}
    try:
        outcome = equilibrate(molarity, mixture.volume_l, activity_model)
    except UnsupportedPrecipitation as exc:
        return AqueousResult(
            model="precipitation",
            reaction_occurs=None,
            status="unsupported",
            diagnostics={"reason": str(exc)},
            volume_l=mixture.volume_l,
        )
    if outcome is None:
        return None

    occurred = outcome.amount_mol > 0.0
    mineral = f"{outcome.phase.product}(s)"
    final_species = dict(outcome.aqueous_mol)
    if occurred:
        final_species[mineral] = outcome.amount_mol
    diagnostics = {
        "activity_model": outcome.activity_model,
        "initial_q_over_ksp": outcome.q_over_ksp,
        "mineral": mineral,
    }
    observables = {"precipitate_amount_mol": outcome.amount_mol}
    if outcome.phase.anion == "OH^-" and outcome.activity_model == "ideal_molar":
        excess_oh = final_species.get("OH^-(aq)", 0.0) / mixture.volume_l
        hydroxide = (excess_oh + sqrt(excess_oh**2 + 4e-14)) / 2
        final_species["OH^-(aq)"] = hydroxide * mixture.volume_l
        final_species["H^+(aq)"] = 1e-14 / hydroxide * mixture.volume_l
        observables["pH"] = 14 + log10(hydroxide)
    if outcome.activity_model == "phreeqc_dat_3.7.3":
        diagnostics["method"] = "扩展 Debye–Hückel 活度，计入金属离子与硫酸根及钠离子与硫酸根的离子对"
        diagnostics["parameters_source"] = _PHREEQC_SOURCE
    if outcome.phase.waters:
        diagnostics["water_consumed_mol"] = outcome.phase.waters * outcome.amount_mol
    return AqueousResult(
        model="precipitation",
        reaction_occurs=occurred,
        net_ionic_equation=outcome.phase.equation if occurred else None,
        species=(mineral,) if occurred else (),
        observables=observables,
        final_species_mol=final_species,
        diagnostics=diagnostics,
        volume_l=mixture.volume_l,
    )
