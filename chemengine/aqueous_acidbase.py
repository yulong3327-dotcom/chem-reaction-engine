"""25 °C acid–base speciation and stoichiometric proton transfers in water."""

from collections import Counter
from dataclasses import dataclass
from math import fsum, isfinite, ulp

from .aqueous_models import AqueousMixture, AqueousResult


# Standard dilute-solution constants at 25 °C (OpenStax Chemistry 2e, Appendix H).
KW = 1e-14


@dataclass(frozen=True)
class Family:
    forms: tuple[str, ...]
    charge: int  # Charge of the most protonated form.
    kas: tuple[float, ...]

    def fractions(self, h: float) -> tuple[float, ...]:
        weights = [1.0]
        for ka in self.kas:
            weights.append(weights[-1] * ka / h)
        total = fsum(weights)
        return tuple(weight / total for weight in weights)


FAMILIES = {
    "ammonia": Family(("NH4^+", "NH3"), 1, (KW / 1.8e-5,)),
    "acetate": Family(("CH3COOH", "CH3COO^-"), 0, (1.75e-5,)),
    "carbonate": Family(("CO2", "HCO3^-", "CO3^2-"), 0, (4.3e-7, 4.7e-11)),
    "phosphate": Family(("H3PO4", "H2PO4^-", "HPO4^2-", "PO4^3-"), 0,
                        (7.5e-3, 6.2e-8, 4.2e-13)),
    "sulfate": Family(("HSO4^-", "SO4^2-"), -1, (1.0e-2,)),
}

STRONG_ACIDS = {"HCl": "Cl^-", "HBr": "Br^-", "HI": "I^-", "HNO3": "NO3^-"}
STRONG_BASES = {
    "LiOH": ("Li^+", 1), "NaOH": ("Na^+", 1), "KOH": ("K^+", 1),
    "Ca(OH)2": ("Ca^2+", 2),
}
WEAK_FEEDS = {
    # Family, nominal protonation index, counterion, number of counterions.
    "NH3": ("ammonia", 1, None, 0),
    "NH3·H2O": ("ammonia", 1, None, 0),
    "NH4Cl": ("ammonia", 0, "Cl^-", 1),
    "NH4NO3": ("ammonia", 0, "NO3^-", 1),
    "CH3COOH": ("acetate", 0, None, 0),
    "CH3COONa": ("acetate", 1, "Na^+", 1),
    "NaCH3COO": ("acetate", 1, "Na^+", 1),
    "CO2": ("carbonate", 0, None, 0),
    "H2CO3": ("carbonate", 0, None, 0),
    "NaHCO3": ("carbonate", 1, "Na^+", 1),
    "KHCO3": ("carbonate", 1, "K^+", 1),
    "Na2CO3": ("carbonate", 2, "Na^+", 2),
    "K2CO3": ("carbonate", 2, "K^+", 2),
    "H3PO4": ("phosphate", 0, None, 0),
    "NaH2PO4": ("phosphate", 1, "Na^+", 1),
    "Na2HPO4": ("phosphate", 2, "Na^+", 2),
    "Na3PO4": ("phosphate", 3, "Na^+", 3),
    "KH2PO4": ("phosphate", 1, "K^+", 1),
    "K2HPO4": ("phosphate", 2, "K^+", 2),
    "K3PO4": ("phosphate", 3, "K^+", 3),
    "Li2SO4": ("sulfate", 1, "Li^+", 2),
    "Na2SO4": ("sulfate", 1, "Na^+", 2),
    "K2SO4": ("sulfate", 1, "K^+", 2),
    "Rb2SO4": ("sulfate", 1, "Rb^+", 2),
    "Cs2SO4": ("sulfate", 1, "Cs^+", 2),
    "NaHSO4": ("sulfate", 0, "Na^+", 1),
    "KHSO4": ("sulfate", 0, "K^+", 1),
}
SPECTATORS = {
    cat + an: (cation, anion)
    for cat, cation in (("Li", "Li^+"), ("Na", "Na^+"), ("K", "K^+"), ("Rb", "Rb^+"))
    for an, anion in (("Cl", "Cl^-"), ("Br", "Br^-"), ("I", "I^-"), ("NO3", "NO3^-"))
}


def _aq(form: str) -> str:
    return f"{form}(aq)"


def _term(coefficient: int, form: str) -> str:
    return f"{coefficient}{form}" if coefficient > 1 else form


def _proton_transfer(family: Family, start: int, end: int) -> tuple[str, list[str]]:
    before, after = _aq(family.forms[start]), _aq(family.forms[end])
    count = abs(end - start)
    if end > start:
        water_count = count - int(family.forms[start] == "CO2")
        water = f" + {_term(water_count, 'H2O(l)')}" if water_count else ""
        return f"{before} + {_term(count, 'OH^-(aq)')} -> {after}{water}", [after]
    water = " + H2O(l)" if family.forms[end] == "CO2" else ""
    return f"{before} + {_term(count, 'H^+(aq)')} -> {after}{water}", [after]


def _titration_transfer(
    inventory: Counter, equivalents: float, direction: int, aqueous: dict[str, float]
) -> tuple[str | None, list[str], float]:
    """Assign strong titrant to available protonation sites in acid-strength order."""
    cohorts = {(name, index, index): amount for (name, index), amount in inventory.items()}
    consumed = Counter()
    tolerance = equivalents * 1e-12
    while equivalents > tolerance:
        steps = []
        for (name, start, current), amount in cohorts.items():
            family = FAMILIES[name]
            target = current + direction
            if amount <= tolerance or not 0 <= target < len(family.forms):
                continue
            ka = family.kas[min(current, target)]
            strength = ka if direction == 1 else 1 / ka
            steps.append((strength, name, start, current, target))
        if not steps:
            break
        _, name, start, current, target = max(steps)
        source = (name, start, current)
        moved = min(equivalents, cohorts[source])
        cohorts[source] -= moved
        cohorts[name, start, target] = cohorts.get((name, start, target), 0.0) + moved
        consumed[name, start] += moved
        equivalents -= moved
    if not consumed:
        return None, [], 0.0
    name, start = max(consumed, key=consumed.get)
    furthest = max(
        (end for (family_name, initial, end), amount in cohorts.items()
         if family_name == name and initial == start and end != start and amount > tolerance),
        key=lambda end: abs(end - start),
        default=start,
    )
    if start == furthest:
        return None, [], 0.0
    family = FAMILIES[name]
    # A later titration stage can have weak enough driving force that excess
    # titrant mostly remains free. Report that stage only if equilibrium
    # realizes most of the corresponding stoichiometric protonation change.
    while abs(furthest - start) > 1:
        further = [i for i in range(len(family.forms)) if (i - furthest) * direction >= 0]
        predicted = fsum(aqueous[_aq(family.forms[i])] for i in further)
        original = fsum(inventory[name, i] for i in further)
        planned = fsum(amount for (n, _, i), amount in cohorts.items() if n == name and i in further)
        if predicted - original >= (planned - original) / 2:
            break
        furthest -= direction
    equation, products = _proton_transfer(family, start, furthest)
    boundaries = range(min(start, furthest) + 1, max(start, furthest) + 1)
    actual = direction * fsum(_protonation_shift(name, i, inventory, aqueous) for i in boundaries)
    return equation, products, max(0.0, min(consumed[name, start], actual))


def _protonation_shift(name: str, stage: int, inventory: Counter, aqueous: dict[str, float]) -> float:
    """Moles crossing one protonation boundary, positive toward deprotonation."""
    forms = FAMILIES[name].forms
    return fsum(aqueous[_aq(forms[i])] - inventory[name, i] for i in range(stage, len(forms)))


def _weak_transfer(
    inventory: Counter, family_moles: Counter, aqueous: dict[str, float]
) -> tuple[str | None, list[str]]:
    """Infer one dominant proton transfer from analytical feeds and final speciation.

    Positive and negative protonation changes each have to be dominated by
    a single stage. Their extents must be comparable, or transfer to or from
    water may be as important as direct exchange between the weak families.
    """
    donors, acceptors = [], []
    for name, moles in family_moles.items():
        for stage in range(1, len(FAMILIES[name].forms)):
            change = _protonation_shift(name, stage, inventory, aqueous)
            if change > 64 * ulp(moles):
                donors.append((change, name, stage))
            elif change < -64 * ulp(moles):
                acceptors.append((-change, name, stage))
    if not donors or not acceptors:
        return None, []

    donated, donor, give = max(donors)
    accepted, acceptor, take = max(acceptors)
    if (
        donor == acceptor
        or donated < 0.8 * fsum(change for change, _, _ in donors)
        or accepted < 0.8 * fsum(change for change, _, _ in acceptors)
        or min(donated, accepted) < 0.8 * max(donated, accepted)
    ):
        return None, []
    donor_forms = FAMILIES[donor].forms
    acceptor_forms = FAMILIES[acceptor].forms
    lhs = [_aq(donor_forms[give - 1]), _aq(acceptor_forms[take])]
    products = [_aq(donor_forms[give]), _aq(acceptor_forms[take - 1])]
    # The carbonate family uses dissolved CO2 as its fully protonated form.
    if donor_forms[give - 1] == "CO2":
        lhs.append("H2O(l)")
    elif acceptor_forms[take - 1] == "CO2":
        products.append("H2O(l)")
    return " + ".join(lhs) + " -> " + " + ".join(products), products


def _hydrolysis(name: str, index: int, ph: float):
    family = FAMILIES[name]
    form = _aq(family.forms[index])
    if ph < 7 and index < len(family.kas):
        product = _aq(family.forms[index + 1])
        # CO2 denotes the dissolved CO2 plus H2CO3 pool.
        water = "2H2O(l)" if name == "carbonate" and index == 0 else "H2O(l)"
        return f"{form} + {water} -> {product} + H3O^+(aq)", [product, "H3O^+(aq)"]
    if ph > 7 and index > 0:
        product = _aq(family.forms[index - 1])
        if name == "carbonate" and index == 1:
            return f"{form} -> {product} + OH^-(aq)", [product, "OH^-(aq)"]
        return f"{form} + H2O(l) -> {product} + OH^-(aq)", [product, "OH^-(aq)"]
    return None, []


def solve(mixture: AqueousMixture) -> AqueousResult | None:
    """Solve charge balance with analytical acid/base totals and ideal activities."""
    if mixture.solids:
        return None

    spectators = Counter()
    inventory = Counter()
    family_moles = Counter()
    acid_moles = base_moles = 0.0
    for formula, moles in mixture.solutes.items():
        if formula == "H2SO4":
            acid_moles += moles  # First dissociation is treated as complete.
            inventory["sulfate", 0] += moles
            family_moles["sulfate"] += moles
        elif formula in STRONG_ACIDS:
            acid_moles += moles
            spectators[STRONG_ACIDS[formula]] += moles
        elif formula in STRONG_BASES:
            cation, equivalents = STRONG_BASES[formula]
            base_moles += moles * equivalents
            spectators[cation] += moles
        elif formula in WEAK_FEEDS:
            name, index, counterion, count = WEAK_FEEDS[formula]
            inventory[name, index] += moles
            family_moles[name] += moles
            if counterion:
                spectators[counterion] += count * moles
        elif formula in SPECTATORS:
            cation, anion = SPECTATORS[formula]
            spectators[cation] += moles
            spectators[anion] += moles
        else:
            return None
    if not acid_moles and not base_moles and not family_moles:
        return None
    # These feeds can form solids, which need a coupled solid equilibrium.
    if "Ca^2+" in spectators and family_moles.keys() & {"carbonate", "phosphate"}:
        return None
    if "Li^+" in spectators and "phosphate" in family_moles:
        return None
    model = mixture.environment.get("activity_model", "ideal_molar")
    if (
        model != "ideal_molar"
        or mixture.environment.get("gas_exchange", "none") != "none"
        or mixture.environment.get("headspace", "negligible") != "negligible"
    ):
        return AqueousResult(
            model=model, reaction_occurs=None, status="unsupported",
            diagnostics={"reason": "Acid/base speciation requires ideal activities and no gas-phase exchange"},
        )

    volume = mixture.volume_l
    positive = fsum(amount * (2 if ion == "Ca^2+" else 1)
                    for ion, amount in spectators.items() if ion.endswith("+"))
    negative = fsum(amount for ion, amount in spectators.items() if ion.endswith("-"))
    fixed_charge = (positive - negative) / volume

    def charge_balance(h: float) -> float:
        charge = h - KW / h + fixed_charge
        for name, moles in family_moles.items():
            family = FAMILIES[name]
            charge += moles / volume * fsum(
                (family.charge - i) * fraction for i, fraction in enumerate(family.fractions(h))
            )
        return charge

    low, high = -30.0, 30.0  # Bounds in pH rather than concentration.
    low_charge, high_charge = charge_balance(10.0 ** -low), charge_balance(10.0 ** -high)
    if not (isfinite(low_charge) and isfinite(high_charge) and low_charge >= 0 >= high_charge):
        return AqueousResult(
            model=model, reaction_occurs=None, status="failed",
            diagnostics={"reason": "The pH search interval does not bracket electroneutrality"},
        )
    for _ in range(75):
        mid = (low + high) / 2
        if charge_balance(10.0 ** -mid) > 0:
            low = mid
        else:
            high = mid
    ph = (low + high) / 2
    h = 10.0 ** -ph
    oh = KW / h
    residual = charge_balance(h)
    charge_scale = fsum((positive / volume, negative / volume, h, oh,
                         *(3 * moles / volume for moles in family_moles.values())))
    if not isfinite(charge_scale) or not isfinite(residual) or abs(residual) > 1e-12 * charge_scale:
        return AqueousResult(
            model=model, reaction_occurs=None, status="failed",
            diagnostics={"reason": "The pH solution does not satisfy electroneutrality"},
        )
    aqueous = {_aq(ion): amount for ion, amount in spectators.items()}
    aqueous.update({"H^+(aq)": h * volume, "OH^-(aq)": oh * volume})
    for name, moles in family_moles.items():
        family = FAMILIES[name]
        aqueous.update({_aq(form): moles * fraction
                        for form, fraction in zip(family.forms, family.fractions(h))})
    ca = aqueous.get("Ca^2+(aq)", 0.0) / volume
    li = aqueous.get("Li^+(aq)", 0.0) / volume
    carbonate = aqueous.get("CO3^2-(aq)", 0.0) / volume
    sulfate = aqueous.get("SO4^2-(aq)", 0.0) / volume
    for solid, ion_product, ksp in (("Ca(OH)2", ca * oh**2, 5.02e-6),
                                    ("Li2CO3", li**2 * carbonate, 8.2e-4),
                                    ("CaSO4·2H2O", ca * sulfate, 6.1e-5)):
        if ion_product > ksp:
            return AqueousResult(model=model, status="unsupported", reaction_occurs=None,
                                 diagnostics={"reason": f"{solid} 可能析出，需要耦合的酸碱与固相模型"})

    equation, species = None, []
    status, reason = "solved", None
    if acid_moles or base_moles:
        neutralized = min(acid_moles, base_moles)
        excess = base_moles - acid_moles
        titrated = 0.0
        if excess:
            equation, species, titrated = _titration_transfer(
                inventory, abs(excess), 1 if excess > 0 else -1, aqueous,
            )
        if neutralized and neutralized >= titrated:
            equation, species = "H^+(aq) + OH^-(aq) -> H2O(l)", ["H2O(l)"]
    elif len(inventory) == 1:
        (name, index), = inventory
        # Alkali sulfate hydrolysis is tracked as trace speciation in soluble-salt controls.
        if (name, index) != ("sulfate", 1):
            equation, species = _hydrolysis(name, index, ph)
    else:
        equation, species = _weak_transfer(inventory, family_moles, aqueous)
        if equation is None:
            status = "unsupported"
            reason = "Equilibrium speciation does not identify one dominant proton transfer"
    diagnostics = {
        "method": "Analytical acid/base totals and electroneutrality at 25 °C",
        "charge_balance_residual_mol_L": residual,
    }
    if reason:
        diagnostics["reason"] = reason
    return AqueousResult(
        model=model, reaction_occurs=(equation is not None) if status == "solved" else None,
        status=status,
        net_ionic_equation=equation, species=tuple(species), observables={"pH": ph},
        final_species_mol=aqueous, diagnostics=diagnostics,
    )
