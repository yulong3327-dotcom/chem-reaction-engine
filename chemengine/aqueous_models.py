"""Inputs and results for a batch of aqueous laboratory reactions."""

from __future__ import annotations

from collections import Counter
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field
from math import isfinite
from types import MappingProxyType
from typing import Literal

from .parser import parse_formula
from .version import __version__


def _number(value, field_name: str) -> float:
    if type(value) not in (int, float):
        raise ValueError(f"{field_name} 必须是数字")
    try:
        value = float(value)
    except OverflowError as exc:
        raise ValueError(f"{field_name} 超出数值范围") from exc
    if not isfinite(value) or value < 0:
        raise ValueError(f"{field_name} 必须是有限非负数")
    return value


def _formula(value, phase: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError("请提供投料化学式")
    formula = value.strip().removesuffix(f"({phase})")
    if phase == "aq" and (formula in ("NH3·H2O", "NH3.H2O", "NH3H2O", "NH4OH")):
        formula = "NH3"
    parse_formula(formula)
    return formula


@dataclass(frozen=True)
class AqueousMixture:
    """Analytical solute and initial solid totals in mol, water volume in L."""

    solutes: Mapping[str, float]
    solids: Mapping[str, float]
    volume_l: float
    environment: Mapping[str, object] = field(default_factory=dict)

    def __post_init__(self) -> None:
        volume = _number(self.volume_l, "volume_l")
        if volume == 0:
            raise ValueError("混合液体总体积必须大于零")
        object.__setattr__(self, "volume_l", volume)
        for field_name, phase in (("solutes", "aq"), ("solids", "s")):
            amounts = getattr(self, field_name)
            if not isinstance(amounts, Mapping):
                raise ValueError(f"{field_name} 应为物质的量映射")
            normalized: Counter = Counter()
            for species, value in amounts.items():
                formula, amount = _formula(species, phase), _number(value, field_name)
                if amount:
                    normalized[formula] += amount
            if any(not isfinite(n / volume) for n in normalized.values()):
                raise ValueError(f"{field_name} 超出数值范围")
            object.__setattr__(self, field_name, MappingProxyType(dict(normalized)))
        if not isinstance(self.environment, Mapping):
            raise ValueError("environment 应为对象")
        object.__setattr__(self, "environment", MappingProxyType(dict(self.environment)))

    @classmethod
    def from_payload(cls, payload: Mapping) -> AqueousMixture:
        if not isinstance(payload, Mapping):
            raise ValueError("请求应为 JSON 对象")
        solutions = payload.get("solutions", [])
        solids = payload.get("solids", [])
        environment = payload.get("environment", {})
        if not isinstance(solutions, list) or not isinstance(solids, list):
            raise ValueError("solutions 和 solids 应为数组")
        if not isinstance(environment, Mapping):
            raise ValueError("environment 应为对象")
        solute_moles: Counter = Counter()
        solid_moles: Counter = Counter()
        volume_l = 0.0
        for bottle in solutions:
            if not isinstance(bottle, Mapping) or not isinstance(bottle.get("solutes"), list):
                raise ValueError("每瓶溶液应包含 volume_mL 和 solutes")
            volume = _number(bottle.get("volume_mL"), "volume_mL") / 1000
            volume_l += volume
            for solute in bottle["solutes"]:
                if not isinstance(solute, Mapping):
                    raise ValueError("溶质应为对象")
                formula = _formula(solute.get("formula"), "aq")
                concentration = _number(solute.get("concentration_mol_L"), "concentration_mol_L")
                moles = volume * concentration
                if moles:
                    solute_moles[formula] += moles
        for solid in solids:
            if not isinstance(solid, Mapping):
                raise ValueError("固体投料应为对象")
            species = _formula(solid.get("species"), "s")
            amount = _number(solid.get("amount_mmol"), "amount_mmol") / 1000
            if amount:
                solid_moles[species] += amount
        return cls(dict(solute_moles), dict(solid_moles), volume_l, dict(environment))


@dataclass(frozen=True)
class AqueousResult:
    """Concentrations can be derived from the final mole amounts and water volume."""

    model: str
    reaction_occurs: bool | None
    status: Literal["solved", "unsupported", "failed"] = "solved"
    net_ionic_equation: str | None = None
    species: tuple[str, ...] = ()
    observables: dict[str, float] = field(default_factory=dict)
    final_species_mol: dict[str, float] = field(default_factory=dict)
    diagnostics: dict = field(default_factory=dict)
    volume_l: float | None = None

    def to_dict(self) -> dict:
        return {"engine_version": __version__, **asdict(self)}
