"""知识库加载器。

所有化学规律均存放在 data/knowledge.json 中；本模块只负责加载与建索引，
不包含任何具体化学事实 —— 新增规律只需改 JSON，无需动推理代码。
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .models import Ion

_DATA_FILE = Path(__file__).parent / "data" / "knowledge.json"


def _salt_formula(cat: Ion | None, an: Ion | None) -> str | None:
    """与 ReactionEngine._compose_salt 相同的书写规则（Ksp 表按此键查找）。"""
    from math import gcd
    if cat is None or an is None:
        return None
    g = gcd(cat.charge, -an.charge)
    n_cat, n_an = -an.charge // g, cat.charge // g

    def part(ion: Ion, n: int) -> str:
        if n == 1:
            return ion.group
        return f"({ion.group}){n}" if ion.polyatomic else f"{ion.group}{n}"
    return part(cat, n_cat) + part(an, n_an)


@dataclass
class RedoxCouple:
    """一个氧化还原电对：ox 为氧化型粒子，red 为还原型粒子。

    rank 越小氧化型的氧化性越强（还原型的还原性越弱）。
    粒子可为离子（Fe3+）或分子（SO2、H2S、O2）。
    """

    ox: str
    red: str
    rank: float
    requires: str | None = None       # 该氧化剂起作用需要的共存粒子（如 MnO4- 需 H+）
    ox_active: bool = True            # 氧化型是否真实充当氧化剂（SO4^2- 等标 False）
    acid_only: bool = False           # ox=H+ 时要求来自非氧化性稀酸
    red_byproducts: list[str] = field(default_factory=list)  # 还原型被氧化时额外释放的粒子
    conc: dict | None = None          # 浓度门控 {"substance","value","default"}
    red_active: bool = True           # 还原型是否真实充当还原剂（H2O 等标 False）
    deep_oxidation: dict[str, str] = field(default_factory=dict)  # 低价态 -> 一步到位的高价态
    red_in: list[str] = field(default_factory=list)  # 仅对这些还原剂显效（O2 对 H2S）
    ox_in: list[str] = field(default_factory=list)   # 还原型仅能被这些氧化剂氧化（S 只被 HNO3/Cl2 等强氧化剂氧化）


@dataclass
class SpecialReaction:
    """特例/条件敏感反应条目。"""

    id: str
    reactants: list[str]
    products: Any = None              # list[str] 或 {铝酸盐模式: list[str]}
    temperature: list[str] | None = None
    concentration: dict[str, str] = field(default_factory=dict)
    ambient_water: bool = False       # reactants 中的 H2O 由水溶液环境提供
    explicit_water: bool = False      # 只有显式给出 H2O 时才匹配（双反应物输入不默认补水）
    condition_label: str = ""
    notes: list[str] = field(default_factory=list)
    no_reaction: bool = False
    no_ionic: bool = False            # 该反应按惯例不书写离子方程式（如浓硫酸）
    non_aqueous: bool = False         # 气固相/高温反应：不写离子方程式、不标 ↑↓
    coeffs: dict | None = None        # 显式化学计量（配平不唯一时使用）
    amounts: dict[str, str] = field(default_factory=dict)  # 用量门控 {"O2": "少量"}
    ratio: str | None = None          # 计量比门控，如 "2:1"
    reason: str = ""
    precipitates: list[str] = field(default_factory=list)  # 强制标 ↓ 的析出物（如侯氏制碱 NaHCO3）
    medium: str | None = None         # 介质门控：水溶液/熔融/干燥；None 表示任意介质


class KnowledgeBase:
    """只读知识库。"""

    def __init__(self, data: dict[str, Any] | None = None) -> None:
        if data is None:
            data = json.loads(_DATA_FILE.read_text(encoding="utf-8"))
        self._raw = data
        self.config: dict[str, Any] = data.get("config", {})

        # --- 离子表（composition 由 group 化学式在加载时解析，避免数据冗余）
        from .parser import parse_formula  # 延迟导入避免环
        self.ions: dict[str, Ion] = {}
        for item in data["ions"]:
            comp = parse_formula(item["group"])
            self.ions[item["formula"]] = Ion(
                formula=item["formula"],
                charge=item["charge"],
                composition=comp,
                group=item["group"],
                polyatomic=item.get("polyatomic", False),
                color=item.get("color", ""),
            )

        self.molecular_substances: dict[str, str] = data["molecular_substances"]
        self.strong_acids: set[str] = set(data["strong_acids"])
        self.strong_bases: set[str] = set(data["strong_bases"])
        self.nonoxidizing_acids: set[str] = set(data["nonoxidizing_acids"])
        self.oxidizing_acids: set[str] = set(data.get("oxidizing_acids", []))
        self.gases: set[str] = set(data["gases"])
        self.weak_electrolytes: set[str] = set(data["weak_electrolytes"])
        self.strong_acid_anions: set[str] = set(data["strong_acid_anions"])
        self.anion_to_acid: dict[str, str] = data["anion_to_acid"]
        self.unstable_products: dict[str, dict[str, Any]] = data["unstable_products"]
        self.solubility_rules: dict[str, dict[str, Any]] = data["solubility_rules"]
        self.precipitate_colors: dict[str, str] = data["precipitate_colors"]
        self.metal_activity: list[str] = data["metal_activity"]
        self.active_metals_water_first: set[str] = set(data["active_metals_water_first"])

        self.redox_couples: list[RedoxCouple] = [
            RedoxCouple(
                ox=c["ox"], red=c["red"], rank=c["rank"],
                requires=c.get("requires"), ox_active=c.get("ox_active", True),
                acid_only=c.get("acid_only", False),
                red_byproducts=c.get("red_byproducts", []),
                conc=c.get("conc"),
                red_active=c.get("red_active", True),
                red_in=list(c.get("red_in") or []),
                ox_in=list(c.get("ox_in") or []),
                deep_oxidation=c.get("deep_oxidation", {}),
            )
            for c in data["redox_couples"]
        ]
        self._couple_by_ox: dict[str, list[RedoxCouple]] = {}
        self._couple_by_red: dict[str, list[RedoxCouple]] = {}
        for c in self.redox_couples:
            self._couple_by_ox.setdefault(c.ox, []).append(c)
            self._couple_by_red.setdefault(c.red, []).append(c)

        self.double_hydrolysis: dict[tuple[str, str], list[str]] = {
            (e["cation"], e["anion"]): e["products"] for e in data["double_hydrolysis"]
        }
        self.acidic_oxides: dict[str, dict[str, str]] = data["acidic_oxides"]
        self.basic_oxides: dict[str, dict[str, str]] = data.get("basic_oxides", {})
        self.basic_carbonates: dict[str, dict[str, int]] = data.get("basic_carbonates", {})
        self.amphoteric_oxides: dict[str, dict[str, str]] = data.get("amphoteric_oxides", {})
        self.amphoteric_metals: dict[str, str] = data.get("amphoteric_metals", {})
        self.reducible_oxides: dict[str, str] = data.get("reducible_oxides", {})
        self.reducing_agents: dict[str, str] = data.get("reducing_agents", {})
        self.acid_anion_to_normal: dict[str, str] = data.get("acid_anion_to_normal", {})
        self.proton_steps: dict[str, str] = data.get("proton_steps", {})
        self.acid_insoluble_salts: set[str] = set(data.get("acid_insoluble_salts", []))
        self.amphoteric_hydroxides: dict[str, dict[str, Any]] = data["amphoteric_hydroxides"]
        # 迭代 1：弱酸强弱比较、氧化还原优先于沉淀的离子对
        self.anion_pka: dict[str, float] = data.get("anion_pka", {})
        self.weak_acid_donors: dict[str, dict[str, Any]] = data.get("weak_acid_donors", {})
        self.anion_first_salts: set[str] = set(data.get("anion_first_salts", []))
        self.redox_beats_precipitation: list[list[str]] = data.get(
            "redox_beats_precipitation", [])
        # 迭代 2：沉淀转化（Ksp）、离子型二元化合物水解
        self.ksp: dict[str, float] = data.get("ksp", {})
        self.binary_hydrolysis: dict[str, dict[str, Any]] = data.get(
            "binary_hydrolysis", {})
        # 迭代 3：氧化性酸通用规律、单质化合、分解规律
        self.metal_common_ion: dict[str, str] = data.get("metal_common_ion", {})
        self.passivating_metals: set[str] = set(data.get("passivating_metals", []))
        self.ammonium_reducing_metals: set[str] = set(data.get("ammonium_reducing_metals", []))
        self.element_combination: dict[str, Any] = data.get("element_combination", {})
        self.nitrate_decomposition: dict[str, list[str]] = data.get("nitrate_decomposition", {})
        self.acid_only_reductants: set[str] = set(data.get("acid_only_reductants", []))
        # 全表通行的溶解度规律：强碱金属阳离子/NH4+ 的盐、硝酸盐与含氧强酸盐一律可溶。
        # 放在这里而不是散落在每条 solubility rule 的 exceptions 中，
        # 否则新增一个阳离子（Rb+、Cs+）就会在 8 条规则里同时漏配，被判成难溶。
        self.always_soluble_cations: set[str] = set(
            data.get("always_soluble_cations", ["Na+", "K+", "Rb+", "Cs+", "NH4+"]))
        self.always_soluble_exempt_anions: set[str] = set(
            data.get("always_soluble_exempt_anions", []))
        # "能否共存"里把氧化还原算作冲突的氧化剂强度门槛：只承认强氧化剂，
        # 否则 Sn4+、Ag+ 这类弱氧化剂会与常见还原性阴离子被误判为不能共存
        self.coexistence_redox_rank_max: float = float(
            data.get("coexistence_redox_rank_max", 4.0))

        self.decomposition_reactions: list[dict[str, Any]] = data.get(
            "decomposition_reactions", [])

        self.special_reactions: list[SpecialReaction] = [
            SpecialReaction(
                id=e["id"],
                reactants=e["reactants"],
                products=e.get("products"),
                temperature=e.get("temperature"),
                concentration=e.get("concentration", {}),
                ambient_water=e.get("ambient_water", False),
                explicit_water=e.get("explicit_water", False),
                condition_label=e.get("condition_label", ""),
                notes=e.get("notes", []),
                no_reaction=e.get("no_reaction", False),
                no_ionic=e.get("no_ionic", False),
                non_aqueous=e.get("non_aqueous", False),
                coeffs=e.get("coeffs"),
                amounts=e.get("amounts", {}),
                ratio=e.get("ratio"),
                reason=e.get("reason", ""),
                precipitates=e.get("precipitates", []),
                medium=e.get("medium"),
            )
            for e in data["special_reactions"]
        ]
        # 单质 + 单质的化合（Na + H2、Fe + S、P + O2 …）都是干态/气相反应：
        # 统一标记 non_aqueous，避免在水溶液链式推理中被当作后续步骤（Na 与水生成的 H2 再生成 NaH）
        for s in self.special_reactions:
            if s.non_aqueous or s.no_reaction or "H2O" in s.reactants:
                continue
            if s.id in ("cl2-i2",):        # 需要水参与（5Cl2 + I2 + 6H2O）
                continue
            if all(len(parse_formula(r)) == 1 for r in s.reactants):
                s.non_aqueous = True
            # 只在点燃/高温下发生的反应（燃烧、高温还原）同样是非水体系
            elif s.temperature and set(s.temperature) <= {"点燃", "高温"}:
                s.non_aqueous = True

    def nitrate_band(self, metal: str) -> str | None:
        """硝酸盐分解档位：nitrite / oxide / metal。"""
        for band, metals in self.nitrate_decomposition.items():
            if metal in metals:
                return band
        return None

    def metal_oxide(self, cation: Ion) -> str | None:
        """阳离子对应的氧化物化学式（Cu2+ -> CuO、Fe3+ -> Fe2O3、Ag+ -> Ag2O）。"""
        if cation.charge <= 0 or cation.formula in ("H+", "NH4+"):
            return None
        g = cation.group
        n = cation.charge
        if n % 2 == 0:
            k = n // 2
            return f"{g}O{k if k > 1 else ''}"
        return f"{g}2O{n if n > 1 else ''}"

    def element_default_charge(self, element: str) -> int | None:
        """金属单质化合时的常见价态（取 metal_common_ion 的电荷）。"""
        ion = self.metal_common_ion.get(element)
        if ion is None or ion not in self.ions:
            return None
        return self.ions[ion].charge

    def ksp_key(self, cation: str, anion: str) -> float | None:
        """返回难溶盐的摩尔溶解度 s（越小越难溶）；未收录返回 None。

        不同组成类型（AgCl 与 Ag2CO3）不能直接比 Ksp，需换算为
        s = (Ksp / (m^m · n^n))^(1/(m+n))。
        """
        from math import gcd
        cat, an = self.ions.get(cation), self.ions.get(anion)
        salt = _salt_formula(cat, an)
        if salt is None or salt not in self.ksp:
            return None
        g = gcd(cat.charge, -an.charge)
        m, n = -an.charge // g, cat.charge // g
        return (self.ksp[salt] / (m ** m * n ** n)) ** (1.0 / (m + n))

    # ------------------------------------------------------------------
    def couples_by_ox(self, particle: str) -> list[RedoxCouple]:
        """以 particle 为氧化型的全部电对（同一氧化型可有多条浓度分支）。"""
        return self._couple_by_ox.get(particle, [])

    def couples_by_red(self, particle: str) -> list[RedoxCouple]:
        return self._couple_by_red.get(particle, [])

    def couple_by_ox(self, particle: str) -> RedoxCouple | None:
        lst = self._couple_by_ox.get(particle)
        return min(lst, key=lambda c: c.rank) if lst else None

    def couple_by_red(self, particle: str) -> RedoxCouple | None:
        lst = self._couple_by_red.get(particle)
        return min(lst, key=lambda c: c.rank) if lst else None

    def solubility(self, cation: str, anion: str) -> str:
        """返回 soluble / slightly / insoluble。

        单一事实源：所有"能否溶于水/能否以离子存在"的判断都必须经由此方法。
        两条全表通行的溶解度规律在加载表之上统一施加，避免逐条规则表各写一份例外：
          - 强碱金属阳离子（K+、Na+、Rb+、Cs+）与 NH4+ 的盐一律可溶；
          - 硝酸盐、氯酸盐、高氯酸盐、高锰酸盐一律可溶。
        """
        rule = self.solubility_rules.get(anion)
        if rule is None:
            return "soluble"
        if cation in self.always_soluble_cations and anion not in self.always_soluble_exempt_anions:
            return "soluble"
        return rule.get("exceptions", {}).get(cation, rule["default"])

    def coexistence_issue(self, cation: str, anion: str) -> str | None:
        """阳离子与阴离子能否在同一份水溶液中大量共存。

        返回 None 表示可以共存；否则返回不可共存的原因：
          "hydrolysis"  完全双水解（Al3+/CO3^2- 等）
          "redox"       相互氧化还原（Fe3+/I- 等）
        与溶解度无关（CuS 是可共存的一对：Cu2+ 与 S2- 因溶解度太低而不共存，
        那属于溶解度问题，由 solubility() 回答）。
        """
        if (cation, anion) in self.double_hydrolysis:
            return "hydrolysis"
        if self._redox_pair(cation, anion) or self._redox_pair(anion, cation):
            return "redox"
        return None

    def _redox_pair(self, ox: str, red: str) -> bool:
        """ox 在中性水溶液中能直接氧化 red。

        与引擎氧化还原推理同一口径：需要额外介质（requires H+）或浓度门控的电对不算，
        生成难溶物的组合按"沉淀优先"处理（除非登记在 redox_beats_precipitation）。"""
        for oc in self.couples_by_ox(ox):
            if not oc.ox_active or oc.requires or oc.acid_only:
                continue
            if oc.rank > self.coexistence_redox_rank_max:
                continue      # 弱氧化剂与还原性阴离子可以共存（SnSO3、AgHSO3）
            for rc in self.couples_by_red(red):
                if not rc.red_active or rc.requires or oc.rank >= rc.rank:
                    continue
                if oc.red_in and rc.red not in oc.red_in:
                    continue
                if rc.ox_in and oc.ox not in rc.ox_in:
                    continue
                if rc.red in ((oc.conc or {}).get("when_red") or []):
                    continue
                if [oc.ox, rc.red] in self.redox_beats_precipitation:
                    return True
                if self.solubility(ox, red) == "insoluble" or self.solubility(red, ox) == "insoluble":
                    continue
                return True
        return False

    def ion(self, formula: str) -> Ion:
        return self.ions[formula]

    @property
    def aluminate_mode(self) -> str:
        """"Al(OH)4"（新教材）或 "AlO2"（旧教材）。"""
        return self.config.get("aluminate_mode", "Al(OH)4")

    def aluminate_ion(self) -> Ion:
        key = "[Al(OH)4]-" if self.aluminate_mode == "Al(OH)4" else "AlO2-"
        return self.ions[key]
