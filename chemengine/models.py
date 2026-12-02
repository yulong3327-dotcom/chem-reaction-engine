"""核心数据结构定义。

所有推理模块共享的数据模型：Ion / Substance / Condition / Equation /
ReactionBranch / ReactionResult。纯 dataclass 实现，无第三方依赖。
"""
from __future__ import annotations

from dataclasses import dataclass, field

# 元素组成：{"Al": 2, "S": 3, "O": 12}
Composition = dict[str, int]

# 温度条件取值
TEMP_ROOM = "常温"
TEMP_HEAT = "加热"
TEMP_HIGH = "高温"
TEMP_IGNITE = "点燃"

# 介质取值
MEDIUM_AQUEOUS = "水溶液"
MEDIUM_MOLTEN = "熔融"
MEDIUM_DRY = "干燥"

# 用量取值
AMOUNT_EXCESS = "过量"
AMOUNT_LITTLE = "少量"
AMOUNT_EQUAL = "等物质的量"


@dataclass(frozen=True)
class Ion:
    """一个离子：如 SO4^2-。composition 不含电荷，group 用于拼装盐的化学式。"""

    formula: str                 # 规范书写，如 "SO4^2-"、"Fe3+"、"[Al(OH)4]-"
    charge: int                  # 带符号电荷，如 -2、+3
    composition: Composition = field(default_factory=dict)
    group: str = ""              # 成盐时的书写基团，如 "SO4"、"OH"、"[Al(OH)4]"
    polyatomic: bool = False     # 多原子基团成盐计数 >1 时需要加括号
    color: str = ""              # 溶液中离子颜色（可选）

    @property
    def is_cation(self) -> bool:
        return self.charge > 0


@dataclass
class Substance:
    """一种宏观物质（分子或离子化合物）。"""

    formula: str
    composition: Composition
    ions: list[tuple[Ion, int]] = field(default_factory=list)  # [(离子, 每化学式单元个数)]
    category: str = "molecular"  # element/oxide/acid/base/salt/water/weak/molecular

    @property
    def is_ionic(self) -> bool:
        return bool(self.ions)

    @property
    def cation(self) -> Ion | None:
        for ion, _ in self.ions:
            if ion.charge > 0:
                return ion
        return None

    @property
    def anion(self) -> Ion | None:
        for ion, _ in self.ions:
            if ion.charge < 0:
                return ion
        return None


@dataclass
class Condition:
    """反应条件。未指定的键视为"未知"，引擎可据此做歧义分支。"""

    temperature: str = TEMP_ROOM                      # 常温/加热/高温/点燃
    medium: str = MEDIUM_AQUEOUS                      # 水溶液/熔融/干燥
    concentration: dict[str, str] = field(default_factory=dict)  # {"HNO3": "浓"}
    amounts: dict[str, str] = field(default_factory=dict)        # {"NaOH": "过量"}
    ratio: str | None = None          # 摩尔比，如 "2:1"（NaOH:P2O5）

    def amount_of(self, formula: str) -> str | None:
        return self.amounts.get(formula)


@dataclass
class Equation:
    """一条已配平的化学方程式（含对应离子方程式）。"""

    reactants: list[tuple[int, str]]      # [(系数, 化学式)]
    products: list[tuple[int, str]]
    condition_label: str = ""             # 等号上方条件标注，如 "加热"、"Δ"
    text: str = ""                        # "2FeCl3 + 2KI = 2FeCl2 + 2KCl + I2"
    ionic_text: str | None = None         # "2Fe3+ + 2I- = 2Fe2+ + I2"；非水介质为 None
    notes: list[str] = field(default_factory=list)   # 现象/颜色等备注
    tier: str = ""                        # 命中的推理层，便于调试与测试断言
    non_aqueous: bool = False             # 气固相/高温反应（不能作为水溶液链式反应的后续步骤）

    def reactant_dict(self) -> dict[str, int]:
        return {f: c for c, f in self.reactants}

    def product_dict(self) -> dict[str, int]:
        return {f: c for c, f in self.products}


@dataclass
class ReactionBranch:
    """一个推理分支：对应一组确定的条件假设下的（可能多步的）反应序列。"""

    assumed: dict[str, str] = field(default_factory=dict)  # 该分支补全的条件假设
    steps: list[Equation] = field(default_factory=list)    # 按发生顺序的分步方程式
    overall: Equation | None = None                        # 多步时的总方程式
    description: str = ""
    reacts: bool = True                                    # False 表示该分支明确不反应（如钝化）
    spectators: list[str] = field(default_factory=list)
    unresolved: list[str] = field(default_factory=list)
    confirmed_no_reaction: bool = False

    @property
    def final_equation(self) -> Equation | None:
        """总方程式；单步反应即该步本身。"""
        if self.overall is not None:
            return self.overall
        return self.steps[-1] if self.steps else None


@dataclass
class ReactionResult:
    """引擎最终输出。"""

    can_react: bool
    reason: str = ""                       # can_react=False 时的原因说明
    branches: list[ReactionBranch] = field(default_factory=list)
    ambiguous: bool = False                # True 表示因条件缺失而给出了多个分支
    status: str = ""

    def __post_init__(self) -> None:
        if not self.status:
            self.status = "predicted" if self.can_react else "unsupported"

    def pretty(self) -> str:
        labels = {
            "no_reaction": "不反应", "unsupported": "当前规则无法完成预测",
            "insufficient_conditions": "条件不足", "partial": "已确认局部反应",
        }
        label = labels.get(self.status)
        lines: list[str] = [f"{label}：{self.reason}"] if label else []
        if not self.can_react and self.status != "partial":
            return "\n".join(lines)
        for i, br in enumerate(self.branches, 1):
            head = f"分支{i}"
            if br.assumed:
                head += "（假设 " + "，".join(f"{k}{v}" for k, v in br.assumed.items()) + "）"
            if br.description:
                head += f"：{br.description}"
            lines.append(head)
            if not br.reacts:
                lines.append("  不反应")
                continue
            for j, eq in enumerate(br.steps, 1):
                lines.append(f"  步骤{j}: {eq.text}")
                if eq.ionic_text:
                    lines.append(f"         离子方程式: {eq.ionic_text}")
                for n in eq.notes:
                    lines.append(f"         备注: {n}")
            if br.overall is not None:
                lines.append(f"  总方程式: {br.overall.text}")
                if br.overall.ionic_text:
                    lines.append(f"  总离子方程式: {br.overall.ionic_text}")
        return "\n".join(lines)
