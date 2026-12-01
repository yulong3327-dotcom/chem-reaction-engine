"""自动配平引擎。

基于元素守恒 + 电荷守恒构造线性方程组，求其零空间（纯 Python 高斯消元，
使用 fractions.Fraction 做精确有理数运算），再化为最简正整数系数。

支持：
- 普通分子方程式配平（balance）
- 离子方程式配平（物种可携带电荷）
- H2O/H+/OH- 自由项：当体系缺水时允许水以负系数出现并自动移到另一侧
"""
from __future__ import annotations

from fractions import Fraction
from math import gcd

from .parser import parse_formula
from .models import Composition


class BalanceError(ValueError):
    pass


def _species_vector(formula: str, charge: int, elements: list[str]) -> list[Fraction]:
    comp = parse_formula(formula)
    vec = [Fraction(comp.get(el, 0)) for el in elements]
    vec.append(Fraction(charge))  # 电荷守恒行
    return vec


def _nullspace_1d(matrix: list[list[Fraction]], n: int) -> list[Fraction] | None:
    """对 m x n 矩阵做高斯消元，若零空间恰为一维则返回一个基向量，否则 None。"""
    m = [row[:] for row in matrix]
    rows, cols = len(m), n
    pivot_cols: list[int] = []
    r = 0
    for c in range(cols):
        # 找主元
        pivot = next((i for i in range(r, rows) if m[i][c] != 0), None)
        if pivot is None:
            continue
        m[r], m[pivot] = m[pivot], m[r]
        pv = m[r][c]
        m[r] = [x / pv for x in m[r]]
        for i in range(rows):
            if i != r and m[i][c] != 0:
                factor = m[i][c]
                m[i] = [a - factor * b for a, b in zip(m[i], m[r])]
        pivot_cols.append(c)
        r += 1
        if r == rows:
            break
    free_cols = [c for c in range(cols) if c not in pivot_cols]
    if len(free_cols) != 1:
        return None
    fc = free_cols[0]
    sol = [Fraction(0)] * cols
    sol[fc] = Fraction(1)
    for row_idx, pc in enumerate(pivot_cols):
        sol[pc] = -m[row_idx][fc]
    return sol


def _to_min_integers(sol: list[Fraction]) -> list[int]:
    denominators = [f.denominator for f in sol]
    lcm = 1
    for d in denominators:
        lcm = lcm * d // gcd(lcm, d)
    ints = [int(f * lcm) for f in sol]
    g = 0
    for v in ints:
        g = gcd(g, abs(v))
    if g > 1:
        ints = [v // g for v in ints]
    if any(v < 0 for v in ints) and all(v <= 0 for v in ints):
        ints = [-v for v in ints]
    return ints


def balance(
    reactants: list[str],
    products: list[str],
    charges: dict[str, int] | None = None,
    allow_water: bool = True,
    constraints: list[dict[str, int]] | None = None,
) -> tuple[list[tuple[int, str]], list[tuple[int, str]]]:
    """配平。返回 ([(系数, 反应物)], [(系数, 产物)])。

    charges: 物种 -> 电荷（离子方程式用）；缺省为 0。
    allow_water: 若直接配平无解且两侧都不含 H2O，则引入 H2O 作自由项，
                 其系数符号决定它在哪一侧（处理"水溶液提供水"的反应）。
    constraints: 额外守恒行 {物种: 每单位计数}（反应物、产物同号书写，
                 内部自动对产物取负）。仅在纯元素守恒解不唯一时启用，
                 用于多反应物氧化还原：旁观离子守恒、还原剂核心原子全部进入其氧化产物。
    """
    charges = charges or {}
    species = list(dict.fromkeys(reactants + products))
    if len(species) != len(reactants) + len(products):
        raise BalanceError("反应物与产物存在重复物种")

    for extra in ([], constraints or []) if constraints else ([],):
        result = _try_balance(reactants, products, charges, extra)
        if result is not None:
            return result

        if allow_water and "H2O" not in reactants and "H2O" not in products:
            # 先尝试加入产物侧，再尝试反应物侧
            for side in ("products", "reactants"):
                r2 = list(reactants) + (["H2O"] if side == "reactants" else [])
                p2 = list(products) + (["H2O"] if side == "products" else [])
                result = _try_balance(r2, p2, charges, extra)
                if result is not None:
                    return result
    raise BalanceError(
        f"无法配平: {' + '.join(reactants)} -> {' + '.join(products)}"
    )


def _try_balance(
    reactants: list[str],
    products: list[str],
    charges: dict[str, int],
    extra: list[dict[str, int]] | None = None,
) -> tuple[list[tuple[int, str]], list[tuple[int, str]]] | None:
    species = reactants + products
    extra = extra or []
    elements: list[str] = []
    for sp in species:
        for el in parse_formula(sp):
            if el not in elements:
                elements.append(el)
    # 矩阵：每行一个守恒量（各元素 + 电荷），每列一个物种；产物取负号
    n = len(species)
    rows = len(elements) + 1
    matrix: list[list[Fraction]] = [[Fraction(0)] * n for _ in range(rows + len(extra))]
    for j, sp in enumerate(species):
        vec = _species_vector(sp, charges.get(sp, 0), elements)
        vec += [Fraction(row.get(sp, 0)) for row in extra]
        sign = 1 if j < len(reactants) else -1
        for i in range(rows + len(extra)):
            matrix[i][j] = vec[i] * sign
    sol = _nullspace_1d(matrix, n)
    if sol is None:
        return None
    coeffs = _to_min_integers(sol)
    # 候选物种集合可能大于实际参与者：剔除零系数物种后重试
    # （如 Fe3+ 氧化 SO2 时，FeSO4 与 FeCl2/H2SO4/HCl 需由守恒关系挑选）
    zero_idx = [j for j, c in enumerate(coeffs) if c == 0]
    # 只允许剔除候选产物；给定的反应物系数为 0 说明方案不成立
    # （否则 H2O2 + NaClO 会被配成 2NaClO = 2NaCl + O2，凭空丢掉反应物）
    if any(j < len(reactants) for j in zero_idx):
        return None
    if zero_idx and len(zero_idx) < len(species):
        r2 = [s for j, s in enumerate(species[:len(reactants)]) if j not in zero_idx]
        p2 = [s for j, s in enumerate(species[len(reactants):], len(reactants))
              if j not in zero_idx]
        if r2 and p2:
            return _try_balance(r2, p2, charges, extra)
    if any(c == 0 for c in coeffs):
        return None  # 存在系数为 0 的物种，说明该物种不参与，方案不成立
    if any(c < 0 for c in coeffs):
        return None
    out_r = [(coeffs[j], species[j]) for j in range(len(reactants))]
    out_p = [(coeffs[j], species[j]) for j in range(len(reactants), n)]
    return out_r, out_p


def format_equation(
    reactants: list[tuple[int, str]],
    products: list[tuple[int, str]],
    condition_label: str = "",
    arrow: str = "=",
    markers: dict[str, str] | None = None,
) -> str:
    """生成 "2FeCl3 + 2KI = 2FeCl2 + 2KCl + I2" 形式文本。

    markers: 物种 -> 后缀标记，如 {"BaSO4": "↓", "CO2": "↑"}。
    """
    markers = markers or {}

    def side(terms: list[tuple[int, str]], mark: bool) -> str:
        parts = []
        for c, f in terms:
            coef = "" if c == 1 else str(c)
            suffix = markers.get(f, "") if mark else ""
            parts.append(f"{coef}{f}{suffix}")
        return " + ".join(parts)

    eq = arrow if not condition_label else f"={condition_label}="
    return f"{side(reactants, False)} {eq} {side(products, True)}"
