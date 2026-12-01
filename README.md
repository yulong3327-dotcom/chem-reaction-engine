# 中国高中无机化学反应预测规则引擎

纯代码实现、**运行时不依赖任何 LLM** 的确定性反应预测引擎（Python 3.10+，零第三方依赖——配平器为纯 Python 有理数高斯消元，无需 sympy/numpy）。

## 快速开始

```python
from chemengine import ReactionEngine

engine = ReactionEngine()

r = engine.predict("AlCl3", "NaOH", amounts={"NaOH": "过量"})
print(r.pretty())
# 步骤1: AlCl3 + 3NaOH = Al(OH)3↓ + 3NaCl
# 步骤2: NaOH + Al(OH)3 = Na[Al(OH)4]
# 总方程式: AlCl3 + 4NaOH = 3NaCl + Na[Al(OH)4]
# 总离子方程式: Al3+ + 4OH- = [Al(OH)4]-

# 也支持内联写法
r = engine.predict("Cu", "浓HNO3")
r = engine.predict("Cl2", "NaOH", temperature="加热")

# 单反应物分解
r = engine.predict_decomposition("KMnO4", "加热")   # 2KMnO4 =Δ= K2MnO4 + MnO2 + O2↑

# 三种及以上反应物（介质酸参与的氧化还原、侯氏制碱等）
r = engine.predict_many(["H2S", "KMnO4", "H2SO4"])
# 5H2S + 2KMnO4 + 3H2SO4 = 5S↓ + 2MnSO4 + K2SO4 + 8H2O

# 活泼金属（K/Ca/Na/Ba）投入盐溶液：先与水反应，再由生成的碱与溶质反应
r = engine.predict("Na", "CuSO4")
# 步骤1: 2Na + 2H2O = 2NaOH + H2↑
# 步骤2: 2NaOH + CuSO4 = Cu(OH)2↓ + Na2SO4
```

运行演示：`python demo.py`；运行测试：`pytest tests/` 或零依赖兜底 `python tests/test_classic_cases.py`。

## 目录结构

```
chemengine/
├── __init__.py          # 公共 API
├── models.py            # 数据结构：Ion / Substance / Condition / Equation /
│                        #   ReactionBranch / ReactionResult（dataclass）
├── parser.py            # ① 化学式递归下降解析器（支持 ()/[] 嵌套、结晶水）、
│                        #   离子自动拆分（组成+电荷守恒匹配，非硬编码字典）、条件解析
├── knowledge.py         # ② 知识库加载器（只建索引，不含化学事实）
├── data/
│   └── knowledge.json   # ② 全部化学规律数据：离子表、溶解性表（含沉淀颜色）、
│                        #   氧化性/还原性 rank 表、金属活动性、完全双水解对、
│                        #   酸性氧化物规则、两性氢氧化物、特例与条件敏感反应表
├── engine.py            # ③ 多级推理管线 Tier 0-4（含链式迭代）
└── balancer.py          # ④ 线性代数配平器（Fraction 精确高斯消元求零空间）
tests/
├── test_classic_cases.py     # 8 组经典用例 + 附加覆盖（21 个测试）
├── test_coverage_extended.py # 扩展覆盖：燃烧/高温/氧化物/酸式盐/制气（21 个测试）
├── test_full_dataset.py      # 标准测试集 A 全量遍历（341 例，当前 340 通过）
├── test_junior_datasets.py   # 初中 J-A / J-B / C 遍历（185 例，全部通过）
└── test_multi_reactant.py    # 活泼金属先与水反应 + 多反应物 B001–B013
demo.py                  # 13 个用例的演示输出
```

## 推理优先级（engine.py）

| Tier | 职责 | 典型用例 |
|------|------|---------|
| 0 | 特例表拦截 + 干燥态不反应 + 钝化 | Cu+浓/稀HNO₃、Cl₂+NaOH 温度分叉、Na+H₂O、Al+NaOH、燃烧/高温气固相（Fe+O₂、CO+Fe₂O₃、N₂+H₂）、Na₂O₂、MnO₂/KMnO₄ 制氯气、Fe₃O₄+HCl、Fe+浓HNO₃钝化 |
| 1 | 氧化还原（rank 表 + 强氧化剂变价递升） | FeCl₃+KI 不走复分解、Fe+Cl₂→FeCl₃ 而 Fe+HCl→FeCl₂、Fe+FeCl₃ 归中、Cu+AgNO₃ |
| 2 | 完全双水解 → 酸性/碱性/两性氧化物 → 酸式盐+碱 → 难溶物+强酸 → 复分解 | Al₂(SO₄)₃+NaHCO₃、CO₂+Ca(OH)₂、Na₂O/CaO+H₂O、Fe₂O₃/CuO+酸、Al₂O₃/SiO₂+NaOH、NaHCO₃+NaOH、FeS/CaCO₃+HCl（CuS 不溶于稀酸） |
| 3 | 两性氢氧化物溶于强酸/强碱 | Al(OH)₃+NaOH |
| 4 | 链式迭代：过量方 + 上一轮产物回喂，直到不再反应 | AlCl₃+过量NaOH 两步、CO₂过量成 Ca(HCO₃)₂、Ca(HCO₃)₂+过量NaOH |

歧义处理：浓/稀未指定时按特例表枚举分支；用量未指定时引擎自动探测"某方过量是否改变结局"，是则输出少量/过量双分支（`ReactionResult.ambiguous = True`）。不满足任何规律时返回 `can_react = False` 和原因。

## 配平器（balancer.py）

对物种集合按"每元素一行 + 电荷一行、每物种一列（产物取负）"构造矩阵，用 `fractions.Fraction` 精确高斯消元求一维零空间，再取最小公倍数化为最简正整数。若直接无解且两侧无水，自动尝试把 H₂O 加入某一侧（处理 Al+NaOH+H₂O 这类"溶剂参与"反应）。多步反应的总方程式由分步方程按中间产物对消合成。

## 扩展方式

新增反应规律**只改 `data/knowledge.json`**：

- 新离子 → `ions`（组成由 group 自动解析）
- 新沉淀/溶解性 → `solubility_rules` + `precipitate_colors`
- 新氧化还原电对 → `redox_couples`（给 rank 即可，`requires` 声明介质依赖，`ox_active: false` 表示该氧化型不实际作氧化剂）
- 新双水解对 → `double_hydrolysis`
- 新条件敏感反应 → `special_reactions`（支持温度/浓度匹配、`no_reaction` 钝化条目、`condition_label` 等号标注）
- 铝酸盐写法切换 → `config.aluminate_mode`: `"Al(OH)4"`（新教材，默认）或 `"AlO2"`（旧教材）

## 网页界面（交给老师实测）

教师可以直接打开 [在线试用页](https://yulong3327-dotcom.github.io/chem-reaction-engine/)。预测在浏览器中运行，打开网页后即可输入化学式和反应条件。

双击 `启动界面.bat`，或在项目根目录运行：

```bash
python webapp/server.py
```

浏览器会自动打开 <http://127.0.0.1:8765>。界面支持：

- 输入两种物质与条件（温度、介质、浓度、用量、计量比），给出化学方程式、离子方程式与现象备注
- 条件不足时给出多个分支并提示补全
- 「单一物质分解」页签处理加热/催化/光照等分解反应
- 一键示例、最近查询历史、方程式复制
