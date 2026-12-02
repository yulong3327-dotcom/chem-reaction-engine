# 中国高中无机化学反应引擎 V1.2

纯代码实现、**运行时不依赖任何 LLM** 的确定性反应预测引擎（Python 3.10+，零第三方依赖——配平器为纯 Python 有理数高斯消元，无需 sympy/numpy）。

[在线试用 V1.2](https://yulong3327-dotcom.github.io/chem-reaction-engine/) · [网页输入说明](#网页界面)

V1.2 修复了酸式盐逐步质子化异常，补齐碱式碳酸盐与酸反应、醋酸体系和可溶锰酸盐的净离子式拆分，并区分氨与氯化氢的干燥和水溶液反应。用同一评分口径重测 724 条可解析的 NB 无机规则，严格通过 **595 条（82.2%）**，放宽后通过 **651 条（89.9%）**，两种口径均较 V1.1 多通过 8 条。6,050 次候选预测中无异常，所有返回的方程式均通过原子和电荷守恒检查。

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

## 实验室水溶液仿真

`ReactionEngine.simulate_aqueous()` 接收多瓶溶液和固体投料，计算混合后的液相与固相。实验室可通过本地 `POST /api/simulate_aqueous` 或浏览器 Python 运行时的 `simulate_aqueous` 路由传入同一结构。`predict` 和 `predict_many` 用于按化学式与定性条件预测方程式。

```python
from chemengine import ReactionEngine

engine = ReactionEngine()
batch = {
    "solutions": [
        {"volume_mL": 50, "solutes": [{"formula": "AgNO3", "concentration_mol_L": 4e-5}]},
        {"volume_mL": 50, "solutes": [{"formula": "NaCl", "concentration_mol_L": 4e-5}]},
        {"volume_mL": 100, "solutes": []},  # 额外加入纯水
    ],
    "solids": [],  # 单项示例 {"species": "Zn(OH)2(s)", "amount_mmol": 0.04}
    "environment": {"temperature_C": 25, "activity_model": "ideal_molar"},
}
result = engine.simulate_aqueous(batch)
print(result.reaction_occurs, result.observables["precipitate_amount_mol"])  # False, 0.0
```

接口返回 `engine_version`、`status`、`reaction_occurs`、`net_ionic_equation` 和 `observables`。`final_species_mol` 按物种与物相给出终态物质的量，`volume_l` 为液体体积。计算适用的数值包括 pH、沉淀量、溶解量和金属析出量。对于缺少模型的组合，`status` 为 `unsupported`，`reaction_occurs` 为 `null`。求解未达到数值要求时，状态为 `failed`。在需要保留痕量变化的场景中可直接读取数值，`reaction_occurs` 表示达到对应模型的显著转化标准。

V1.2 的定量范围为 25 °C、体积可加、无气体交换且顶空可忽略的水溶液。现有模型覆盖常见酸碱及缓冲体系（含醋酸和醋酸钠）、单一沉淀物相、部分银和锌的溶解配位、金属氨络合及选定的金属氧化还原体系。硫酸钙、硫酸锶、硫酸钡可选用基于 PHREEQC 数据的活度近似。涉及竞争固相的任意混合物、开放气体交换和反应速度需要相应模型。对仅有加料和稀释的封闭实验，可把当前累计投料重新提交以计算新终态。取液、过滤等会改变体系库存的操作需要在下次求解前按操作更新投料总量。

## 目录结构

```text
├── chemengine/          # 引擎源码、知识库和仿真数据
├── webapp/              # 网页界面、本地服务和静态站点构建脚本
├── tests/               # 自动化测试
├── 启动界面.bat
└── demo.py
```

本地工作区的 `评估/` 保存 NB 复测、留出集和水溶液仿真报告，`研究/` 保存参考资料，`dist/` 保存本地发行包。

引擎和测试的主要模块如下。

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

## 网页界面

在线版在浏览器中运行，电脑和手机均可使用。打开 [V1.2 在线试用页](https://yulong3327-dotcom.github.io/chem-reaction-engine/)。

- **输入一种或多种物质。** 物质清单默认有两格，空格在预测时自动跳过。输入或选取 `H2SO4` 时，输入框会实时显示 H₂SO₄。点「＋ 添加反应物」增添输入格，或点「×」移除。也可在「批量输入化学式」中用逗号、加号或换行分隔后一次添加。
- **用化学快捷键盘输入。** 展开物质清单下方的「化学快捷键盘」，用「上一格」「下一格」切换，状态条会显示当前格和带上下标的化学式，例如 `CuSO4·5H2O` 会预览为 CuSO₄·5H₂O。连续点 `Ca`、`OH`、`2` 会自动写成 `Ca(OH)2`。点「＋ 加反应物 / 下一格」或按 `+` 可跳到右侧第一个空着的输入格。光标在最后一格且已有内容时，该操作会新增一格。中文括号和间隔号会自动转换，按 `Enter` 可直接预测。
- **从试剂库或快捷整词添加。** 可用试剂名、别名或化学式搜索，例如「双氧水」或 `H2O2`。连续点选会依次填入第一个空格，填满后自动新增。要替换某格，先点一下该格，再点选一个试剂或快捷词，替换只生效一次。
- **按已填物质的顺序填写物质的量比。** 双物质可在各自输入格的选项中设「少量」或「过量」，也可在「反应条件」中填 `1:1` 等比例。三种及以上可填 `2:5:3` 等比例，页面据预测方程式判断限量反应物。修改已填物质后需要重新填写比例。
- **查看反应条件。** 条件未指定时，定性预测会检索已收录的适用条件，并在方程式等号上标出高温、熔融或通电等条件。只确认部分步骤时，页面显示尚未确定去向的给料。Python 调用可传 `infer_conditions=False`，按给定条件评估。
- **电解氯化镁。** 输入 `MgCl2`，在「反应条件」中选择「熔融」和「通电 / 电解」。水溶液电解按单独的浓溶液和惰性电极条件预测。

| 场景 | 网页操作 | 结果可见 |
| --- | --- | --- |
| 单物质分解 | 填 `KMnO4`，第二格留空，在「反应条件」中把温度设为「加热」后预测 | K₂MnO₄、MnO₂、O₂ |
| 双物质反应 | 软键盘点 `Ca` → `OH` → `2` →「＋ 加反应物 / 下一格」→ `C` → `O` → `2` 后预测 | 生成 CaCO₃ 沉淀的分支 |
| 三物质氧化还原 | 依次从试剂库或快捷词添加 `KMnO4`、`H2O2`、`H2SO4`，第三格自动出现，可用 `2:5:3` 后预测 | MnSO₄、K₂SO₄、O₂、H₂O |

本地版可双击 `启动界面.bat`，也可在项目根目录运行以下命令。

```bash
python webapp/server.py
```

浏览器会自动打开 <http://127.0.0.1:8765>。页面展示预测产物、配平方程式和适用的净离子方程式，条件不足时会列出可能的分支。本地网页预测接口是 `POST /api/predict_products`，定量水溶液仿真见上文的独立接口。
