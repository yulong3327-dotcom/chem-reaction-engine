# -*- coding: utf-8 -*-
"""引擎演示：打印若干典型反应的预测结果。

运行：python -X utf8 demo.py
"""
from __future__ import annotations

import io
import sys

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8")

from chemengine import ReactionEngine  # noqa: E402

engine = ReactionEngine()

CASES = [
    ("FeCl3", "KI", {}),
    ("BaCl2", "Na2SO4", {}),
    ("AlCl3", "NaOH", {"amounts": {"NaOH": "过量"}}),
    ("CO2", "Ca(OH)2", {}),
    ("Cu", "HNO3", {"concentration": {"HNO3": "浓"}}),
    ("Cu", "HNO3", {"concentration": {"HNO3": "稀"}}),
    ("Al2(SO4)3", "NaHCO3", {}),
    ("NaCl", "KNO3", {}),
    ("Fe", "FeCl3", {}),
    ("Na", "H2O", {}),
    ("Cl2", "NaOH", {"temperature": "加热"}),
    ("Fe", "HNO3", {"concentration": {"HNO3": "浓"}}),
    ("Fe2O3", "CO", {"temperature": "高温"}),
    ("MnCl4", "H2", {}),
    ("KMnO4", "HCl", {"concentration": {"HCl": "浓"}}),
    ("Na2S2O3", "H2SO4", {}),
    ("Na3PO4", "HCl", {"amounts": {"HCl": "少量"}}),
    ("Ca(HCO3)2", "NaOH", {}),
]

for a, b, kw in CASES:
    print("=" * 72)
    cond = "，".join(f"{k}={v}" for k, v in kw.items()) if kw else "默认条件"
    print(f"{a} + {b}　（{cond}）")
    try:
        print(engine.predict(a, b, **kw).pretty())
    except Exception as exc:  # noqa: BLE001
        print(f"预测失败: {type(exc).__name__}: {exc}")
