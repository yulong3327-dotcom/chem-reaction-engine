# -*- coding: utf-8 -*-
"""化学反应用预测引擎 · 本地网页界面。

零第三方依赖，只用 Python 标准库。启动后浏览器会自动打开。

    python webapp/server.py

接口：
    POST /api/predict      {"a","b","temperature","medium","concentration","amounts","ratio"}
    POST /api/decompose    {"formula","temperature"}
    GET  /api/examples     常用示例
"""
from __future__ import annotations

import json
import sys
import threading
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from chemengine import ReactionEngine  # noqa: E402
from chemengine.models import Equation, ReactionResult  # noqa: E402

PORT = 8765
STATIC = Path(__file__).resolve().parent / "static"

engine = ReactionEngine()

EXAMPLES = [
    {"label": "FeCl₃ + KI", "a": "FeCl3", "b": "KI", "tag": "氧化还原优先"},
    {"label": "BaCl₂ + Na₂SO₄", "a": "BaCl2", "b": "Na2SO4", "tag": "沉淀"},
    {"label": "AlCl₃ + 过量 NaOH", "a": "AlCl3", "b": "NaOH", "tag": "两性",
     "amounts": {"NaOH": "过量"}},
    {"label": "CO₂ + 少量 Ca(OH)₂", "a": "CO2", "b": "Ca(OH)2", "tag": "过量分支",
     "amounts": {"CO2": "少量"}},
    {"label": "Cu + 浓 HNO₃", "a": "Cu", "b": "HNO3", "tag": "浓度分支",
     "concentration": {"HNO3": "浓"}},
    {"label": "Cu + 稀 HNO₃", "a": "Cu", "b": "HNO3", "tag": "浓度分支",
     "concentration": {"HNO3": "稀"}},
    {"label": "Al₂(SO₄)₃ + NaHCO₃", "a": "Al2(SO4)3", "b": "NaHCO3", "tag": "双水解"},
    {"label": "NaCl + KNO₃", "a": "NaCl", "b": "KNO3", "tag": "不反应"},
    {"label": "Fe + FeCl₃", "a": "Fe", "b": "FeCl3", "tag": "归中"},
    {"label": "Cl₂ + NaOH（加热）", "a": "Cl2", "b": "NaOH", "tag": "温度分支",
     "temperature": "加热"},
    {"label": "Fe₂O₃ + CO（高温）", "a": "Fe2O3", "b": "CO", "tag": "冶炼",
     "temperature": "高温"},
    {"label": "KMnO₄ + 浓 HCl", "a": "KMnO4", "b": "HCl", "tag": "一物多用",
     "concentration": {"HCl": "浓"}},
]

DECOMPOSE_EXAMPLES = [
    {"label": "KMnO₄ 加热", "formula": "KMnO4", "temperature": "加热"},
    {"label": "CaCO₃ 高温", "formula": "CaCO3", "temperature": "高温"},
    {"label": "NaHCO₃ 加热", "formula": "NaHCO3", "temperature": "加热"},
    {"label": "H₂O 电解", "formula": "H2O", "condition": "通电"},
    {"label": "CuSO₄·5H₂O 加热", "formula": "CuSO4·5H2O", "temperature": "加热"},
]


# ---------------------------------------------------------------- 序列化
def _eq(eq: Equation) -> dict:
    return {
        "text": eq.text,
        "ionic": eq.ionic_text,
        "notes": eq.notes,
        "tier": eq.tier,
        "label": eq.condition_label,
    }


def _result(r: ReactionResult) -> dict:
    branches = []
    for br in r.branches:
        branches.append({
            "reacts": br.reacts,
            "assumed": br.assumed,
            "description": br.description,
            "steps": [_eq(e) for e in br.steps],
            "overall": _eq(br.overall) if br.overall else None,
        })
    return {
        "can_react": r.can_react,
        "reason": r.reason,
        "ambiguous": r.ambiguous,
        "branches": branches,
    }


# ---------------------------------------------------------------- HTTP
class Handler(BaseHTTPRequestHandler):
    server_version = "ChemEngine/1.0"

    def log_message(self, fmt, *args):  # 静音访问日志
        pass

    def _json(self, obj, status: int = 200) -> None:
        body = json.dumps(obj, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _file(self, path: Path, ctype: str) -> None:
        data = path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self) -> None:  # noqa: N802
        if self.path in ("/", "/index.html"):
            self._file(STATIC / "index.html", "text/html; charset=utf-8")
        elif self.path == "/api/examples":
            self._json({"reactions": EXAMPLES, "decompose": DECOMPOSE_EXAMPLES})
        else:
            self.send_error(404)

    def do_POST(self) -> None:  # noqa: N802
        try:
            length = int(self.headers.get("Content-Length", 0))
            payload = json.loads(self.rfile.read(length).decode("utf-8") or "{}")
        except Exception:
            self._json({"error": "请求格式错误"}, 400)
            return

        try:
            if self.path == "/api/predict":
                result = self._predict(payload)
            elif self.path == "/api/decompose":
                result = self._decompose(payload)
            else:
                self.send_error(404)
                return
        except Exception as exc:  # noqa: BLE001
            self._json({"error": f"{type(exc).__name__}: {exc}"}, 200)
            return
        self._json(result)

    # ------------------------------------------------------------ 业务
    @staticmethod
    def _predict(p: dict) -> dict:
        a = (p.get("a") or "").strip()
        b = (p.get("b") or "").strip()
        if not a or not b:
            return {"error": "请填写两种反应物"}
        concentration = {}
        for sub, val in (p.get("concentration") or {}).items():
            sub = (sub or "").strip()
            if sub and val in ("浓", "稀"):
                concentration[sub] = val
        amounts = {}
        for sub, val in (p.get("amounts") or {}).items():
            sub = (sub or "").strip()
            if sub and val in ("过量", "少量"):
                amounts[sub] = val
        r = engine.predict(
            a, b,
            temperature=(p.get("temperature") or "").strip() or None,
            medium=(p.get("medium") or "").strip() or None,
            concentration=concentration or None,
            amounts=amounts or None,
            ratio=(p.get("ratio") or "").strip() or None,
        )
        out = _result(r)
        out["query"] = {"a": a, "b": b}
        return out

    @staticmethod
    def _decompose(p: dict) -> dict:
        formula = (p.get("formula") or "").strip()
        if not formula:
            return {"error": "请填写物质"}
        r = engine.predict_decomposition(
            formula,
            (p.get("temperature") or "").strip() or None,
            (p.get("condition") or "").strip() or None)
        out = _result(r)
        out["query"] = {"formula": formula}
        return out


def main() -> None:
    server = ThreadingHTTPServer(("127.0.0.1", PORT), Handler)
    url = f"http://127.0.0.1:{PORT}/"
    print("=" * 56)
    print("  化学反应用预测引擎 · 网页界面已启动")
    print(f"  请在浏览器打开： {url}")
    print("  关闭此窗口即停止服务")
    print("=" * 56)
    threading.Timer(0.8, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\n已停止。")


if __name__ == "__main__":
    main()
