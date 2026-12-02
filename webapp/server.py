# -*- coding: utf-8 -*-
"""化学反应用预测引擎 · 本地网页界面。

零第三方依赖，只用 Python 标准库。启动后浏览器会自动打开。

    python webapp/server.py

接口：
    POST /api/predict_products {"materials","mode","temperature","medium","condition","ratio","environment"}
    POST /api/predict      {"a","b","extra","temperature","medium","concentration","amounts","ratio"}
    POST /api/decompose    {"formula","temperature"}
    POST /api/simulate_aqueous {"solutions","solids","environment"}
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

from chemengine import __version__  # noqa: E402
from webapp.api import decompose, examples, predict, predict_products, simulate_aqueous  # noqa: E402

PORT = 8765
STATIC = Path(__file__).resolve().parent / "static"

# ---------------------------------------------------------------- HTTP
class Handler(BaseHTTPRequestHandler):
    server_version = f"ChemEngine/{__version__}"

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
        elif self.path == "/app.js":
            self._file(STATIC / "app.js", "application/javascript; charset=utf-8")
        elif self.path == "/app.css":
            self._file(STATIC / "app.css", "text/css; charset=utf-8")
        elif self.path == "/reagents.json":
            self._file(STATIC / "reagents.json", "application/json; charset=utf-8")
        elif self.path == "/api/examples":
            self._json(examples())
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
            elif self.path == "/api/simulate_aqueous":
                result = simulate_aqueous(payload)
            elif self.path == "/api/predict_products":
                result = predict_products(payload)
            else:
                self.send_error(404)
                return
        except Exception as exc:  # noqa: BLE001
            self._json({"error": f"{type(exc).__name__}: {exc}"}, 500)
            return
        # 请求本身不合法（字段类型错误、计量比写错）用 400 明确区分，不要一律 200
        self._json(result, 400 if isinstance(result, dict) and "error" in result else 200)

    _predict = staticmethod(predict)
    _decompose = staticmethod(decompose)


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
