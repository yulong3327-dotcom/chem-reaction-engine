"""Build the static teacher trial from the same sources as the local server."""
from __future__ import annotations

import argparse
import shutil
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

ROOT = Path(__file__).resolve().parent.parent
STATIC = ROOT / "webapp" / "static"
RUNTIME_FILES = (
    "pyodide.js",
    "pyodide.asm.js",
    "pyodide.asm.wasm",
    "pyodide-lock.json",
    "python_stdlib.zip",
    "LICENSE-PYODIDE",
    "LICENSE-PYTHON",
)


def build(output: Path, runtime: Path) -> None:
    for name in RUNTIME_FILES:
        if not (runtime / name).is_file():
            raise FileNotFoundError(runtime / name)
    (output / "runtime").mkdir(parents=True, exist_ok=True)
    for name in RUNTIME_FILES:
        shutil.copy2(runtime / name, output / "runtime" / name)
    html = (STATIC / "index.html").read_text(encoding="utf-8")
    html = html.replace(
        "<!-- pages-runtime -->",
        '<script src="./pages-runtime.js"></script>',
    )
    html = html.replace("无机反应 · 规则引擎演示", "无机反应 · 教师试用")
    (output / "index.html").write_text(html, encoding="utf-8")
    for name in ("pages-runtime.js", "engine-worker.js"):
        shutil.copy2(STATIC / name, output / name)
    files = sorted((ROOT / "chemengine").glob("*.py")) + [
        ROOT / "chemengine" / "data" / "knowledge.json",
        ROOT / "webapp" / "api.py",
    ]
    with ZipFile(output / "chemengine.zip", "w", ZIP_DEFLATED) as archive:
        for path in files:
            archive.write(path, path.relative_to(ROOT).as_posix())
    (output / ".nojekyll").touch()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("runtime", type=Path)
    args = parser.parse_args()
    build(args.output, args.runtime)
