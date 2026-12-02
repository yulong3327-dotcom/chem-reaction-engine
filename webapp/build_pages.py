"""Build the static teacher trial from the same sources as the local server."""
from __future__ import annotations

import argparse
import hashlib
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
    for name in ("pages-runtime.js", "engine-worker.js", "app.css", "app.js", "reagents.json"):
        shutil.copy2(STATIC / name, output / name)
    files = (sorted((ROOT / "chemengine").glob("*.py"))
             + sorted((ROOT / "chemengine" / "data").glob("*.json"))
             + [ROOT / "webapp" / "api.py"])
    with ZipFile(output / "chemengine.zip", "w", ZIP_DEFLATED) as archive:
        for path in files:
            archive.write(path, path.relative_to(ROOT).as_posix())
    digest = hashlib.sha256()
    for name in ("pages-runtime.js", "engine-worker.js", "chemengine.zip"):
        digest.update((output / name).read_bytes())
    revision = digest.hexdigest()[:12]
    html = (STATIC / "index.html").read_text(encoding="utf-8")
    html = html.replace(
        "<!-- pages-runtime -->",
        f'<script src="./pages-runtime.js?v={revision}"></script>',
    )
    for name in ("app.js", "app.css", "reagents.json"):
        asset_revision = hashlib.sha256((output / name).read_bytes()).hexdigest()[:12]
        html = html.replace(f"./{name}", f"./{name}?v={asset_revision}")
    (output / "index.html").write_text(html, encoding="utf-8")
    (output / ".nojekyll").touch()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("runtime", type=Path)
    args = parser.parse_args()
    build(args.output, args.runtime)
