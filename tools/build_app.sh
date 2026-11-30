#!/usr/bin/env bash
# Build the self-contained HydroHub web app in app/ (engines run in-browser via Pyodide).
#   PYODIDE_DIR=<dir with pyodide 0.27.7 files> tools/build_app.sh
# Pyodide: https://github.com/pyodide/pyodide/releases/download/0.27.7/pyodide-0.27.7.tar.bz2
set -euo pipefail
cd "$(dirname "$0")/.."
: "${PYODIDE_DIR:?set PYODIDE_DIR to the extracted pyodide/ folder}"
python3 tools/export_results.py
python3 tools/build_i18n.py
mkdir -p app/py
cp "$PYODIDE_DIR"/{pyodide.js,pyodide.asm.js,pyodide.asm.wasm,pyodide-lock.json} app/py/
for f in python_stdlib.zip numpy-2.0.2-cp312-cp312-pyodide_2024_0_wasm32.whl scipy-1.14.1-cp312-cp312-pyodide_2024_0_wasm32.whl \
         sympy-1.13.3-py3-none-any.whl mpmath-1.3.0-py3-none-any.whl openblas-0.3.26.zip; do
  cp "$PYODIDE_DIR/$f" "app/py/$f.wasm"     # the artifact viewer serves only web media types
done
rm -f app/hydrohub.zip.wasm && zip -qr app/hydrohub.zip.wasm hydrohub -x '*__pycache__*' 'hydrohub/web/*'
cp dist/HydroHub_Kitap_Dogrulama.xlsx app/results.xlsx.wasm
chmod -R a+rX app
du -sh app
