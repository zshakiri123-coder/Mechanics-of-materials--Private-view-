// Builds mobile/www — the offline web bundle that Capacitor packs into the iOS app.
//   * index.html: the HydroHub page wrapped in a full document (charset, viewport-fit=cover), web fonts removed
//     so the app works fully offline and loads nothing from third parties
//   * results.json: App Store edition — the textbook's question text is removed (copyright); ids, engine results,
//     comparisons, answer keys and notes stay
//   * hydrohub.zip.wasm: the Python engines (zipped from ../hydrohub)
//   * results.xlsx.wasm: the store workbook (dist/HydroHub_Dogrulama_store.xlsx, also without question text)
//   * py/: Pyodide 0.27.7 runtime + numpy/scipy/sympy (from $PYODIDE_DIR, ../app/py, or downloaded once from the
//     jsDelivr CDN into .cache; Pyodide still checks every package against the sha256 in pyodide-lock.json)
import { execFileSync } from "node:child_process";
import { cpSync, existsSync, mkdirSync, readFileSync, rmSync, writeFileSync, readdirSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const mobile = join(here, "..");
const root = join(mobile, "..");
const www = join(mobile, "www");
const PYODIDE = "0.27.7";
const PY_FILES = ["pyodide.js", "pyodide.asm.js", "pyodide.asm.wasm", "pyodide-lock.json"];
const PY_ARCHIVES = ["python_stdlib.zip", "numpy-2.0.2-cp312-cp312-pyodide_2024_0_wasm32.whl",
  "scipy-1.14.1-cp312-cp312-pyodide_2024_0_wasm32.whl", "sympy-1.13.3-py3-none-any.whl",
  "mpmath-1.3.0-py3-none-any.whl", "openblas-0.3.26.zip"];

const run = (cmd, args, opts = {}) => execFileSync(cmd, args, { stdio: "inherit", ...opts });

rmSync(www, { recursive: true, force: true });
mkdirSync(join(www, "py"), { recursive: true });

// ---- page
let page = readFileSync(join(root, "app", "index.html"), "utf8");
page = page.replace(/<link rel="preconnect"[^>]*>\s*/g, "").replace(/<link rel="stylesheet" href="https:\/\/fonts\.googleapis\.com[^>]*>\s*/g, "");
if (/https?:\/\/(?!claude\.ai)[^"'\s)]+\.(css|js)\b/.test(page)) throw new Error("index.html still references a remote script/style");
const head = '<!doctype html><html lang="tr"><head><meta charset="utf-8">' +
  '<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">' +
  '<meta name="format-detection" content="telephone=no">' +
  "<style>*,*::before,*::after{box-sizing:border-box}html{-webkit-text-size-adjust:100%}body{margin:0}</style></head><body>";
writeFileSync(join(www, "index.html"), head + page + "</body></html>");

// ---- engine worker, translations
cpSync(join(root, "app", "engine.js"), join(www, "engine.js"));
cpSync(join(root, "app", "i18n.json"), join(www, "i18n.json"));

// ---- verification data, store edition
const data = JSON.parse(readFileSync(join(root, "app", "results.json"), "utf8"));
for (const r of data.rows) r.text = "";
data.meta.edition = "store";
writeFileSync(join(www, "results.json"), JSON.stringify(data));
cpSync(join(root, "dist", "HydroHub_Dogrulama_store.xlsx"), join(www, "results.xlsx.wasm"));

// ---- Python engines
run("zip", ["-qr", join(www, "hydrohub.zip.wasm"), "hydrohub", "-x", "*__pycache__*", "hydrohub/web/*"], { cwd: root });

// ---- Pyodide runtime
let src = process.env.PYODIDE_DIR;
const local = join(root, "app", "py");
if (!src && existsSync(join(local, "pyodide.js"))) {
  cpSync(local, join(www, "py"), { recursive: true });            // already in the published layout (*.wasm)
} else {
  if (!src) {
    const cache = join(mobile, ".cache");
    src = join(cache, "pyodide");
    mkdirSync(src, { recursive: true });
    const need = () => [...PY_FILES, ...PY_ARCHIVES].filter((f) => !existsSync(join(src, f)));
    try {                                                          // only the files the app needs (~40 MB)
      for (const f of need())
        run("curl", ["-fsSL", "--retry", "3", "-o", join(src, f), `https://cdn.jsdelivr.net/pyodide/v${PYODIDE}/full/${f}`]);
    } catch (e) {                                                  // fallback: the official release archive
      for (const f of need()) rmSync(join(src, f), { force: true });
      const tar = join(cache, `pyodide-${PYODIDE}.tar.bz2`);
      if (!existsSync(tar))
        run("curl", ["-fL", "--retry", "4", "-o", tar,
          `https://github.com/pyodide/pyodide/releases/download/${PYODIDE}/pyodide-${PYODIDE}.tar.bz2`]);
      run("tar", ["-xjf", tar, "-C", cache, ...need().map((f) => `pyodide/${f}`)]);
    }
  }
  for (const f of PY_FILES) cpSync(join(src, f), join(www, "py", f));
  for (const f of PY_ARCHIVES) cpSync(join(src, f), join(www, "py", f + ".wasm")); // engine.js adds the suffix
}

const n = readdirSync(join(www, "py")).length;
console.log(`www ready: ${data.rows.length} verification rows (question text removed), ${n} Pyodide files`);
