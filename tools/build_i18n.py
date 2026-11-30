"""Compile tools/i18n/*.tsv into app/i18n.json  ({lang: {key: text}}).
Keys: English source strings (engine step / report / template titles), 'ch:N' chapter titles,
'sym:NAME' and 'sym:TEMPLATE:NAME' symbol meanings."""
import csv, glob, json, os, re, sys
ROOT = os.path.join(os.path.dirname(__file__), "..")
LANGS = ["tr", "en", "fr", "de", "es", "ar", "zh", "ru", "fa", "ja"]
CH_EN = {1: "Introduction and basic concepts", 2: "Properties of fluids", 3: "Pressure and fluid statics",
         4: "Fluid kinematics", 5: "Mass, Bernoulli and energy equations", 6: "Momentum analysis of flow systems",
         7: "Dimensional analysis and modeling", 8: "Flow in pipes", 9: "Differential analysis of fluid flow",
         10: "Approximate solutions of the Navier–Stokes equation", 11: "Flow over bodies: drag and lift",
         12: "Compressible flow", 13: "Open-channel flow", 14: "Turbomachinery", 15: "Computational fluid dynamics (CFD)"}
out = {l: {} for l in LANGS}
for f in sorted(glob.glob(os.path.join(ROOT, "tools", "i18n", "*.tsv"))):
    for row in csv.reader(open(f, encoding="utf-8"), delimiter="\t", quoting=csv.QUOTE_NONE):
        if not row or row[0].startswith("#"):
            continue
        if row[0].startswith("sym:"):
            key, vals = row[0], dict(zip(["en"] + [l for l in LANGS if l != "en"], row[1:]))
        else:
            key = row[0]
            vals = dict(zip([l for l in LANGS if l != "en"], row[1:]))
            vals["en"] = CH_EN[int(key[3:])] if key.startswith("ch:") else key
        if len(vals) != len(LANGS) or any(not v.strip() for v in vals.values()):
            sys.exit(f"{os.path.basename(f)}: incomplete row {row[0]!r} ({len(row)} cells)")
        for l, v in vals.items():
            out[l][key] = v.strip()
# coverage check against the engines
sys.path.insert(0, ROOT)
from hydrohub.engines.relations import T
fn = re.compile(r'^(sqrt|sin|cos|tan|atan|asin|acos|log10|log|ln|exp|pi|fD|fturb|fHaaland|sinh|cosh|tanh|asinh|abs|Abs|cot|sec|atan2)$')
miss = [t["title"] for t in T.values() if t["title"] not in out["tr"]]
miss += ["sym:" + m for t in T.values() for e in t["equations"] for m in re.findall(r"[A-Za-z_]\w*", e)
         if not fn.match(m) and "sym:" + m not in out["tr"]]
for f in glob.glob(os.path.join(ROOT, "hydrohub", "engines", "*.py")) + glob.glob(os.path.join(ROOT, "hydrohub", "*.py")):
    s = open(f, encoding="utf-8").read()
    miss += [x for x in re.findall(r'rep\.step\(\s*f?"([^"]+)"', s) + re.findall(r'Report\(problem=f?"([^"]+)"', s) if x not in out["tr"]]
if miss:
    sys.exit("untranslated: " + ", ".join(sorted(set(miss))))
json.dump(out, open(os.path.join(ROOT, "app", "i18n.json"), "w", encoding="utf-8"), ensure_ascii=False, separators=(",", ":"))
print("i18n.json:", {l: len(v) for l, v in out.items()}, os.path.getsize(os.path.join(ROOT, "app", "i18n.json")), "bytes")
