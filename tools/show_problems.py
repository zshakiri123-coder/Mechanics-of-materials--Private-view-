"""List not-yet-encoded problems of a chapter:  python tools/show_problems.py 2 [maxchars]"""
import json, re, sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from hydrohub.bookcases import all_cases
ch = int(sys.argv[1]); n = int(sys.argv[2]) if len(sys.argv) > 2 else 420
types = sys.argv[3].split(",") if len(sys.argv) > 3 else ["numerical", "derivation", "parametric/computer"]
done = {c.id for c in all_cases()}
d = json.load(open("data/book_inventory.json"))
for p in d["problems"]:
    if p["chapter"] != ch or p["type"] not in types or f"Prob {p['id']}" in done:
        continue
    t = re.sub(r"FIGURE P?\d+-\d+", "", p["text"])
    print(f"## {p['id']} [{p['type'][:4]}] {('ANS: ' + p['answer']) if p['answer'] else ''}\n{t[:n]}")
