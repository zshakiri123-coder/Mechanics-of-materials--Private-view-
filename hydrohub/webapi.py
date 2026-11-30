"""JSON bridge used by the in-browser app (Pyodide worker) and by tests."""
import json
from .server import ENGINES, solve_uee, _clean
from .engines.relations import T

_CASES = None


def templates():
    return json.dumps([{k: t[k] for k in ("id", "chapter", "title", "equations", "units", "defaults")}
                       for t in T.values()], ensure_ascii=False)


def call(kind, payload):
    global _CASES
    try:
        p = json.loads(payload)
        if kind == "uee":
            return json.dumps(_clean(solve_uee(p).report.to_dict()), ensure_ascii=False)
        if kind == "engine":
            return json.dumps(_clean(ENGINES[p["engine"]](p.get("params", {})).report.to_dict()), ensure_ascii=False)
        if kind == "case":
            from .bookcases import all_cases
            from .bookcases.runner import evaluate
            if _CASES is None:
                _CASES = {c.id: c for c in all_cases()}
            r = evaluate(_CASES[p["id"]])
            return json.dumps(_clean({k: r.get(k) for k in ("status", "rows", "details", "time")}), ensure_ascii=False)
        if kind == "convert":
            from .core.units import si, to, parse_unit
            out = []
            for v, frm, dst in p["items"]:
                try:
                    if "deg" not in frm + dst and parse_unit(frm)[1] != parse_unit(dst)[1]:
                        raise ValueError(f"{frm} ile {dst} aynı boyutta değil")
                    out.append({"value": to(si(f"{v} {frm}"), dst)})
                except Exception as e:
                    out.append({"error": str(e)})
            return json.dumps(out, ensure_ascii=False)
        return json.dumps({"error": f"unknown call {kind}"})
    except Exception as e:  # report to the UI
        return json.dumps({"error": f"{type(e).__name__}: {e}"}, ensure_ascii=False)
