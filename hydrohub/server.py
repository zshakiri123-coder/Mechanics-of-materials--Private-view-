"""Minimal local web server (stdlib only) exposing the engines to the web UI.

    python -m hydrohub.server  [port]      -> http://localhost:8765

Endpoints (JSON):
  GET  /api/templates                    UEE template catalogue
  POST /api/uee      {template, known, extra, guesses, bounds}
  POST /api/engine   {engine, params}    specialised engines (see ENGINES)
  POST /api/pdf      {report}            compact PDF of a report
All engines run deterministically (MANUAL mode).  AUTO/HYBRID modes are
hooks for an LLM front-end that must call these same endpoints (SSOT).
"""
from __future__ import annotations
import json
import math
import os
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np

from .engines.relations import T as TEMPLATES, run as run_template
from .engines.equation_engine import EquationSystem
from .engines import hydrostatics as hs, open_channel as oc, compressible as cf, transients as tr
from .engines import turbomachinery as tm, external_flow as ef, hydrology as hy
from .engines.pipe_network import Network

WEB = os.path.join(os.path.dirname(__file__), "web")


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(o) else None
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (str, int, bool)) or o is None:
        return o
    return str(o)


def _section(p):
    kind = p.get("section", "rect")
    if kind == "rect":
        return oc.Rect(p["b"])
    if kind == "trap":
        return oc.Trap(p["b"], z=float(p.get("z", 1.5)))
    if kind == "triangle":
        return oc.Triangle(z=float(p.get("z", 1.0)))
    if kind == "circle":
        return oc.Circle(p["D"])
    if kind == "parabolic":
        return oc.Parabolic(p["Ts"], p["ys"])
    if kind == "natural":
        return oc.Natural(p["points"], p.get("n_seg"), p.get("split_x", ()))
    raise ValueError(kind)


def _sec_shape(sec, ymax):
    ys = np.linspace(0, ymax, 30)
    return [[float(sec.T(y)) if y > 0 else float(sec.T(1e-6)), float(y)] for y in ys]


def eng_channel(p):
    sec = _section(p)
    task = p.get("task", "uniform")
    n = p.get("n")
    n = float(n) if n not in (None, "") else None
    if task == "uniform":
        r = oc.uniform_flow(sec, p["S0"], n, y=p.get("y") or None, Q=p.get("Q") or None)
        yc = oc.critical_depth(sec, r.Q).yc
        r.report.results["yc"] = yc
        r.report.drawing = {"type": "channel", "shape": _sec_shape(sec, max(r.y, yc) * 1.4), "y": r.y, "yc": yc}
    elif task == "critical":
        r = oc.critical_depth(sec, p["Q"])
        r.report.drawing = {"type": "channel", "shape": _sec_shape(sec, r.yc * 1.6), "y": r.yc, "yc": r.yc}
    elif task == "jump":
        r = oc.hydraulic_jump(sec, p["Q"], p["y1"])
        r.report.drawing = {"type": "jump", "y1": float(p["y1"]) if not isinstance(p["y1"], str) else r.E1,
                            "y2": r.y2}
    elif task == "gvf":
        r = oc.gvf_profile(sec, p["Q"], p["S0"], n, p["y_start"], p["L"])
    elif task == "weir":
        r = oc.weir(p.get("kind", "sharp_rect"), y1=p.get("y1"), Pw=p.get("Pw"), b=p.get("b", 1),
                    theta=p.get("theta"), Cwd=p.get("Cwd"))
    elif task == "sluice":
        r = oc.sluice_gate(p["y1"], p["a"], p.get("b", 1), y3=p.get("y3") or None)
    else:
        raise ValueError(task)
    return r


def eng_plane(p):
    layers = p.get("layers")
    r = hs.plane_surface(shape=p.get("shape", "rectangle"), dims=p.get("dims"), poly=p.get("poly"),
                         theta=p.get("theta", "90 deg"), s_top=p.get("s_top", 0), P0=p.get("P0", 0),
                         layers=[tuple(l) for l in layers] if layers else None, rho=p.get("rho", 1000),
                         hinge_s=p.get("hinge_s"))
    return r


def eng_network(p):
    n = Network(rho=p.get("rho", 998), mu=p.get("mu", 1.002e-3))
    for nd in p["nodes"]:
        if nd["kind"] == "reservoir":
            n.reservoir(nd["name"], nd["head"])
        else:
            n.junction(nd["name"], nd.get("z", 0), nd.get("demand", 0))
    for lk in p["links"]:
        t = lk.pop("type", "pipe")
        getattr(n, t)(**lk)
    return n.solve()


def eng_shock(p):
    kind = p.get("kind", "normal")
    if kind == "normal":
        return cf.normal_shock(float(p["M1"]), float(p.get("k", 1.4)))
    if kind == "oblique":
        return cf.oblique_shock(float(p["M1"]), p["theta"], float(p.get("k", 1.4)), bool(p.get("strong")))
    if kind == "isentropic":
        return cf.isentropic(float(p["M"]), float(p.get("k", 1.4)))
    if kind == "pm":
        return cf.prandtl_meyer(float(p["M1"]), p["theta"], float(p.get("k", 1.4)))
    if kind == "fanno":
        return cf.fanno_duct(float(p["M1"]), p["T1"], p["P1"], float(p["f"]), p["L"], p["D"])
    raise ValueError(kind)


def eng_hammer(p):
    return tr.moc_valve_closure(p["L"], p["D"], p["a"], float(p.get("f", 0.02)), p["H"], V0=p["V0"],
                                t_close=p.get("tc", 0), N=int(p.get("N", 20)))


ENGINES = {
    "channel": eng_channel, "plane_surface": eng_plane, "network": eng_network, "compressible": eng_shock,
    "water_hammer": eng_hammer,
    "flat_plate": lambda p: ef.flat_plate(p["V"], p["L"], p.get("b", 1), p.get("rho", 1.2), p.get("mu", 1.8e-5)),
    "specific_speed": lambda p: tm.specific_speed_pump(p["n"], p["Q"], p["H"]),
    "rational": lambda p: hy.rational(float(p["C"]), float(p["i"]), float(p["A"])),
    "scs": lambda p: hy.scs_runoff(float(p["P"]), float(p["CN"])),
}


def solve_uee(body):
    tid = body.get("template")
    known = {k: v for k, v in (body.get("known") or {}).items() if v not in ("", None)}
    extra = [e for e in (body.get("extra") or []) if e.strip()]
    if tid:
        res = run_template(tid, known, extra=extra, guesses=body.get("guesses"), bounds=body.get("bounds"))
    else:
        res = EquationSystem(extra, known).solve()
    return res


class H(BaseHTTPRequestHandler):
    def _send(self, code, payload, ctype="application/json"):
        data = payload if isinstance(payload, bytes) else json.dumps(_clean(payload)).encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def log_message(self, *a):
        pass

    def do_GET(self):
        if self.path.startswith("/api/templates"):
            return self._send(200, [{k: t[k] for k in ("id", "chapter", "title", "equations", "units", "defaults")}
                                    for t in TEMPLATES.values()])
        path = self.path.split("?")[0]
        f = os.path.join(WEB, "index.html" if path in ("/", "") else path.lstrip("/"))
        if os.path.isfile(f) and os.path.realpath(f).startswith(os.path.realpath(WEB)):
            ctype = "text/html" if f.endswith(".html") else ("application/javascript" if f.endswith(".js")
                                                              else "text/css")
            return self._send(200, open(f, "rb").read(), ctype + "; charset=utf-8")
        self._send(404, {"error": "not found"})

    def do_POST(self):
        body = json.loads(self.rfile.read(int(self.headers.get("Content-Length", 0))) or b"{}")
        try:
            if self.path == "/api/uee":
                r = solve_uee(body)
                return self._send(200, r.report.to_dict())
            if self.path == "/api/engine":
                r = ENGINES[body["engine"]](body.get("params", {}))
                return self._send(200, r.report.to_dict())
            if self.path == "/api/pdf":
                from .report_pdf import report_pdf_bytes
                return self._send(200, report_pdf_bytes(body["report"], body.get("lang", "en")), "application/pdf")
        except Exception as e:  # report engine errors to the UI, never crash the server
            return self._send(400, {"error": f"{type(e).__name__}: {e}"})
        self._send(404, {"error": "unknown endpoint"})


def main():
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8765
    print(f"HydroHub engines on http://localhost:{port}")
    ThreadingHTTPServer(("127.0.0.1", port), H).serve_forever()


if __name__ == "__main__":
    main()
