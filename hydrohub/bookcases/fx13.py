"""Chapter 13 items completed from the figures (pages 728 and 732 of the book, PDF pp. 754 and 758)."""
import math
from scipy import optimize
from . import P
from ..engines import open_channel as oc


def _divided(subs, S0):
    """Hand calculation: divided-channel method, subs = [(A, P, n), ...]."""
    Q = sum(1 / n * A * (A / P) ** (2 / 3) for A, P, n in subs) * math.sqrt(S0)
    A = sum(s[0] for s in subs); Pw = sum(s[1] for s in subs)
    return {"Q": Q, "n_eff": A * (A / Pw) ** (2 / 3) * math.sqrt(S0) / Q}


def _p13_61(eng=True):
    S0 = 0.002
    if eng:
        sec = oc.Natural([(0, 3.5), (0, 1.5), (2, 0), (4, 0), (6, 1.5), (16, 1.5), (16, 3.5)],
                         n_seg=[0.014, 0.014, 0.014, 0.014, 0.050, 0.050], split_x=[6])
        r = oc.uniform_flow(sec, S0, y=3.5)
        return {"Q": r.Q, "n_eff": r.n_eff}
    A1, P1 = (2 + 6) / 2 * 1.5 + 6 * 2, 2 + 2 * math.hypot(2, 1.5) + 2
    return _divided([(A1, P1, 0.014), (10 * 2, 10 + 2, 0.050)], S0)


def _p13_126(eng=True):
    S0 = math.tan(math.radians(0.5))
    if eng:
        sec = oc.Natural([(0, 2), (0, 0), (3, 0), (3, 1), (6, 1), (16, 1), (16, 2)],
                         n_seg=[0.022, 0.022, 0.022, 0.022, 0.075, 0.075], split_x=[6])
        r = oc.uniform_flow(sec, S0, y=2)
        return {"Q": r.Q, "n_eff": r.n_eff}
    return _divided([(3 * 2 + 3 * 1, 2 + 3 + 1 + 3, 0.022), (10 * 1, 10 + 1, 0.075)], S0)


def _p13_62(eng=True):
    if eng:
        return {"Q": oc.uniform_flow(oc.Circle(1.0, n=0.012), 0.002, y=0.25).Q}
    th = 2 * math.acos(1 - 2 * 0.25 / 1.0)
    A, Pw = 1.0 / 8 * (th - math.sin(th)), 1.0 * th / 2
    return {"Q": 1 / 0.012 * A * (A / Pw) ** (2 / 3) * math.sqrt(0.002)}


_R68 = (0.1, 0.25, 0.5, 1.0, 1.5, 2.0)


def _p13_68(eng=True):
    A, S0, n = 2.0, 0.0003, 0.016
    out = {}
    if eng:
        Qr = lambda r: oc.uniform_flow(oc.Rect(math.sqrt(A / r), n=n), S0, y=r * math.sqrt(A / r)).Q
        for r in _R68:
            out[f"Q_{r}"] = Qr(r)
        out["best_y_b"] = optimize.minimize_scalar(lambda r: -Qr(r), bounds=(0.1, 2.0), method="bounded",
                                                   options={"xatol": 1e-6}).x
        return out
    for r in _R68:
        b = math.sqrt(A / r); y = r * b
        out[f"Q_{r}"] = 1 / n * A * (A / (b + 2 * y)) ** (2 / 3) * math.sqrt(S0)
    out["best_y_b"] = 0.5          # P = b + 2A/b minimum: dP/db = 1 − 2A/b² = 0 → b² = 2A, y = A/b = b/2
    return out


CASES = [
    P("13-61", "compound channel (concrete + light brush): Q and effective n", "OCE.Natural (divided channel)",
      _p13_61, ref=lambda: _p13_61(False),
      note="Fig. P13-61: trapezoid 2 m bottom, 6 m top at 1.5 m depth, 2 m above; floodplain 10 m × 2 m; n1 = 0.014, n2 = 0.050"),
    P("13-62", "circular finished-concrete channel, y = 0.25 m (R = 0.5 m)", "OCE.uniform_flow", _p13_62,
      ref=lambda: _p13_62(False), note="n = 0.012, S0 = 0.002, Fig. P13-62"),
    P("13-68", "asphalt rectangular channel, A = 2 m²: Q vs y/b, best section", "OCE.uniform_flow (parametric)", _p13_68,
      {"best_y_b": 0.5}, ref=lambda: _p13_68(False), tol=0.005,
      note="n = 0.016 (asphalt, Table 13-1); book states the best section occurs at y/b = 0.5"),
    P("13-126", "compound channel (clean earth + heavy brush), S0 = tan 0.5°", "OCE.Natural (divided channel)",
      _p13_126, ref=lambda: _p13_126(False),
      note="Fig. P13-126: main channel 3 m × 2 m, step 1 m, overbank 3 m + 10 m at 1 m depth; n1 = 0.022, n2 = 0.075"),
]
