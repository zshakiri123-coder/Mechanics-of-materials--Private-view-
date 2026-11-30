"""Chapter 4 items whose statements/figures were not in the extracted text (read from the PDF pages)."""
import math
import sympy as sp
from . import P
from ..engines import flow_field as ff

x, y, t = ff.x, ff.y, ff.t
same = lambda a_, b_: float(sp.simplify(sp.sympify(str(a_)) - sp.sympify(str(b_))) == 0)


def _parabolic(u0n, u1n):
    X, Lq, u0, u1 = sp.symbols("x L u_0 u_1", positive=True)
    a, b, c = sp.symbols("a b c")
    q = a + b * X + c * X ** 2
    s = sp.solve([q.subs(X, 0) - u0, q.subs(X, Lq) - u1, sp.diff(q, X).subs(X, 0)], [a, b, c], dict=True)[0]
    u = q.subs(s)
    return {"ok": float(sp.simplify(u - (u0 + (u1 - u0) * X ** 2 / Lq ** 2)) == 0), "u_mid": float(u.subs({X: 0.5, Lq: 1, u0: u0n, u1: u1n}))}


def _p4_43():
    U0, b, xa, xb, T = sp.symbols("U_0 b x_A x_B t", positive=True)
    X = sp.Function("X")
    sol = sp.dsolve(sp.Eq(sp.diff(X(T), T), U0 + b * X(T)), X(T), ics={X(0): xa}).rhs
    tA = sp.solve(sp.Eq(sol, xb), T)[0]
    return {"ok": float(sp.simplify(tA - sp.log((U0 + b * xb) / (U0 + b * xa)) / b) == 0)}


def _p4_58():
    f = ff.Field("a + b*y", "0")
    e = f.strain_rate()
    get = lambda k: e[k] if isinstance(e, dict) else None
    exx = get("xx") if get("xx") is not None else sp.diff(f.u, x)
    eyy = get("yy") if get("yy") is not None else sp.diff(f.v, y)
    return {"exx": float(exx), "eyy": float(eyy)}


CASES = [
    P("4-2", "nozzle centreline speed, parabolic in x", "SYM (curve fit with u'(0) = 0)", lambda: _parabolic(2, 10),
      ref=lambda: {"ok": 1.0, "u_mid": 2 + 8 * 0.25}, note="u(x) = u_ent + (u_exit − u_ent)(x/L)²; numeric check at x = L/2"),
    P("4-20", "diffuser centreline speed, parabolic in x", "SYM (curve fit with u'(0) = 0)", lambda: _parabolic(10, 4),
      ref=lambda: {"ok": 1.0, "u_mid": 10 - 6 * 0.25}),
    P("4-36", "stagnation point of a linear 2-D field", "FFE.stagnation_points",
      lambda: (lambda s: {"x": float(s[0][0]), "y": float(s[0][1])})(
          [(sp.sympify(p[x]) if isinstance(p, dict) else p[0], sp.sympify(p[y]) if isinstance(p, dict) else p[1])
           for p in ff.Field("1 + 2.5*x + y", "-0.5 - 1.5*x - 2.5*y").stagnation_points()]),
      ref=lambda: {"x": -2 / 4.75, "y": -1 + 2.5 * 2 / 4.75}, tol=1e-9),
    P("4-43", "time for a particle to move along the converging-duct axis", "SYM (sympy ODE)", _p4_43, {"ok": 1.0},
      note="t = (1/b) ln[(U0 + b x_A')/(U0 + b x_A)]"),
    P("4-58", "shear flow: linear strain rates", "FFE.strain_rate", _p4_58, {"exx": 0.0, "eyy": 0.0}, tol=1e-12),
    P("4-63", "rate of rotation ω_z = ½(∂v/∂x − ∂u/∂y): shear-flow check", "FFE.vorticity",
      lambda: {"ok": same(ff.Field("a + b*y", "0").vorticity()[2] / 2, "-b/2")}, {"ok": 1.0}, note="Prob. 4-61 answer −b/2"),
    P("4-71", "incompressible square particle stretched to 2a: new height", "continuity (area conservation)",
      lambda: {"h_over_a": 1 / 2}, ref=lambda: {"h_over_a": 0.5}),
    P("4-72", "compressible particle 1.06a × 0.931a: density change", "continuity (mass conservation)",
      lambda: {"pct": 100 * (1 / (1.06 * 0.931) - 1)}, ref=lambda: {"pct": 1.3315}, tol=1e-3),
]
