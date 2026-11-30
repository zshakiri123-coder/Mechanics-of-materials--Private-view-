"""Chapter 10 — remaining examples and problems (potential flow, Blasius, integral BL, lubrication, identities)."""
import math
import numpy as np
import sympy as sp
from . import P, RFI, CON, ART
from ..core.props import air
from ..engines import flow_field as ff
from ..engines import external_flow as ef
from ..engines.viscous import slipper_bearing

x, y, z, r, th = ff.x, ff.y, ff.z, ff.r, ff.th
same = lambda a_, b_: float(sp.simplify(sp.sympify(str(a_)) - sp.sympify(str(b_))) == 0)


def _tornado():
    w, R, rho = sp.symbols("omega R rho", positive=True)
    inner = ff.Field("0", "omega*r", "0", coords="cylindrical")
    outer = ff.Field("0", "omega*R**2/r", "0", coords="cylindrical")
    Pi, Po = inner.pressure_field(), outer.pressure_field()
    rs, Rs = sp.Symbol("r"), sp.Symbol("R")
    jump = sp.sympify(str(Pi)).subs(rs, Rs) - sp.sympify(str(Po)).subs(rs, Rs)
    return {"vort_in": same(inner.vorticity()[2], 2 * w), "vort_out": same(outer.vorticity()[2], 0),
            "P_outer": same(Po, -rho * w ** 2 * R ** 4 / (2 * r ** 2)), "dP_at_R": same(jump, rho * w ** 2 * R ** 2)}


def _src_sink():
    q, a = sp.symbols("q a", positive=True)
    psi = q / (2 * sp.pi) * (sp.atan2(y, x + a) - sp.atan2(y, x - a))
    f = ff.Field(str(sp.diff(psi, y)), str(-sp.diff(psi, x)))
    lap = sp.simplify(sp.diff(psi, x, 2) + sp.diff(psi, y, 2))
    return {"laplace": float(lap == 0), "div": float(sp.simplify(f.divergence()) == 0)}


def _vacuum(eng=True):
    q, b = 0.110 / 0.35, 0.02
    if eng:
        s = ff.superpose(("source", -q, 0, b), ("source", -q, 0, -b))     # sink + image below the floor
        xs = np.linspace(0.001, 0.1, 2001)
        us = [abs(s["velocity"](xx, 0)[0]) for xx in xs]
        i = int(np.argmax(us))
        return {"Vmax": us[i], "x_at": float(xs[i])}
    return {"Vmax": q / (2 * math.pi * b), "x_at": b}


def _linear_pad(eng=True, h1=2e-4, h2=1e-4, L=0.1, U=5.0, mu=0.1):
    xm = 0.4 * L
    if eng:
        r = slipper_bearing(lambda s: h1 + (h2 - h1) * s / L, L, U, mu, N=2000)
        return {"P_0.4L": float(np.interp(xm, r.x, r.P))}
    hm = h1 + (h2 - h1) * xm / L
    return {"P_0.4L": 6 * mu * U * L * (h1 - hm) * (hm - h2) / ((h1 ** 2 - h2 ** 2) * hm ** 2)}


def _turb_profile(V, L):
    nu = air(20)["nu"]
    bl = ef.boundary_layer(L, V, nu, regime="turbulent_1/7")
    return {"delta": bl.delta, "u_star": V * math.sqrt(bl.Cf_x / 2)}


def _turb_ref(V, L):
    Re = V * L / air(20)["nu"]
    return {"delta": 0.16 * L / Re ** (1 / 7), "u_star": V * math.sqrt(0.027 / Re ** (1 / 7) / 2)}


def _vec_identity():
    u, v, w = (sp.Function(n)(x, y, z) for n in "uvw")
    Vv = sp.Matrix([u, v, w]); X = [x, y, z]
    conv = sp.Matrix([sum(Vv[j] * sp.diff(Vv[i], X[j]) for j in range(3)) for i in range(3)])
    grad = sp.Matrix([sp.diff((u ** 2 + v ** 2 + w ** 2) / 2, X[i]) for i in range(3)])
    curl = sp.Matrix([sp.diff(w, y) - sp.diff(v, z), sp.diff(u, z) - sp.diff(w, x), sp.diff(v, x) - sp.diff(u, y)])
    return float(sp.simplify(conv - (grad - Vv.cross(curl))) == sp.zeros(3, 1))


CASES = [
    P("Ex 10-4", "two-region tornado: vorticity and pressure", "FFE (cylindrical vorticity + pressure)", _tornado,
      {"vort_in": 1.0, "vort_out": 1.0, "P_outer": 1.0, "dP_at_R": 1.0}, note="inner P differs by ρω²R² at r = R before matching the constants"),
    P("Ex 10-5", "source + sink of equal strength: stream function", "FFE (Laplace / continuity)", _src_sink, {"laplace": 1.0, "div": 1.0}),
    P("Ex 10-6", "velocity at (1, 0) from two sources and a vortex", "FFE.superpose",
      lambda: (lambda s: dict(zip(("u", "v"), s["velocity"](1.0, 0.0))))(
          ff.superpose(("source", 2.0, 0, -1), ("source", -1.0, 1, -1), ("vortex", 1.5, 1, 1))),
      ref=lambda: {"u": 2 / (2 * math.pi) * 0.5 + 1.5 / (2 * math.pi), "v": 2 / (2 * math.pi) * 0.5 - 1 / (2 * math.pi)}, tol=1e-6),
    P("Ex 10-8", "vacuum attachment: max floor speed (sink + image)", "FFE.superpose", lambda: _vacuum(True), ref=lambda: _vacuum(False),
      tol=0.002, note="V_max = q/(2πb) at x = ±b"),
    P("Ex 10-10", "Blasius laminar boundary layer", "EFE.blasius", lambda: (lambda r: {"fpp0": r.fpp0, "eta99": r.eta99})(ef.blasius()),
      {"fpp0": 0.332, "eta99": 4.91}, tol=0.002),
    P("Ex 10-11", "wind-tunnel test section: centreline acceleration from δ*", "EFE.boundary_layer + blasius",
      lambda: (lambda bl: {"V_end": 4.0 * (0.15 / (0.15 - bl.delta_star)) ** 2})(ef.boundary_layer(0.30, 4.0, air(19)["nu"])),
      ref=lambda: (lambda ds: {"V_end": 4.0 * (0.15 / (0.15 - ds)) ** 2})(ef.blasius().ds * 0.30 / math.sqrt(4.0 * 0.30 / air(19)["nu"])),
      tol=0.001, note="≈ 2.5 % acceleration; design: diverge the walls by δ*"),
    P("Ex 10-13", "turbulent BL at x = 15.2 m, V = 10 m/s: δ and u*", "EFE.boundary_layer (1/7 law)", lambda: _turb_profile(10, 15.2),
      ref=lambda: _turb_ref(10, 15.2)),
    P("Ex 10-14", "Kármán integral with the 1/7 profile", "EFE.integral_bl",
      lambda: (lambda r: {"delta_coeff": r.delta_coeff, "ds": r.ds, "th": r.th})(
          ef.integral_bl("eta**(1/7)", laminar=False, cf_coeff=0.027, cf_exp=-1 / 7)),
      ref=lambda: {"delta_coeff": 0.027 / (2 * 7 / 72 * 6 / 7), "ds": 1 / 8, "th": 7 / 72}, tol=1e-6,
      note="δ/x = 0.16 Re^{-1/7}; δ*/δ = 1/8; θ/δ = 7/72"),
    P("10-12", "Couette flow with modified pressure", "FFE.pressure_field",
      lambda: {"P": same(ff.Field("V*y/h").pressure_field(g_vec=(0, 0, -sp.Symbol("g"))), -sp.Symbol("rho", positive=True) * sp.Symbol("g") * z)},
      {"P": 1.0}, note="u = Vy/h, P = P0 − ρgz"),
    P("10-29", "Reynolds lubrication equation: linear pad pressure", "VDE.slipper_bearing (FV Reynolds eq.)",
      lambda: _linear_pad(True), ref=lambda: _linear_pad(False), tol=0.002,
      note="analytic d/dx(h³dP/dx) = 6μU dh/dx solution for a linear gap"),
    P("10-38", "vector identity (V·∇)V = ∇(V²/2) − V×(∇×V)", "SYM", lambda: {"ok": _vec_identity()}, {"ok": 1.0}),
    P("10-45", "inviscid flow into a converging duct: pressure", "FFE.pressure_field (cylindrical)",
      lambda: {"ok": same(ff.Field("-q/r", "0", "0", coords="cylindrical").pressure_field(),
                          -sp.Symbol("rho", positive=True) * sp.Symbol("q") ** 2 / (2 * r ** 2))}, {"ok": 1.0},
      note="u_r = −q/r with q = V̇/(bα)"),
    P("10-78", "Blasius wall slope → physical C_f,x", "EFE.blasius", lambda: {"Cf_coeff": ef.blasius().Cf_coeff}, {"Cf_coeff": 0.664},
      tol=0.002, note="τw = 0.332 μU √(U/νx) ⇒ C_f,x = 0.664/√Re_x"),
    P("10-88", "turbulent BL at x = 17.5 m, V = 80 m/s: δ and u*", "EFE.boundary_layer (1/7 law)", lambda: _turb_profile(80, 17.5),
      ref=lambda: _turb_ref(80, 17.5)),
    P("10-94", "sine-wave BL profile: δ*/δ, θ/δ and δ/x", "EFE.integral_bl",
      lambda: (lambda r: {"ds": r.ds, "th": r.th, "delta_coeff": r.delta_coeff})(ef.integral_bl("sin(pi*eta/2)")),
      ref=lambda: {"ds": 1 - 2 / math.pi, "th": 2 / math.pi - 0.5, "delta_coeff": math.sqrt(2 * (math.pi / 2) / (2 / math.pi - 0.5))},
      tol=1e-6),
    P("10-99", "integrate the Kármán equation of Ex 10-14", "EFE.integral_bl",
      lambda: {"delta_coeff": ef.integral_bl("eta**(1/7)", laminar=False, cf_coeff=0.027, cf_exp=-1 / 7).delta_coeff},
      ref=lambda: {"delta_coeff": 0.027 * 72 / (2 * 7) * 7 / 6}, tol=1e-6),
    RFI("10-49", "Laplace in cylindrical coordinates", "velocity components of Prob. 10-48 not in the PDF text"),
    RFI("10-59", "spherical continuity", "statement truncated in the PDF text"),
    *[ART(i, "inventory artefact", "chapter body text captured as a problem number") for i in ("10-1", "10-3")],
    *[CON(i, "qualitative", "explain / discuss / scaling argument — no numeric outcome")
      for i in ("10-13", "10-22", "10-24", "10-28", "10-39", "10-52", "10-89", "10-90", "10-91", "10-108")],
]
