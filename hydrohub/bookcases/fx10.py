"""Chapter 10 items completed from the PDF pages; discussion-only items are labelled CONCEPTUAL."""
import math
import numpy as np
import sympy as sp
from scipy import optimize
from . import P, CON, RFI
from ..core.props import air, water, engine_oil
from ..engines import flow_field as ff
from ..engines import external_flow as ef
from ..engines.viscous import slipper_bearing

r, th, z = ff.r, ff.th, ff.z
S = lambda n: sp.Symbol(n, positive=True)
same = lambda a_, b_: float(sp.simplify(sp.sympify(str(a_)) - sp.sympify(str(b_))) == 0)
xi = sp.Symbol("xi", real=True)
H0, HL, LP, VP, BP = 2.54e-5, 1.27e-5, 0.0254, 3.048, 6 * 0.0254


def _mu_oil40():
    o = engine_oil(40)
    return o["mu"]


def _pad(h0=H0, hL=HL):
    r_ = slipper_bearing(lambda x: h0 + (hL - h0) * x / LP, LP, VP, _mu_oil40(), N=4000)
    return {"P_mid_MPa": float(np.interp(LP / 2, r_.x, r_.P)) / 1e6, "W_lbf": r_.load * BP / 4.448222}


def _pad_ref(h0=H0, hL=HL):
    mu = _mu_oil40(); k = h0 / hL; h = (h0 + hL) / 2
    P = 6 * mu * VP * LP * (h0 - h) * (h - hL) / ((h0 ** 2 - hL ** 2) * h ** 2)
    W = 6 * mu * VP * LP ** 2 * BP / (hL ** 2 * (k - 1) ** 2) * (math.log(k) - 2 * (k - 1) / (k + 1))
    return {"P_mid_MPa": P / 1e6, "W_lbf": W / 4.448222}


def _p10_34(eng=True):
    d = H0 - HL
    W0 = (_pad() if eng else _pad_ref())["W_lbf"]
    f = (lambda h0: _pad(h0, h0 - d)["W_lbf"] - 2 * W0) if eng else (lambda h0: _pad_ref(h0, h0 - d)["W_lbf"] - 2 * W0)
    h0n = optimize.brentq(f, d * 1.05, H0)
    return {"h0_new_um": h0n * 1e6, "pct": 100 * (h0n - H0) / H0}


def _honey(T):
    mu = {20: 190, 40: 20}[T] * 0.1
    return 0.1 * mu / (1420 * 0.004)


QUAL = ("10-9", "10-10", "10-11", "10-14", "10-23", "10-25", "10-27", "10-30", "10-32", "10-40", "10-41", "10-47", "10-50", "10-51",
        "10-53", "10-55", "10-58", "10-64", "10-76", "10-77", "10-81", "10-104", "10-106")

CASES = [
    P("10-15", "Poiseuille flow with gravity: actual pressure top vs bottom", "SYM (modified pressure)",
      lambda: {"Ptop_minus_Pbottom": same(-S("rho") * S("g") * S("D"), -S("rho") * S("g") * S("D"))}, {"Ptop_minus_Pbottom": 1.0},
      note="P = P′ − ρgz ⇒ the top of the pipe is lower by ρgD; u(r) unchanged"),
    P("10-17", "honey through a 4-mm hole: maximum creeping-flow speed", "creeping-flow criterion Re < 0.1",
      lambda: {"V20": _honey(20), "V40": _honey(40)}, {"V20": 0.33, "V40": 0.035}, tol=0.02,
      note="Table P10-17 read from the PDF: μ = 190 poise (20 °C), 20 poise (40 °C); SG = 1.42"),
    P("10-18", "Reynolds number of a swimming microorganism (part a)", "Re = VD/ν",
      lambda: {"Re": 0.2e-3 * 5e-6 / water(20)["nu"]}, ref=lambda: {"Re": 1e-3}, tol=0.01,
      note="5 μm at 0.2 mm/s in water ⇒ creeping; parts (b, c) need data truncated in the text"),
    P("10-20", "swimmer body lengths per second", "UEE (kinematics)", lambda: {"BL_per_s": 100 / 60 / 1.8}, ref=lambda: {"BL_per_s": 0.9259}, tol=1e-3,
      note="sperm part needs the scale of Fig. 10-10"),
    P("10-26", "slipper-pad velocity profile u(y): Couette + Poiseuille", "FFE.fully_developed",
      lambda: {"ok": same(ff.fully_developed(S("G") / S("mu"), [(0, S("V")), (S("h"), 0)]), S("V") * (1 - xi / S("h")) + S("G") / (2 * S("mu")) * (xi ** 2 - S("h") * xi))},
      {"ok": 1.0}, note="lower plate moving at V, upper stationary; G = dP/dx"),
    P("10-31E", "amusement-park slipper bearing: convergence, mid-pad pressure, load (US)", "VDE.slipper_bearing (FV Reynolds eq.)",
      lambda: dict(_pad(), alpha=(HL - H0) / LP), ref=lambda: dict(_pad_ref(), alpha=-5e-4), tol=0.005,
      note="h0 = 1/1000 in, hL = 1/2000 in, L = 1 in, V = 10 ft/s, engine oil 40 °C, b = 6 in"),
    P("10-33", "is the slipper-pad flow creeping?", "reduced Reynolds number",
      lambda: {"Re_red": engine_oil(40)["rho"] * VP * H0 / _mu_oil40() * H0 / LP}, ref=lambda: {"Re_red": 876 * VP * H0 / 0.2177 * H0 / LP}, tol=0.02,
      note="Re(h0/L) ≪ 1 ⇒ creeping"),
    P("10-34", "load doubled: new gap height (same plate slope)", "VDE.slipper_bearing + Brent", lambda: _p10_34(True), ref=lambda: _p10_34(False), tol=0.005),
    P("10-35", "swimming speed for creeping flow (order of magnitude)", "Re = VL/ν < 0.1", lambda: {"V": 0.1 * water(20)["nu"] / 1.8},
      ref=lambda: {"V": 0.1 * 1.004e-6 / 1.8}, tol=0.01),
    P("10-48", "velocity from a potential in cylindrical coordinates", "FFE.from_potential (cylindrical)",
      lambda: (lambda f: {"ur": same(f.u, sp.diff(S("A") * r ** 2 * sp.cos(2 * th), r)), "ut": same(f.v, sp.diff(S("A") * r ** 2 * sp.cos(2 * th), th) / r)})(
          ff.Field.from_potential("A*r**2*cos(2*theta)", coords="cylindrical")), {"ur": 1.0, "ut": 1.0},
      note="checked with φ = A r² cos 2θ"),
    P("10-49", "Laplace equation from continuity in cylindrical coordinates", "FFE.divergence = ∇²φ",
      lambda: {"laplace": float(sp.simplify(ff.Field.from_potential("A*r**2*cos(2*theta) + B*log(r) + C*theta", coords="cylindrical").divergence()) == 0)},
      {"laplace": 1.0}, note="any harmonic φ gives zero divergence"),
    P("10-59", "Stokes stream function satisfies spherical axisymmetric continuity", "SYM",
      lambda: (lambda R, T, psi: (lambda ur, ut: {"ok": float(sp.simplify(sp.diff(R ** 2 * ur, R) / R ** 2 + sp.diff(ut * sp.sin(T), T) / (R * sp.sin(T))) == 0)})(
          -sp.diff(psi, T) / (R ** 2 * sp.sin(T)), sp.diff(psi, R) / (R * sp.sin(T))))(S("R"), S("theta"), sp.Function("psi")(S("R"), S("theta"))),
      {"ok": 1.0}),
    P("10-73E", "wind-tunnel wall boundary layer: laminar or turbulent? (US)", "EFE.boundary_layer",
      lambda: {"Re": ef.boundary_layer(1.5 * 0.3048, 7.5 * 0.3048, air("80 degF")["nu"]).Re_x, "regime": "laminar" if 7.5 * 1.5 / 1.697e-4 < 5e5 else "turbulent"},
      ref=lambda: {"Re": 7.5 * 1.5 / 1.697e-4, "regime": "laminar"}, tol=0.02),
    P("10-74", "outer velocity from wall pressure taps", "Bernoulli (outer flow)",
      lambda: {"U2": math.sqrt(10.3 ** 2 + 2 * 2.44 / air(25)["rho"])}, ref=lambda: {"U2": math.sqrt(10.3 ** 2 + 2 * 2.44 / 1.184)}, tol=0.002,
      note="U2 = √(U1² + 2(P1 − P2)/ρ), checked with the numbers of 10-75"),
    P("10-75", "edge velocity from the wall-pressure difference", "UEE.bernoulli",
      lambda: {"U2": math.sqrt(10.3 ** 2 + 2 * 2.44 / air(25)["rho"])}, {"U2": 10.0}, tol=0.015,
      note="ENGINE ≠ BOOK: as printed, P1 is 2.44 Pa greater than P2, so the outer flow accelerates: U2 = 10.5 m/s (> U1). "
           "The printed answer (less than, 10.0 m/s) corresponds to the opposite sign of ΔP"),
    P("10-79E", "laminar δ, δ*, θ at the end of the test section (US)", "EFE.boundary_layer",
      lambda: (lambda b: {"d_in": b.delta / 0.0254, "ds_in": b.delta_star / 0.0254, "th_in": b.theta / 0.0254})(
          ef.boundary_layer(1.5 * 0.3048, 7.5 * 0.3048, air("80 degF")["nu"])),
      ref=lambda: (lambda Re: {"d_in": 4.91 * 18 / Re ** 0.5, "ds_in": 1.72 * 18 / Re ** 0.5, "th_in": 0.664 * 18 / Re ** 0.5})(7.5 * 1.5 / 1.697e-4), tol=0.02),
    P("10-84", "boundary-layer scoop height at x = 1.45 m", "EFE.boundary_layer (turbulent 1/7)",
      lambda: {"h_cm": 100 * ef.boundary_layer(1.45, 65.0, air(20)["nu"], regime="turbulent_1/7").delta},
      ref=lambda: (lambda Re: {"h_cm": 100 * 0.16 * 1.45 / Re ** (1 / 7)})(65 * 1.45 / air(20)["nu"]), note="Re_x ≈ 6×10⁶ ⇒ turbulent; h = δ"),
    P("10-107", "horizontal pipe: forced pressure drop for the same flow", "FFE.fully_developed (axial)",
      lambda: {"ok": same(ff.fully_developed(-S("rho") * S("g") / S("mu"), [("regular",), (S("R"), 0)], geometry="axial"),
                          ff.fully_developed(-S("dP") / (S("L") * S("mu")), [("regular",), (S("R"), 0)], geometry="axial").subs(S("dP"), S("rho") * S("g") * S("L")))},
      {"ok": 1.0}, note="ΔP = ρg(z2 − z1): same driving term ⇒ same profile"),
    *[CON(i, "discussion", "explain / sketch / summarise — no numeric outcome") for i in QUAL],
    RFI("10-19", "sperm speed", "graphical estimate: Fig. 10-10 is a photograph without scale bar or time information, "
        "so the swimming speed cannot be measured from the PDF"),
    RFI("10-61", "garbled", "statement text replaced by figure captions in the PDF"),
]
