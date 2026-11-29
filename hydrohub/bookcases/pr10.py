"""Chapter 10 end-of-chapter problems (creeping flow, lubrication, inviscid & potential flow, boundary layers)."""
import math
import sympy as sp
from . import P, RFI
from ..core.units import si, to
from ..core.props import air, water
from ..engines import flow_field as ff, external_flow as ef, viscous as vd

x, y, z, t, r, th = ff.x, ff.y, ff.z, ff.t, ff.r, ff.th
S = lambda n: sp.Symbol(n, real=True)
eq0 = lambda e: float(sp.simplify(e) == 0)
TR = "qualitative / truncated statement"


def slipper_ref(h0, hL, L, V, mu):
    """Classical closed-form load of a linear-gap slider bearing (Reynolds 1886):
    W/b = 6μVL²/(hL²(k−1)²) [ln k − 2(k−1)/(k+1)], k = h0/hL."""
    k = h0 / hL
    return {"load": 6 * mu * V * L ** 2 / (hL ** 2 * (k - 1) ** 2) * (math.log(k) - 2 * (k - 1) / (k + 1))}


def _cyl_from_psi():
    psi = sp.Function("psi")(r, th)
    f = ff.Field("0", "0", coords="cyl")
    f.u, f.v = sp.diff(psi, th) / r, -sp.diff(psi, r)
    return {"ok": eq0(f.vorticity()[2] + (sp.diff(r * sp.diff(psi, r), r) / r + sp.diff(psi, th, 2) / r ** 2))}


def rigid_surface():
    f = ff.Field("-omega*y", "omega*x")
    P = f.pressure_field(g_vec=(0, 0, -S("g")))
    rho = sp.Symbol("rho", positive=True)
    zs = sp.solve(sp.Eq(P.subs({x: r, y: 0}), P.subs({x: 0, y: 0, z: 0})), z)[0]
    return zs


CASES = [
    RFI("10-17", "honey squeezed through a hole", "Table P10-17 viscosity data not legible (book: 0.33, 0.035 m/s)"),
    P("10-21", "updraft keeping a 30-μm drop suspended", "EFE.terminal_velocity",
      lambda: {"V": ef.terminal_velocity("30 um", 997, rho=air(25)["rho"], mu=air(25)["mu"], law="stokes").V}, {"V": 0.0264},
      tol=0.01),
    P("10-30", "linear slider bearing: numerical Reynolds eq. vs exact", "VDE.slipper_bearing",
      lambda: {"load": vd.slipper_bearing(lambda X: 2.54e-5 + (1.27e-5 - 2.54e-5) * X / 0.0254, 0.0254, 3.0, 0.1).load},
      ref=lambda: slipper_ref(2.54e-5, 1.27e-5, 0.0254, 3.0, 0.1), tol=0.002,
      note="sample values h0 = 25.4 μm, hL = 12.7 μm, L = 25.4 mm, V = 3 m/s, μ = 0.1 Pa·s (engine FV vs classical closed form)"),
    RFI("10-31E", "amusement-park slider bearing", "wall speed and oil viscosity truncated in PDF text"),
    P("10-42", "free surface of rigidly rotating water (Euler)", "FFE.pressure_field",
      lambda: {"ok": eq0(rigid_surface() - S("omega") ** 2 * r ** 2 / (2 * S("g")))}, {"ok": 1.0}),
    P("10-43", "same with engine oil: surface independent of fluid", "FFE.pressure_field",
      lambda: {"ok": eq0(rigid_surface() - S("omega") ** 2 * r ** 2 / (2 * S("g")))}, ref=lambda: {"ok": 1.0},
      note="ρ cancels: identical free surface for any liquid"),
    P("10-44", "Bernoulli constant varies with r", "SYM (sympy)",
      lambda: (lambda rho, w: {"ok": eq0((rho * w ** 2 * r ** 2 / 2 + rho * S("g") * w ** 2 * r ** 2 / (2 * S("g"))) -
                                         rho * w ** 2 * r ** 2)})(S("rho"), S("omega")), {"ok": 1.0},
      note="B = P_atm + ρω²r² on the free surface"),
    P("10-46", "linear field is inviscid (∇²V = 0)", "FFE.Field",
      lambda: (lambda f: {"ok": eq0(sp.diff(f.u, x, 2) + sp.diff(f.u, y, 2)) * eq0(sp.diff(f.v, x, 2) + sp.diff(f.v, y, 2))})(
          ff.Field("a*x + b", "-a*y + c*x")), ref=lambda: {"ok": 1.0}),
    P("10-54", "irrotational only if c = 0; potential", "FFE.Field",
      lambda: (lambda f: {"zeta": eq0(f.vorticity()[2] - S("c")),
                          "phi": eq0(ff.Field("a*x + b", "-a*y").potential() - (S("a") * x ** 2 / 2 + S("b") * x - S("a") * y ** 2 / 2))})(
          ff.Field("a*x + b", "-a*y + c*x")), ref=lambda: {"zeta": 1.0, "phi": 1.0}),
    P("10-56", "velocities from φ = 5(x² − y²) + 2x − 4y", "FFE.Field",
      lambda: (lambda f: {"u": eq0(f.u - (10 * x + 2)), "v": eq0(f.v - (-10 * y - 4)), "irrot": float(f.is_irrotational()),
                          "div": float(f.is_incompressible())})(ff.Field.from_potential("5*(x**2 - y**2) + 2*x - 4*y")),
      ref=lambda: {"u": 1.0, "v": 1.0, "irrot": 1.0, "div": 1.0}),
    P("10-57", "ζ = −∇²ψ in cylindrical coordinates", "SYM (sympy)",
      lambda: _cyl_from_psi(),
      ref=lambda: {"ok": 1.0}),
    P("10-60", "inclined uniform stream: φ and ψ", "FFE.Field",
      lambda: (lambda f: {"phi": eq0(f.potential() - S("V") * (x * sp.cos(S("al")) + y * sp.sin(S("al")))),
                          "psi": eq0(f.stream_function() - S("V") * (y * sp.cos(S("al")) - x * sp.sin(S("al"))))})(
          ff.Field("V*cos(al)", "V*sin(al)")), ref=lambda: {"phi": 1.0, "psi": 1.0}),
    P("10-62", "line vortex φ and ψ", "FFE.Field",
      lambda: (lambda f: {"phi": eq0(f.potential() - S("G") * th / (2 * sp.pi)),
                          "psi": eq0(sp.diff(f.stream_function() + S("G") * sp.log(r) / (2 * sp.pi), r))})(
          ff.Field("0", "G/(2*pi*r)", coords="cyl")), ref=lambda: {"phi": 1.0, "psi": 1.0}),
    P("10-63", "cylinder flow: velocity potential", "FFE.Field",
      lambda: (lambda f: {"phi": eq0(sp.diff(f.potential() - S("V") * sp.cos(th) * (r + S("a") ** 2 / r), r))})(
          ff.Field.from_stream_function("V*sin(theta)*(r - a**2/r)", coords="cyl")), ref=lambda: {"phi": 1.0}),
    P("10-70", "transition onset & fully turbulent locations", "EFE (Re_x)",
      lambda: {"x_cr_cm": 100 * 1e5 * air(30)["nu"] / 25.0, "x_turb_m": 3e6 * air(30)["nu"] / 25.0},
      {"x_cr_cm": 6.5, "x_turb_m": 2.0}, tol=0.04, note="book: '6 to 7 cm, 2 m' (Re_cr = 1×10⁵, Re_turb = 3×10⁶)"),
    P("10-71E", "Reynolds number on a fin (water 40 °F)", "EFE (Re_x)",
      lambda: {"Re": si("6 mph") * si("1.6 ft") / water("40 degF")["nu"]},
      ref=lambda: {"Re": 2.68224 * 0.48768 / (1.5435e-3 / 999.9)}, tol=0.01),
    P("10-72", "Reynolds number on a road sign", "EFE (Re_x)",
      lambda: {"Re": 5.0 * 0.45 / air(25)["nu"]}, ref=lambda: {"Re": 5 * 0.45 / (1.849e-5 / 1.184)}),
    P("10-75", "edge velocity from wall-pressure difference", "UEE.bernoulli",
      lambda: {"U2": math.sqrt(10.3 ** 2 - 2 * 2.44 / air(25)["rho"])}, {"U2": 10.0}, tol=0.015,
      note="adverse gradient (P2 > P1); √(U1² − 2ΔP/ρ) = 10.1 m/s"),
    P("10-80", "plate orientation: laminar drag ratio", "EFE.flat_plate",
      lambda: {"ratio": ef.flat_plate(2, 2, b=1, rho=1.2, mu=1.8e-4).FD / ef.flat_plate(2, 1, b=2, rho=1.2, mu=1.8e-4).FD},
      ref=lambda: {"ratio": 1 / math.sqrt(2)}, note="long side parallel to the flow gives 29 % less drag"),
    P("10-82", "centre-line acceleration in a round laminar tunnel", "EFE.boundary_layer",
      lambda: (lambda d: {"pct": 100 * ((0.2 / (0.2 - d)) ** 2 - 1)})(ef.boundary_layer(0.6, 2.0, air(20)["nu"]).delta_star),
      {"pct": 4.0}, tol=0.1, note="book: 'approx. 4 %'"),
    P("10-83", "same with a square test section", "EFE.boundary_layer",
      lambda: (lambda d: {"pct": 100 * ((0.4 / (0.4 - 2 * d)) ** 2 - 1)})(ef.boundary_layer(0.6, 2.0, air(20)["nu"]).delta_star),
      ref=lambda: (lambda d: {"pct": 100 * ((0.4 / (0.4 - 2 * d)) ** 2 - 1)})(1.72 * 0.6 / math.sqrt(2 * 0.6 / air(20)["nu"]))),
    P("10-85E", "hot-wire tunnel centre-line acceleration (US)", "EFE.boundary_layer",
      lambda: (lambda d: {"pct": 100 * ((si("3 in") / (si("3 in") - d)) ** 2 - 1)})(
          ef.boundary_layer("10 in", "5 ft/s", air("70 degF")["nu"]).delta_star),
      ref=lambda: (lambda nu: (lambda d: {"pct": 100 * ((0.0762 / (0.0762 - d)) ** 2 - 1)})(
          1.72 * 0.254 / math.sqrt(1.524 * 0.254 / nu)))(air("70 degF")["nu"])),
    P("10-86E", "plate boundary-layer regime (US)", "EFE (Re_x)",
      lambda: {"Re": si("15.5 ft/s") * si("10.6 ft") / air("70 degF")["nu"]},
      ref=lambda: {"Re": 4.7244 * 3.23088 / air("70 degF")["nu"]}, note="Re ≈ 1.0×10⁶ → transitional"),
    P("10-92", "linear profile: δ*/δ and θ/δ", "EFE.integral_bl", lambda: (lambda r_: {"ds": r_.ds, "th": r_.th})(ef.integral_bl("eta")),
      {"ds": 0.500, "th": 0.167}, tol=0.003),
    P("10-93", "linear profile: δ/x from Kármán integral", "EFE.integral_bl", lambda: {"C": ef.integral_bl("eta").delta_coeff},
      ref=lambda: {"C": math.sqrt(12)}, note="3.46/√Re_x vs Blasius 4.91/√Re_x"),
    P("10-95", "sine profile: δ*/δ and θ/δ", "EFE.integral_bl",
      lambda: (lambda r_: {"ds": r_.ds, "th": r_.th})(ef.integral_bl("sin(pi*eta/2)")),
      ref=lambda: {"ds": 1 - 2 / math.pi, "th": (4 - math.pi) / (2 * math.pi)}),
    P("10-96", "sine profile: δ/x", "EFE.integral_bl", lambda: {"C": ef.integral_bl("sin(pi*eta/2)").delta_coeff},
      ref=lambda: {"C": math.sqrt(math.pi / ((4 - math.pi) / (2 * math.pi)))}),
    P("10-97", "shape factor: laminar (Blasius) vs turbulent (1/7)", "EFE.boundary_layer / integral_bl",
      lambda: {"H_lam": ef.boundary_layer(1, 1, 1e-5).H, "H_tur": ef.integral_bl("eta**(1/7)", laminar=False, cf_coeff=0.059, cf_exp=-0.2).H},
      {"H_lam": 2.59, "H_tur": 1.29}, tol=0.01, note="book: 2.59 and 1.25–1.30"),
    P("10-98", "minimum shape factor (infinitely thin layer)", "EFE.integral_bl",
      lambda: {"H": ef.integral_bl("eta**(1/200)").H}, ref=lambda: {"H": 1.0}, tol=0.02,
      note="u/U = η^n with n → 0 (layer of vanishing thickness): H = 2n + 1 → 1"),
    P("10-100", "turbulent δ/x from C_f = 0.059Re^−1/5 and θ ≈ 0.097δ", "EFE.integral_bl",
      lambda: {"C": 0.059 / (2 * 0.097 * 0.8)}, ref=lambda: {"C": 0.38}, tol=0.005),
    P("10-102", "solid-body rotation: viscous term zero, vorticity 2ω", "FFE.Field",
      lambda: (lambda f: {"zeta": eq0(f.vorticity()[2] - 2 * S("omega")),
                          "visc": eq0(sp.diff(r * sp.diff(f.v, r), r) / r - f.v / r ** 2)})(ff.Field("0", "omega*r", coords="cyl")),
      {"zeta": 1.0, "visc": 1.0}),
    P("10-103", "solid-body rotation: viscous stresses vanish", "FFE.Field (cylindrical tensor)",
      lambda: {"ok": float(all(sp.simplify(c) == 0 for c in ff.Field("0", "omega*r", coords="cyl").strain_rate()))},
      ref=lambda: {"ok": 1.0}),
    P("10-105", "line vortex: nonzero shear stress although ∇²V-term = 0", "FFE.Field (cylindrical tensor)",
      lambda: {"ok": eq0(2 * S("mu") * ff.Field("0", "G/(2*pi*r)", coords="cyl").strain_rate()[0, 1] + S("mu") * S("G") / (sp.pi * r ** 2))},
      ref=lambda: {"ok": 1.0}, note="τ_rθ = −μΓ/(πr²)"),
    *[RFI(i, "qualitative / truncated", TR) for i in ("10-9", "10-10", "10-11", "10-14", "10-15", "10-18", "10-19", "10-20",
                                                      "10-23", "10-25", "10-26", "10-27", "10-32", "10-33", "10-34", "10-35",
                                                      "10-40", "10-41", "10-47", "10-48", "10-50", "10-51", "10-53", "10-55",
                                                      "10-58", "10-61", "10-64", "10-73E", "10-74", "10-76", "10-77", "10-79E",
                                                      "10-81", "10-84", "10-87", "10-104", "10-106", "10-107")],
]
