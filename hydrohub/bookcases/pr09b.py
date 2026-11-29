"""Chapter 9 — remaining examples and problems: exact parallel-flow solutions, transforms, symbolic checks."""
import math
import sympy as sp
from scipy import integrate
from . import P, RFI, CON, Case
from ..engines import flow_field as ff

x, y, z, t, r, th = ff.x, ff.y, ff.z, ff.t, ff.r, ff.th
S = lambda n: sp.Symbol(n, positive=True)
h, V, mu, rho, g, K, R = (S(n) for n in ("h", "V", "mu", "rho", "g", "K", "R"))
xi = sp.Symbol("xi", real=True)
ok = lambda e: float(sp.simplify(e) == 0)
same = lambda a_, b_: float(sp.simplify(sp.sympify(str(a_)) - sp.sympify(str(b_))) == 0)   # compare by symbol name


def _num(expr, **kw):
    return float(expr.subs({sp.Symbol(k, positive=True): v for k, v in kw.items()}).subs({xi: kw.get("xi", 0), r: kw.get("r", 1)}))


def _ex9_2():
    u1, u2, r1, r2, dx = 100, 300, 1.2, 0.85, 2.0
    X = sp.Symbol("x"); Y = sp.Symbol("y")
    u = u1 + (u2 - u1) * X / dx; rh = r1 + (r2 - r1) * X / dx
    v = sp.simplify(-Y * sp.diff(rh * u, X) / rh)            # compressible continuity with v(y = 0) = 0
    cont = sp.simplify(sp.diff(rh * u, X) + sp.diff(rh * v, Y))
    fu, fv = sp.lambdify(X, u), sp.lambdify((X, Y), v)
    yt = integrate.solve_ivp(lambda s, yy: [fv(s, yy[0]) / fu(s)], (0, dx), [2.0], rtol=1e-11, atol=1e-13).y[0, -1]
    return {"continuity_ok": float(cont == 0), "y_top_exit": yt}


def _two_fluid():
    h1, h2, m1, m2, ui = S("h1"), S("h2"), S("mu1"), S("mu2"), sp.Symbol("u_i")
    u1 = ff.fully_developed(0, [(0, 0), (h1, ui)])
    u2 = ff.fully_developed(0, [(h1, ui), (h1 + h2, V)])
    sol = sp.solve(sp.Eq(m1 * sp.diff(u1, xi), m2 * sp.diff(u2, xi)), ui)[0]
    return sp.simplify(sol)


def _small_gap():
    Ri, Ro, wi = 1.0, 1.001, 2.0
    u = ff.fully_developed(0, [(Ri, wi * Ri), (Ro, 0)], geometry="swirl")
    rm = 0.5 * (Ri + Ro)
    return float(u.subs(r, rm)) / (wi * Ri * 0.5)


CASES = [
    Case("Ex 9-1", 9, "example", "compressed air–fuel mixture: ρ(t) satisfies continuity", "FFE (compressible continuity)",
         lambda: (lambda Lb, Vp, r0: (lambda L: (lambda rh, v: {"ok": ok(sp.diff(rh, t) + sp.diff(rh * v, y))})(
             r0 * Lb / L, -Vp * y / L))(Lb - Vp * t))(S("L_b"), S("V_P"), S("rho_0")), {"ok": 1.0}, 0,
         note="ρ = ρ0 L_b/(L_b − V_P t) with linear v = −V_P y/L"),
    Case("Ex 9-2", 9, "example", "compressible converging duct: v(x,y) and top-wall height at exit", "FFE + streamline ODE",
         _ex9_2, {"continuity_ok": 1.0}, 0.002, ref=lambda: {"y_top_exit": 1.2 * 100 * 2.0 / (0.85 * 300)},
         note="exit height from mass conservation ρ1u1h1 = ρ2u2h2"),
    Case("Ex 9-3", 9, "example", "unsteady 2-D field is incompressible", "FFE.divergence",
         lambda: {"div": float(ff.Field("0.5 + 0.8*x", "1.5 + 2.5*sin(2*pi*t) - 0.8*y").divergence())}, {"div": 0.0}, 1e-12),
    CON("Ex 9-6", "volumetric strain rate = divergence (identity)", "definition identity; no numeric outcome", kind="example"),
    Case("Ex 9-14", 9, "example", "pressure field of a line vortex (cylindrical NS)", "FFE.pressure_field (cylindrical)",
         lambda: {"ok": same(ff.Field("0", "K/r", "0", coords="cylindrical").pressure_field(), -rho * K ** 2 / (2 * r ** 2))},
         {"ok": 1.0}, 0, note="P = C − ρK²/(2r²)"),
    Case("Ex 9-15", 9, "example", "Couette flow", "FFE.fully_developed",
         lambda: {"ok": ok(ff.fully_developed(0, [(0, 0), (h, V)]) - V * xi / h)}, {"ok": 1.0}, 0),
    Case("Ex 9-16", 9, "example", "Couette flow with an applied pressure gradient", "FFE.fully_developed",
         lambda: (lambda G: {"ok": ok(ff.fully_developed(G / mu, [(0, 0), (h, V)]) - (V * xi / h + G / (2 * mu) * (xi ** 2 - h * xi)))})(
             sp.Symbol("G", real=True)), {"ok": 1.0}, 0, note="G = ∂P/∂x"),
    Case("Ex 9-17", 9, "example", "oil film falling down a vertical wall", "FFE.fully_developed",
         lambda: {"ok": ok(ff.fully_developed(rho * g / mu, [(0, 0), (h, "slope", 0)]) - rho * g / (2 * mu) * (xi ** 2 - 2 * h * xi))},
         {"ok": 1.0}, 0, note="w = ρg/(2μ)(x² − 2hx) (downward, negative)"),
    Case("Ex 9-18", 9, "example", "Poiseuille flow in a round pipe: profile and flow rate", "FFE.fully_developed (axial)",
         lambda: (lambda G: (lambda u: {"u": ok(u - G / (4 * mu) * (r ** 2 - R ** 2)),
                                        "Q": ok(sp.integrate(2 * sp.pi * r * u, (r, 0, R)) + sp.pi * R ** 4 * G / (8 * mu))})(
             ff.fully_developed(G / mu, [("regular",), (R, 0)], geometry="axial")))(sp.Symbol("G", real=True)),
         {"u": 1.0, "Q": 1.0}, 0),
    Case("Ex 9-19", 9, "example", "sudden motion of an infinite plate (Stokes' first problem)", "SYM (PDE check)",
         lambda: (lambda nu: (lambda u: {"pde": ok(sp.diff(u, t) - nu * sp.diff(u, z, 2)), "wall": ok(u.subs(z, 0) - V)})(
             V * (1 - sp.erf(z / (2 * sp.sqrt(nu * t))))))(S("nu")), {"pde": 1.0, "wall": 1.0}, 0),
    RFI("Ex 9-8", "stream-function example", "velocity field and streamline values only in the figure", ),
    RFI("Ex 9-11", "flow rate from streamlines", "streamline values only in Fig. 9-25"),
    CON("Ex 9-10", "Hele-Shaw streamline spacing", "qualitative discussion", kind="example"),
    P("9-13", "cylindrical → Cartesian velocity transform", "FFE.cyl_to_cart",
      lambda: (lambda u, v: {"u": ok(u - (S("u_r") * sp.cos(th) - S("u_t") * sp.sin(th))), "v": ok(v - (S("u_r") * sp.sin(th) + S("u_t") * sp.cos(th)))})(
          *ff.cyl_to_cart(S("u_r"), S("u_t"), th)), {"u": 1.0, "v": 1.0}),
    P("9-14", "Cartesian → cylindrical velocity transform (round trip)", "FFE.cart_to_cyl",
      lambda: (lambda ur, ut: {"ok": ok(ur - S("u_r")) * ok(ut - S("u_t"))})(*ff.cart_to_cyl(*ff.cyl_to_cart(S("u_r"), S("u_t"), th), th)),
      {"ok": 1.0}),
    P("9-18E", "LDV data: cylindrical → Cartesian (US)", "FFE.cyl_to_cart",
      lambda: (lambda uv: {"x_ft": 6.2 / 12 * math.cos(math.radians(30)), "y_ft": 6.2 / 12 * math.sin(math.radians(30)),
                           "u": uv[0], "v": uv[1]})(ff.cyl_to_cart(1.37, 3.82, math.radians(30))),
      ref=lambda: {"x_ft": 0.44744, "y_ft": 0.25833, "u": 1.37 * 0.8660254 - 3.82 * 0.5, "v": 1.37 * 0.5 + 3.82 * 0.8660254}, tol=1e-4),
    P("9-22", "Example 9-1 via ρ = m/V (no continuity)", "SYM",
      lambda: (lambda Lb, Vp, r0, A: {"ok": ok(r0 * Lb * A / (A * (Lb - Vp * t)) - r0 * Lb / (Lb - Vp * t))})(
          S("L_b"), S("V_P"), S("rho_0"), S("A")), {"ok": 1.0}, note="mass ρ0 A L_b fixed, volume A(L_b − V_P t)"),
    P("9-50E", "stream function for u = ax² + bxy", "FFE.missing_component + stream_function",
      lambda: (lambda f: {"ok": same(f.stream_function(), S("a") * x ** 2 * y + S("b") * x * y ** 2 / 2)})(
          ff.Field("a*x**2 + b*x*y", str(ff.Field("a*x**2 + b*x*y").missing_component("v")))), {"ok": 1.0},
      note="v = −2axy − by²/2 with v(y = 0) = 0; ψ = 0 on the x-axis"),
    P("9-87", "fluid falling between two vertical walls", "FFE.fully_developed",
      lambda: (lambda w: {"w": ok(w - rho * g / (2 * mu) * (xi ** 2 - h * xi)), "Q": ok(sp.integrate(w, (xi, 0, h)) + rho * g * h ** 3 / (12 * mu))})(
          ff.fully_developed(rho * g / mu, [(0, 0), (h, 0)])), {"w": 1.0, "Q": 1.0}),
    P("9-89", "film down an inclined wall; reduces to Ex 9-17 at α = 90°", "FFE.fully_developed",
      lambda: (lambda a: (lambda u: {"ok": ok(u - rho * g * sp.sin(a) / (2 * mu) * (2 * h * xi - xi ** 2)),
                                     "vertical": ok(u.subs(a, sp.pi / 2) + rho * g / (2 * mu) * (xi ** 2 - 2 * h * xi))})(
          ff.fully_developed(-rho * g * sp.sin(a) / mu, [(0, 0), (h, "slope", 0)])))(S("alpha")), {"ok": 1.0, "vertical": 1.0},
      note="u_s downslope; hydrostatic P = P_atm − ρg cos α (n − h)"),
    P("9-93", "rotating cylinders: small-gap and infinite-outer limits", "FFE.fully_developed (swirl)",
      lambda: {"midgap_ratio": _small_gap(),
               "vortex": ok(sp.limit(ff.fully_developed(0, [(S("R_i"), S("w_i") * S("R_i")), (S("R_o"), 0)], geometry="swirl"),
                                     S("R_o"), sp.oo) - S("w_i") * S("R_i") ** 2 / r)},
      ref=lambda: {"midgap_ratio": 1.0, "vortex": 1.0}, tol=1e-3, note="(a) linear Couette profile; (b) u_θ = ω_i R_i²/r"),
    P("9-96", "Poiseuille flow in an annulus", "FFE.fully_developed (axial)",
      lambda: {"u": _num(ff.fully_developed(sp.Symbol("G", real=True) / mu, [(S("R_i"), 0), (S("R_o"), 0)], geometry="axial"),
                         R_i=0.01, R_o=0.03, mu=1e-3, r=0.02) if False else float(
          ff.fully_developed(sp.Symbol("G", real=True) / mu, [(S("R_i"), 0), (S("R_o"), 0)], geometry="axial").subs(
              {S("R_i"): 0.01, S("R_o"): 0.03, mu: 1e-3, sp.Symbol("G", real=True): -100, r: 0.02}))},
      ref=lambda: {"u": -100 / (4e-3) * (0.02 ** 2 - 0.03 ** 2 + (0.03 ** 2 - 0.01 ** 2) * math.log(0.03 / 0.02) / math.log(3))},
      note="checked at R_i = 1 cm, R_o = 3 cm, ∂P/∂x = −100 Pa/m, μ = 1 mPa·s, r = 2 cm"),
    P("9-99", "two immiscible fluids in Couette flow: interface velocity", "FFE.fully_developed ×2 + shear match",
      lambda: {"ok": ok(_two_fluid() - V * S("mu2") * S("h1") / (S("mu1") * S("h2") + S("mu2") * S("h1")))}, {"ok": 1.0},
      note="fluid 1 (thickness h1) on the stationary plate; gravity only adds hydrostatic pressure"),
    P("9-106", "Example 9-17 with the wall moving upward at V", "FFE.fully_developed",
      lambda: (lambda w: {"ok": ok(w - (V + rho * g / (2 * mu) * (xi ** 2 - 2 * h * xi))), "V0": ok(w.subs(V, 0) - rho * g / (2 * mu) * (xi ** 2 - 2 * h * xi))})(
          ff.fully_developed(rho * g / mu, [(0, V), (h, "slope", 0)])), {"ok": 1.0, "V0": 1.0}),
    P("9-110", "rigid-body acceleration from Navier–Stokes", "FFE.pressure_field",
      lambda: {"ok": same(ff.Field("a*t", "0", "0").pressure_field(g_vec=(0, 0, -sp.Symbol("g"))), rho * (-S("a") * x - g * z))}, {"ok": 1.0},
      note="∇P = ρ(g − a): viscous term vanishes for rigid motion"),
    P("9-119", "oil-film thickness under a sliding block", "FFE.fully_developed (Couette)",
      lambda: (lambda u: {"ok": ok(sp.solve(sp.Eq(S("W") * sp.sin(S("alpha")), mu * sp.diff(u, xi) * S("A")), h)[0] -
                                   mu * V * S("A") / (S("W") * sp.sin(S("alpha"))))})(ff.fully_developed(0, [(0, 0), (h, V)])), {"ok": 1.0},
      note="h = μVA/(W sin α)"),
    RFI("9-7", "Taylor series of eˣ", "expansion point and step truncated in the PDF text"),
    RFI("9-21", "compressible diverging duct", "density at section 2 truncated in the PDF text"),
    RFI("9-69", "compressible stream function", "depends on Prob. 9-21 (truncated)"),
    RFI("9-85", "spiraling vortex/sink", "statement truncated in the PDF text"),
    RFI("9-115E", "axisymmetric contraction", "entrance/exit diameters truncated in the PDF text"),
    RFI("9-116", "vacuum-attachment stream function", "statement truncated in the PDF text"),
    *[RFI(i, "figure-dependent", "stream-function values / geometry only in the figure") for i in ("9-56", "9-57", "9-70", "9-71")],
    *[CON(i, "qualitative", "explain / sketch / discuss — no numeric outcome") for i in ("9-11", "9-24", "9-42E", "9-55", "9-108", "9-113")],
]
