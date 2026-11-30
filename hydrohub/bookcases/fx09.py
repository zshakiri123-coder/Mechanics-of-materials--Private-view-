"""Chapter 9 items completed from the PDF pages (stream-function figures, truncated statements)."""
import math
import sympy as sp
from scipy import integrate
from . import P, CON, RFI
from ..engines import flow_field as ff
from ..engines.dimensional import dims, dmul

x, y, z, r, th = ff.x, ff.y, ff.z, ff.r, ff.th
S = lambda n: sp.Symbol(n, positive=True)
same = lambda a_, b_: float(sp.simplify(sp.sympify(str(a_)) - sp.sympify(str(b_))) == 0)
xi = sp.Symbol("xi", real=True)


def _p9_21():
    X, Y = sp.symbols("x y")
    u = 300 + (100 - 300) * X / 2.0; rh = 0.85 + (1.2 - 0.85) * X / 2.0
    v = -Y * sp.diff(rh * u, X) / rh
    fu, fv = sp.lambdify(X, u), sp.lambdify((X, Y), v)
    yt = integrate.solve_ivp(lambda s, yy: [fv(s, yy[0]) / fu(s)], (0, 2.0), [0.80], rtol=1e-11, atol=1e-13).y[0, -1]
    return {"h2": yt, "psi_top": float((rh * u * Y).subs({X: 0, Y: 0.8}))}


CASES = [
    P("Ex 9-8", "velocity components from ψ = ax³ + by + cx", "FFE.from_stream_function",
      lambda: (lambda f: {"u": same(f.u, "b"), "v": same(f.v, "-3*a*x**2 - c"), "div": float(sp.simplify(f.divergence()) == 0)})(
          ff.Field.from_stream_function("a*x**3 + b*y + c*x")), {"u": 1.0, "v": 1.0, "div": 1.0}),
    P("Ex 9-11", "flow through a suction slot from streamline values", "stream function (Δψ)",
      lambda: {"Q": 2.0 * (1.0 - 0.0), "VA": (1.8 - 1.6) / 0.21}, {"Q": 2.0, "VA": 0.95}, tol=0.005,
      note="ψ_dividing = 1.0 m²/s, w = 2 m; d = 0.21 m between ψ = 1.6 and 1.8 (Fig. 9-25)"),
    P("9-7", "Taylor series of eˣ about 0 with dx = −0.1", "SYM (series)",
      lambda: (lambda s: {"est": s, "err": abs(s - math.exp(-0.1))})(float(sp.series(sp.exp(x), x, 0, 4).removeO().subs(x, -0.1))),
      ref=lambda: {"est": 1 - 0.1 + 0.005 - 0.1 ** 3 / 6, "err": abs(1 - 0.1 + 0.005 - 0.1 ** 3 / 6 - math.exp(-0.1))}, tol=1e-6,
      note="≈ 5 significant digits"),
    P("9-8", "divergence of G = 2xz i − ½x² j − z² k", "FFE.divergence", lambda: {"div": float(ff.Field("2*x*z", "-x**2/2", "-z**2").divergence())},
      {"div": 0.0}, tol=1e-12, note="book answer 0 (sign of the z-term garbled in the text)"),
    P("9-21", "compressible diverging duct: half-height at section 2", "FFE + streamline ODE", lambda: {"h2": _p9_21()["h2"]},
      ref=lambda: {"h2": 0.85 * 300 * 0.80 / (1.2 * 100)}, tol=0.002, note="statement completed from the PDF: ρ 0.85 → 1.2, u 300 → 100 m/s"),
    P("9-43", "stream function of plane Poiseuille flow; value at the top wall", "FFE.stream_function",
      lambda: (lambda psi: {"top": same(psi.subs(y, S("h")), -S("h") ** 3 * S("G") / (12 * S("mu")))})(
          sp.integrate(sp.sympify("G/(2*mu)*(y**2 - h*y)", locals={"y": y, "G": S("G"), "mu": S("mu"), "h": S("h")}), (y, 0, y))),
      {"top": 1.0}, note="ψ(h) = −(h³/12μ) dP/dx"),
    P("9-46", "isokinetic sampling probe: flow rate and average speed", "stream function (Δψ)",
      lambda: {"Q": (0.150 - 0.105) * 0.052, "V": (0.150 - 0.105) / 0.0045}, {"Q": 0.00234, "V": 10.0}, tol=0.005),
    P("9-48", "free-stream speed from far-upstream streamline spacing", "stream function (Δψ)",
      lambda: {"V": (0.150 - 0.105) / 0.0058}, ref=lambda: {"V": 7.7586}, tol=1e-3),
    P("9-56", "branching duct: share of the flow in the upper branch", "stream function (Δψ)",
      lambda: {"pct": 100 * (4.15 - 2.80) / (4.15 - 2.03)}, {"pct": 63.7}, tol=0.002),
    P("9-57", "main-branch height from the average velocity", "stream function (Δψ)", lambda: {"h_cm": 100 * (4.15 - 2.03) / 11.4},
      ref=lambda: {"h_cm": 18.596}, tol=1e-3),
    P("9-66E", "air speed between two streamlines (US); water gives the same", "stream function (Δψ)",
      lambda: {"V_air": (0.45 - 0.32) / (2 / 12), "V_water": (0.45 - 0.32) / (2 / 12)}, {"V_air": 0.78, "V_water": 0.78}, tol=0.003),
    P("9-68", "compressible stream function of Example 9-2", "SYM",
      lambda: (lambda X, Y: (lambda u, rh: (lambda v: {"rho_u": float(sp.simplify(sp.diff(rh * u * Y, Y) - rh * u) == 0),
                                                       "rho_v": float(sp.simplify(-sp.diff(rh * u * Y, X) - rh * v) == 0)})(
          -Y * sp.diff(rh * u, X) / rh))(100 + 100 * X, 1.2 - 0.175 * X))(*sp.symbols("x y")), {"rho_u": 1.0, "rho_v": 1.0},
      note="ψ_ρ = ρuy"),
    P("9-69", "compressible stream function of 9-21: value at the top wall", "SYM", lambda: {"psi_top": _p9_21()["psi_top"]},
      ref=lambda: {"psi_top": 0.85 * 300 * 0.80}, note="kg/(m·s)"),
    P("9-85", "spiraling line vortex/sink: pressure field", "FFE.pressure_field (cylindrical)",
      lambda: {"ok": same(ff.Field("C/r", "K/r", "0", coords="cylindrical").pressure_field(), "-rho*(C**2 + K**2)/(2*r**2)")}, {"ok": 1.0}),
    P("9-92", "inner cylinder rotating, outer stationary: u_θ(r)", "FFE.fully_developed (swirl)",
      lambda: {"ok": same(ff.fully_developed(0, [(S("R_i"), S("w_i") * S("R_i")), (S("R_o"), 0)], geometry="swirl"),
                          S("w_i") * S("R_i") ** 2 * (S("R_o") ** 2 / r - r) / (S("R_o") ** 2 - S("R_i") ** 2))}, {"ok": 1.0}),
    P("9-115E", "wind-tunnel contraction: entrance speed and u_r(r, z) (US)", "FFE.divergence (cylindrical)",
      lambda: (lambda uz0: (lambda f: {"uz0": uz0, "div": float(sp.simplify(f.divergence()) == 0)})(
          ff.Field(f"-r/2*({120 - uz0})/3.0", "0", f"{uz0} + ({120 - uz0})*z/3.0", coords="cylindrical")))(120 * (1.5 / 5) ** 2),
      ref=lambda: {"uz0": 10.8, "div": 1.0}, note="u_r = −(r/2) du_z/dz"),
    P("9-116", "vacuum attachment stream function: dimensions and r*(ψ*, θ)", "SYM + DAE.dims",
      lambda: (lambda ps, t: (lambda rs: {"psi_dims": float(dmul(("m3/s", 1), ("m", -1)) == dims("m2/s")),
                                          "roundtrip": -math.atan(math.sin(2 * t) / (math.cos(2 * t) + 1 / rs ** 2))})(
          1 / math.sqrt(math.sin(2 * t) / math.tan(-ps) - math.cos(2 * t))))(-0.3, 0.4),
      {"psi_dims": 1.0, "roundtrip": -0.3}, tol=1e-9, note="1/r*² = sin2θ/tan(−ψ*) − cos2θ; checked at ψ* = −0.3, θ = 0.4"),
    P("9-118", "gravity-driven laminar flow down an inclined pipe: V", "FFE.fully_developed (axial)",
      lambda: (lambda u: {"ok": same(sp.integrate(2 * sp.pi * r * u, (r, 0, S("D") / 2)) / (sp.pi * S("D") ** 2 / 4),
                                     S("rho") * S("g") * S("D") ** 2 * S("dz") / (32 * S("mu") * S("L")))})(
          ff.fully_developed(-S("rho") * S("g") * S("dz") / (S("L") * S("mu")), [("regular",), (S("D") / 2, 0)], geometry="axial")),
      {"ok": 1.0}, note="V = ρgD²Δz/(32μL)"),
    *[CON(i, "qualitative", "sketch / discuss boundary conditions — no numeric outcome")
      for i in ("9-47", "9-63", "9-65", "9-78", "9-79", "9-80", "9-81", "9-114")],
    RFI("9-70", "streamline plot", "graphical estimate (arrow + speed scaled off the CFD picture); in the supplied PDF the "
        "statement places A between streamlines 1.65 and 1.66 while Fig. P9-70 labels the lines at A 1.70/1.71, so the "
        "intended spacing cannot be identified"),
    RFI("9-71", "streamline plot", "graphical estimate only: the speed at B must be scaled by eye from the line spacing in "
        "Fig. P9-71 (no printed answer, no numeric data to verify against)"),
]
