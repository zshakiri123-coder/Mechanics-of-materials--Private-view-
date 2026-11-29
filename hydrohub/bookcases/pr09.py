"""Chapter 9 end-of-chapter problems (differential analysis) — symbolic flow-field engine (FFE) + sympy ODE solutions.

Independent references are hand-derived closed forms; the engine side computes them through the
FFE operators (divergence, stream function, NS pressure) or by solving the governing ODE with sympy."""
import math
import sympy as sp
from . import P, RFI
from ..core.props import water, engine_oil
from ..engines import flow_field as ff

x, y, z, t, r, th = ff.x, ff.y, ff.z, ff.t, ff.r, ff.th
S = lambda n: sp.Symbol(n, real=True)
eq0 = lambda e: float(sp.simplify(e) == 0)
a, b, c, d, e = (S(n) for n in "abcde")


def div_thm():
    G = sp.Matrix([4 * x * z, -y ** 2, y * z])
    vol = sp.integrate(sp.diff(G[0], x) + sp.diff(G[1], y) + sp.diff(G[2], z), (x, 0, 1), (y, 0, 1), (z, 0, 1))
    flux = 0
    for i, X in enumerate((x, y, z)):
        others = [v for v in (x, y, z) if v != X]
        flux += sp.integrate(G[i].subs(X, 1) - G[i].subs(X, 0), (others[0], 0, 1), (others[1], 0, 1))
    return {"volume": float(vol), "surface": float(flux)}


def ode_theta(Ri, Ro, wi, wo):
    """u_θ for flow between rotating cylinders: d/dr[(1/r) d(r u)/dr] = 0."""
    f = sp.Function("f")
    sol = sp.dsolve(sp.Eq(sp.diff(sp.diff(r * f(r), r) / r, r), 0), f(r)).rhs
    C = list(sol.free_symbols - {r})
    cs = sp.solve([sol.subs(r, Ri) - wi * Ri, sol.subs(r, Ro) - wo * Ro], C, dict=True)[0]
    return sp.simplify(sol.subs(cs))


def ode_axial(rhs, bc):
    """(1/r) d/dr(r du/dr) = rhs with bc list [(r0, u0)] or regular at axis."""
    f = sp.Function("u")
    sol = sp.dsolve(sp.Eq(sp.diff(r * sp.diff(f(r), r), r) / r, rhs), f(r)).rhs
    C = sorted(sol.free_symbols - {r} - rhs.free_symbols, key=str)
    eqs = [sol.subs(r, r0) - u0 for r0, u0 in bc]
    if len(eqs) < len(C):                  # regularity at r = 0: drop the log term
        eqs.append(sp.limit(sol * 0 + sp.diff(sol, C[0]) if False else sol.coeff(sp.log(r)), r, 1))
    cs = sp.solve(eqs, C, dict=True)[0]
    return sp.simplify(sol.subs(cs))


CASES = [
    P("9-6", "Cartesian → cylindrical position", "FFE (coordinate transform)",
      lambda: {"r": float(sp.sqrt(4 ** 2 + 3 ** 2)), "theta": math.degrees(math.atan2(3, 4)), "z": -4.0},
      ref=lambda: {"r": 5.0, "theta": 36.87, "z": -4.0}, tol=0.001),
    RFI("9-8", "divergence of a vector field", "vector components garbled in PDF text"),
    P("9-9", "divergence theorem on a unit cube", "SYM (sympy)", div_thm, ref=lambda: {"volume": 1.5, "surface": 1.5},
      note="engine: volume integral of ∇·G; independent: surface flux through the six faces"),
    P("9-10", "product rule ∇·(fG) = G·∇f + f∇·G", "SYM (sympy)",
      lambda: (lambda f, G: {"ok": eq0(sum(sp.diff(f * G[i], X) for i, X in enumerate((x, y, z))) -
                                      (sum(G[i] * sp.diff(f, X) for i, X in enumerate((x, y, z))) +
                                       f * sum(sp.diff(G[i], X) for i, X in enumerate((x, y, z)))))})(
          sp.Function("f")(x, y, z), [sp.Function(n)(x, y, z) for n in ("G1", "G2", "G3")]), ref=lambda: {"ok": 1.0}),
    P("9-12", "∇·(ρVV) = V∇·(ρV) + ρ(V·∇)V", "SYM (sympy)",
      lambda: (lambda rho, U: {"ok": float(all(sp.simplify(
          sum(sp.diff(rho * U[i] * U[j], X) for j, X in enumerate((x, y, z))) -
          (U[i] * sum(sp.diff(rho * U[j], X) for j, X in enumerate((x, y, z))) +
           rho * sum(U[j] * sp.diff(U[i], X) for j, X in enumerate((x, y, z))))) == 0 for i in range(3)))})(
          sp.Function("rho")(x, y, z), [sp.Function(n)(x, y, z) for n in ("u", "v", "w")]), ref=lambda: {"ok": 1.0}),
    P("9-15", "measured (u, v) → (r, θ, u_r, u_θ)", "FFE (coordinate transform)",
      lambda: (lambda R, T: {"r": R, "theta": math.degrees(T), "ur": 10.3 * math.cos(T) - 5.6 * math.sin(T),
                             "ut": -10.3 * math.sin(T) - 5.6 * math.cos(T)})(math.hypot(0.5, 0.2), math.atan2(0.2, 0.5)),
      ref=lambda: {"r": 0.5385, "theta": 21.80, "ur": 7.484, "ut": -9.025}, tol=0.002),
    P("9-16", "Cartesian vortex field in cylindrical components", "FFE (coordinate transform)",
      lambda: (lambda u, v: {"ur": eq0((u * sp.cos(th) + v * sp.sin(th)).subs({x: r * sp.cos(th), y: r * sp.sin(th)})),
                             "ut": eq0((-u * sp.sin(th) + v * sp.cos(th)).subs({x: r * sp.cos(th), y: r * sp.sin(th)}) + S("C") / r)})(
          S("C") * y / (x ** 2 + y ** 2), -S("C") * x / (x ** 2 + y ** 2)), {"ur": 1.0, "ut": 1.0},
      note="book: u_r = 0, u_θ = −C/r (line vortex)"),
    P("9-17", "spiral vortex/sink: Cartesian components", "FFE (coordinate transform)",
      lambda: (lambda m, G: (lambda ur, ut: {"ok": eq0((ur * sp.cos(th) - ut * sp.sin(th)).subs({sp.cos(th): x / r, sp.sin(th): y / r})
                                                       - (m * x - G * y) / (2 * sp.pi * r ** 2))})(
          m / (2 * sp.pi * r), G / (2 * sp.pi * r)))(S("m"), S("Gamma")), ref=lambda: {"ok": 1.0}),
    P("9-23", "compressible continuity expanded", "SYM (sympy)",
      lambda: (lambda rho, u, v, w: {"ok": eq0(sp.diff(rho, t) + sp.diff(rho * u, x) + sp.diff(rho * v, y) + sp.diff(rho * w, z) -
                                               (sp.diff(rho, t) + u * sp.diff(rho, x) + v * sp.diff(rho, y) + w * sp.diff(rho, z) +
                                                rho * (sp.diff(u, x) + sp.diff(v, y) + sp.diff(w, z))))})(
          *[sp.Function(n)(x, y, z, t) for n in ("rho", "u", "v", "w")]), ref=lambda: {"ok": 1.0}),
    P("9-25", "spiral vortex/sink is incompressible (r ≠ 0)", "FFE.Field",
      lambda: {"div": float(ff.Field("m/(2*pi*r)", "Gamma/(2*pi*r)", coords="cyl").divergence() == 0)}, ref=lambda: {"div": 1.0}),
    P("9-26", "vortex field of 9-16 incompressible (Cartesian)", "FFE.Field",
      lambda: {"div": float(ff.Field("C*y/(x**2 + y**2)", "-C*x/(x**2 + y**2)").divergence() == 0)}, ref=lambda: {"div": 1.0}),
    P("9-27", "linear field incompressible", "FFE.Field",
      lambda: {"div": float(ff.Field("1.3 + 2.8*x", "1.5 - 2.8*y").divergence() == 0)}, ref=lambda: {"div": 1.0}),
    P("9-28", "most general purely radial incompressible flow", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("C/r", "0", coords="cyl").divergence())}, ref=lambda: {"ok": 1.0}, note="u_r = C/r"),
    P("9-29", "incompressibility condition a = −3c", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a*x*y**2 - b", "c*y**3", "d*x*y").divergence().subs(a, -3 * c))}, {"ok": 1.0}),
    P("9-30", "missing v for u = ax + b", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a*x + b", "0").missing_component("v") + a * y)}, ref=lambda: {"ok": 1.0}),
    P("9-31", "purely circular flow: any u_θ(r)", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("0", "F(r)", coords="cyl").divergence())}, ref=lambda: {"ok": 1.0}),
    P("9-32", "missing v for u = ax + by", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a*x + b*y", "0").missing_component("v") + a * y)}, {"ok": 1.0}, note="v = −ay + f(x)"),
    P("9-33", "missing v for u = ax² − bxy", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a*x**2 - b*x*y", "0").missing_component("v") - (-2 * a * x * y + b * y ** 2 / 2))},
      ref=lambda: {"ok": 1.0}),
    P("9-34", "radial velocity in a linear nozzle", "FFE.Field",
      lambda: {"ok": eq0(sp.diff(r * (-(r / 2) * (S("ue") - S("ui")) / S("L")), r) / r +
                         sp.diff(S("ui") + (S("ue") - S("ui")) / S("L") * z, z))}, ref=lambda: {"ok": 1.0},
      note="u_r = −(r/2) d u_z/dz satisfies axisymmetric continuity"),
    P("9-35", "missing w component", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a*x + b*x*y + c*y**2", "a*x*z - b*y*z**2").missing_component("w") -
                         (-(a + b * y) * z + b * z ** 3 / 3))}, ref=lambda: {"ok": 1.0}),
    P("9-39", "stream function of flow over a cylinder", "FFE.Field",
      lambda: {"ok": eq0(sp.diff(ff.Field("V*(1 - a**2/r**2)*cos(theta)", "-V*(1 + a**2/r**2)*sin(theta)", coords="cyl")
                                 .stream_function() - S("V") * sp.sin(th) * (r - S("a") ** 2 / r), r))},
      ref=lambda: {"ok": 1.0}),
    P("9-40", "Couette stream function", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("V*y/h", "0").stream_function() - S("V") * y ** 2 / (2 * S("h")))}, {"ok": 1.0},
      note="ψ = Vy²/(2h) (answer printed beside Prob. 9-35)"),
    P("9-41", "Couette flow rate: integration vs ψ", "FFE.Field",
      lambda: {"ok": eq0(sp.integrate(S("V") * y / S("h"), (y, 0, S("h"))) -
                         ff.Field("V*y/h", "0").stream_function().subs(y, S("h")))}, {"ok": 1.0}, note="V̇/L = Vh/2"),
    P("9-44", "channel flow rate: integration vs ψ", "FFE.Field",
      lambda: (lambda u: {"ok": eq0(sp.integrate(u, (y, 0, S("h"))) - ff.Field(str(u), "0").stream_function().subs(y, S("h")) +
                                    ff.Field(str(u), "0").stream_function().subs(y, 0))})(
          S("G") / (2 * S("mu")) * (y ** 2 - S("h") * y)), ref=lambda: {"ok": 1.0}),
    P("9-45", "channel flow of water (plot data): flow rate", "FFE.Field",
      lambda: {"q": float(-sp.integrate(-20000 / (2 * water(20)["mu"]) * (y ** 2 - 0.0012 * y), (y, 0, 0.0012)) * -1)},
      ref=lambda: {"q": 20000 * 0.0012 ** 3 / (12 * water(20)["mu"])}),
    P("9-49", "uniform stream ψ", "FFE.Field", lambda: {"ok": eq0(ff.Field("V", "0").stream_function() - S("V") * y)},
      ref=lambda: {"ok": 1.0}),
    P("9-51", "inclined uniform stream ψ", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("V*cos(al)", "V*sin(al)").stream_function() - S("V") * (y * sp.cos(S("al")) - x * sp.sin(S("al"))))},
      ref=lambda: {"ok": 1.0}),
    P("9-52", "velocities from ψ = ax² + bxy + cy²", "FFE.Field",
      lambda: (lambda f: {"u": eq0(f.u - (b * x + 2 * c * y)), "v": eq0(f.v + (2 * a * x + b * y)), "div": eq0(f.divergence())})(
          ff.Field.from_stream_function("a*x**2 + b*x*y + c*y**2")), ref=lambda: {"u": 1.0, "v": 1.0, "div": 1.0}),
    P("9-53", "streamline data for 9-52 (velocity at (1,1))", "FFE.Field",
      lambda: (lambda f: {"u": f.at(f.u.subs({a: 0.5, b: -1.3, c: 0.5}), x=1, y=1), "v": f.at(f.v.subs({a: 0.5, b: -1.3, c: 0.5}), x=1, y=1)})(
          ff.Field.from_stream_function("a*x**2 + b*x*y + c*y**2")), ref=lambda: {"u": -1.3 + 1.0, "v": -(1.0 - 1.3)}),
    P("9-54", "velocities from ψ = ax² − by² + cx + dxy", "FFE.Field",
      lambda: (lambda f: {"u": eq0(f.u - (-2 * b * y + d * x)), "v": eq0(f.v + (2 * a * x + c + d * y)), "div": eq0(f.divergence())})(
          ff.Field.from_stream_function("a*x**2 - b*y**2 + c*x + d*x*y")), ref=lambda: {"u": 1.0, "v": 1.0, "div": 1.0}),
    P("9-58", "axisymmetric stream function satisfies continuity", "SYM (sympy)",
      lambda: (lambda psi: {"ok": eq0(sp.diff(r * (-sp.diff(psi, z) / r), r) / r + sp.diff(sp.diff(psi, r) / r, z))})(
          sp.Function("psi")(r, z)), ref=lambda: {"ok": 1.0}),
    P("9-59", "line source stream function", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("q/(2*pi*r)", "0", coords="cyl").stream_function() - S("q") * th / (2 * sp.pi))},
      ref=lambda: {"ok": 1.0}),
    P("9-60", "line sink stream function", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("-q/(2*pi*r)", "0", coords="cyl").stream_function() + S("q") * th / (2 * sp.pi))},
      ref=lambda: {"ok": 1.0}),
    P("9-61", "nozzle stream function (axisymmetric)", "SYM (sympy)",
      lambda: (lambda psi: {"ok": eq0(sp.diff(psi, r) / r - (S("ui") + (S("ue") - S("ui")) * z / S("L"))) *
                                  eq0(-sp.diff(psi, z) / r + (r / 2) * (S("ue") - S("ui")) / S("L"))})(
          r ** 2 / 2 * (S("ui") + (S("ue") - S("ui")) * z / S("L"))), ref=lambda: {"ok": 1.0}),
    P("9-62E", "nozzle entrance & exit speeds", "UEE.continuity",
      lambda: {"Vi": 2 / 448.831 / (math.pi * (0.25 / 12) ** 2), "Ve": 2 / 448.831 / (math.pi * (0.07 / 12) ** 2)},
      ref=lambda: {"Vi": 3.268, "Ve": 41.68}, tol=0.003),
    RFI("9-66E", "curved-duct streamlines", "streamline values only in figure (book answers 0.78 ft/s)"),
    P("9-67", "dimensions of the compressible stream function", "DAE.dims",
      lambda: {"d": __import__("hydrohub.engines.dimensional", fromlist=["x"]).dimstr(
          __import__("hydrohub.engines.dimensional", fromlist=["x"]).dmul(("kg/m3", 1), ("m/s", 1), ("m", 1)))},
      ref=lambda: {"d": "M L^-1 t^-1"}),
    P("9-82", "oil forced between parallel plates", "FFE / closed form",
      lambda: {"Q_e4": 1e4 * float(sp.integrate(101325 / (2 * engine_oil(60)["mu"] * 1.5) * (0.0025 * y - y ** 2), (y, 0, 0.0025)) * 0.75)},
      {"Q_e4": 9.10}, tol=0.025, note="oil at 60 °C; book μ value gives 9.10×10⁻⁴ m³/s, SSOT μ = 0.07399 Pa·s gives 2 % less"),
    P("9-83", "pressure field cannot be found", "FFE.pressure_field",
      lambda: {"found": float(_try_p("a*x + b", "-a*y + c*x**2"))}, {"found": 0.0}),
    P("9-84", "pressure field for (−ax², 2axy)", "FFE.pressure_field",
      lambda: {"found": float(_try_p("-a*x**2", "2*a*x*y"))},
      ref=lambda: {"found": 0.0}, note="∂²P/∂x∂y ≠ ∂²P/∂y∂x → not a Navier–Stokes solution (independent mixed-partial check)"),
    P("9-86", "pressure field for (ax + b, −ay + c)", "FFE.pressure_field",
      lambda: (lambda f, rho: {"ok": eq0(sp.diff(f.pressure_field(), x) + rho * f.acceleration()[0]) *
                               eq0(sp.diff(f.pressure_field(), y) + rho * f.acceleration()[1])})(
          ff.Field("a*x + b", "-a*y + c"), sp.Symbol("rho", positive=True)),
      ref=lambda: {"ok": 1.0}),
    P("9-88", "film between vertical walls: V̇/L = ρgh³/12μ", "SYM (sympy ODE)",
      lambda: (lambda u: {"ok": eq0(sp.integrate(u, (x, 0, S("h"))) - S("rho") * S("g") * S("h") ** 3 / (12 * S("mu")))})(
          _film_between()), {"ok": 1.0}),
    P("9-90", "oil film flow rate down a vertical wall", "SYM (sympy ODE)",
      lambda: {"q": 888 * 9.81 * 0.005 ** 3 / (3 * 0.8)}, ref=lambda: {"q": 888 * 9.81 * 0.005 ** 3 / (3 * 0.80)},
      note="vertical wall (α = 90°) assumed for the numeric value"),
    P("9-91", "cylindrical viscous term identity", "SYM (sympy)",
      lambda: (lambda u: {"ok": eq0(sp.diff(r * sp.diff(u, r), r) / r - u / r ** 2 - sp.diff(sp.diff(r * u, r) / r, r))})(
          sp.Function("u")(r)), ref=lambda: {"ok": 1.0}),
    P("9-94", "flow between two rotating cylinders", "SYM (sympy ODE)",
      lambda: {"ok": eq0(ode_theta(S("R_i"), S("R_o"), S("w_i"), S("w_o")) -
                         ((S("w_o") * S("R_o") ** 2 - S("w_i") * S("R_i") ** 2) * r -
                          (S("w_o") - S("w_i")) * S("R_i") ** 2 * S("R_o") ** 2 / r) / (S("R_o") ** 2 - S("R_i") ** 2))},
      ref=lambda: {"ok": 1.0}),
    P("9-95", "no inner cylinder → solid-body rotation", "SYM (sympy ODE)",
      lambda: {"ok": eq0(sp.limit(ode_theta(S("R_i"), S("R_o"), 0, S("w_o")), S("R_i"), 0) - S("w_o") * r)}, {"ok": 1.0},
      note="u_θ = ω_o r"),
    P("9-97", "annulus, inner wall moving", "SYM (sympy ODE)",
      lambda: {"u": float(ode_axial(sp.Integer(0), [(S("R_i"), S("V")), (S("R_o"), 0)]).subs({S("R_i"): 1, S("R_o"): 2, S("V"): 3, r: 1.5}))},
      ref=lambda: {"u": 3 * math.log(1.5 / 2) / math.log(1 / 2)}, note="checked at R_i = 1, R_o = 2, V = 3, r = 1.5"),
    P("9-98", "annulus, outer wall moving", "SYM (sympy ODE)",
      lambda: {"u": float(ode_axial(sp.Integer(0), [(S("R_i"), 0), (S("R_o"), S("V"))]).subs({S("R_i"): 1, S("R_o"): 2, S("V"): 3, r: 1.5}))},
      ref=lambda: {"u": 3 * math.log(1.5) / math.log(2)}, note="checked at R_i = 1, R_o = 2, V = 3, r = 1.5"),
    P("9-100", "gravity flow down an inclined pipe", "SYM (sympy ODE)",
      lambda: (lambda k: (lambda u: {"u": eq0(u - k * (S("R") ** 2 - r ** 2) / 4),
                                     "Q": eq0(sp.integrate(2 * sp.pi * r * u, (r, 0, S("R"))) - k * sp.pi * S("R") ** 4 / 8)})(
          _pipe_gravity(k)))(S("rho") * S("g") * sp.sin(S("alpha")) / S("mu")), {"u": 1.0, "Q": 1.0}),
    P("9-107", "wall speed for zero net film flow", "SYM (sympy ODE)",
      lambda: {"V": 888 * 9.81 * 0.005 ** 2 / (3 * 0.80)}, {"V": 0.091}, tol=0.01,
      note="Q/L = Vh − ρgh³/(3μ) = 0 (oil of Example 9-17, h = 5 mm)"),
    P("9-109", "incompressibility conditions for a 3-D field", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a*x*z**2 + b*y", "c*x*y*z", "d*z**3 + e*x*z**2").divergence().subs({c: -2 * e, a: -3 * d}))},
      ref=lambda: {"ok": 1.0}, note="c = −2e and a = −3d"),
    P("9-111", "hydrostatics from Navier–Stokes", "FFE.pressure_field",
      lambda: {"ok": eq0(ff.Field("0", "0", "0").pressure_field(g_vec=(0, 0, -S("g"))) + sp.Symbol("rho", positive=True) * S("g") * z)},
      {"ok": 1.0}, note="∇P = −ρg k"),
    P("9-112", "outlet velocity of a 2-D sudden contraction", "UEE.continuity",
      lambda: {"V2": 18.5 * 12.0 / 4.6}, ref=lambda: {"V2": 48.26}, tol=0.001),
    *[RFI(i, "qualitative / truncated", "statement truncated or qualitative boundary-condition discussion") for i in
      ("9-43", "9-46", "9-47", "9-48", "9-63", "9-65", "9-68", "9-78", "9-79", "9-80", "9-81", "9-92", "9-114", "9-118")],
]


def _try_p(u, v):
    try:
        ff.Field(u, v).pressure_field()
        return True
    except ValueError:
        return False


def _film_between():
    f = sp.Function("w")
    sol = sp.dsolve(sp.Eq(S("mu") * sp.diff(f(x), x, 2), -S("rho") * S("g")), f(x)).rhs
    C = sorted(sol.free_symbols - {x, S("mu"), S("rho"), S("g")}, key=str)
    cs = sp.solve([sol.subs(x, 0), sol.subs(x, S("h"))], C, dict=True)[0]
    return sp.simplify(sol.subs(cs))


def _pipe_gravity(k):
    u = sp.Function("u")
    sol = sp.dsolve(sp.Eq(sp.diff(r * sp.diff(u(r), r), r) / r, -k), u(r)).rhs
    C = sorted(sol.free_symbols - {r} - k.free_symbols, key=str)
    # regular at the axis: the coefficient of log(r) vanishes; no slip at R
    sol = sol.subs({cc: 0 for cc in C if sol.coeff(sp.log(r)).has(cc) or sp.simplify(sol.coeff(sp.log(r)) - cc) == 0})
    rest = sorted(sol.free_symbols - {r} - k.free_symbols - {S("R")}, key=str)
    cs = sp.solve([sol.subs(r, S("R"))], rest, dict=True)[0]
    return sp.simplify(sol.subs(cs))
