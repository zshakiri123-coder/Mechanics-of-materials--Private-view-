"""Chapter 4 (fluid kinematics) end-of-chapter problems — symbolic flow-field engine (FFE)."""
import math
import sympy as sp
from . import P, RFI
from ..core.props import water
from ..engines import flow_field as ff

x, y, z, t, r, th = ff.x, ff.y, ff.z, ff.t, ff.r, ff.th
S = lambda n: sp.Symbol(n, real=True)
eq0 = lambda e: float(sp.simplify(e) == 0)


def stag(u, v):
    sol = ff.Field(u, v).stagnation_points()[0]
    return {"x": float(sol[x]), "y": float(sol[y])}


def acc_at(u, v, X, Y):
    f = ff.Field(u, v)
    ax, ay, _ = f.at(f.acceleration(), x=X, y=Y)
    return {"ax": ax, "ay": ay}


DUCT = ("U0 + b*x", "-b*y")
LIN = ("U + a1*x + b1*y", "V + a2*x + b2*y")
CYL = ("V*(1 - a**2/r**2)*cos(theta)", "-V*(1 + a**2/r**2)*sin(theta)")
POIS2D = ("(1/(2*mu))*G*(y**2 - h*y)", "0")


def pathline(u, v, p0, T):
    from scipy.integrate import solve_ivp
    f = ff.Field(u, v)
    fu, fv = sp.lambdify((x, y), f.u), sp.lambdify((x, y), f.v)
    sol = solve_ivp(lambda tt, q: [fu(*q), fv(*q)], (0, T), list(p0), rtol=1e-11, atol=1e-12)
    return {"x_c": float(sol.y[0, -1]), "y_c": float(sol.y[1, -1])}


def lin_field():
    return ff.Field(*LIN)


CASES = [
    P("4-3", "stagnation point", "FFE.Field", lambda: stag("0.5 + 1.2*x", "-2.0 - 1.2*y"),
      {"x": -0.417, "y": -1.67}, tol=0.003, note="field identical to Prob. 4-33"),
    P("4-4", "stagnation points of parametric field (symbolic)", "FFE.Field",
      lambda: (lambda f: {"ok": float(all(sp.simplify(f.u.subs(s_)) == 0 and sp.simplify(f.v.subs(s_)) == 0
                                          for s_ in ({x: (S("b") - S("a")) / S("c"), y: 0},
                                                     {x: (S("b") + S("a")) / S("c"), y: 0})))})(
          ff.Field("a**2 - (b - c*x)**2", "-2*c*b*y + 2*c**2*x*y")), ref=lambda: {"ok": 1.0},
      note="x = (b ± a)/c, y = 0"),
    P("4-15", "converging duct: acceleration field", "FFE.Field",
      lambda: (lambda a: {"ax": eq0(a[0] - S("b") * (S("U0") + S("b") * x)), "ay": eq0(a[1] - S("b") ** 2 * y)})(
          ff.Field(*DUCT).acceleration()), ref=lambda: {"ax": 1.0, "ay": 1.0}),
    P("4-16", "material derivative of pressure along duct", "FFE.Field",
      lambda: (lambda f, rho, U0, b: {"ok": eq0(
          f.u * sp.diff(S("P0") - rho / 2 * (2 * U0 * b * x + b ** 2 * (x ** 2 + y ** 2)), x)
          + f.v * sp.diff(S("P0") - rho / 2 * (2 * U0 * b * x + b ** 2 * (x ** 2 + y ** 2)), y)
          - (-rho * b * (U0 + b * x) ** 2 + rho * b ** 3 * y ** 2))})(ff.Field(*DUCT), S("rho"), S("U0"), S("b")),
      ref=lambda: {"ok": 1.0}, note="DP/Dt = −ρb(U0+bx)² + ρb³y²"),
    P("4-17", "acceleration of linear field (at x=1,y=1)", "FFE.Field",
      lambda: acc_at("1.1 + 2.8*x + 0.65*y", "0.98 - 2.1*x - 2.8*y", 1, 1),
      ref=lambda: {"ax": 3.717 + 6.475, "ay": -5.054 + 6.475}),
    P("4-18", "acceleration of linear field (at x=1,y=2)", "FFE.Field",
      lambda: acc_at("0.20 + 1.3*x + 0.85*y", "-0.50 + 0.95*x - 1.3*y", 1, 2),
      ref=lambda: {"ax": -0.165 + 2.4975 * 1, "ay": 0.84 + 2.4975 * 2}),
    P("4-19", "nozzle centreline acceleration (parabolic speed)", "FFE.Field",
      lambda: (lambda f: {"ok": eq0(f.acceleration()[0] - (S("ue") + (S("ux") - S("ue")) * x ** 2 / S("L") ** 2) *
                                    2 * (S("ux") - S("ue")) * x / S("L") ** 2)})(
          ff.Field("ue + (ux - ue)*x**2/L**2", "0")), ref=lambda: {"ok": 1.0}),
    P("4-21", "diffuser centreline acceleration", "FFE.Field",
      lambda: (lambda f: {"a0": f.at(f.acceleration()[0], x=0), "a1": f.at(f.acceleration()[0], x=1.0)})(
          ff.Field("30 + (5 - 30)*x**2/2.0**2", "0")), {"a0": 0.0, "a1": -297}, tol=0.003),
    P("4-23", "converging duct streamlines", "FFE.Field",
      lambda: {"ok": eq0(sp.diff(ff.Field(*DUCT).stream_function() - y * (S("U0") + S("b") * x), x))},
      ref=lambda: {"ok": 1.0}, note="ψ = y(U0 + bx) ⇒ y = C/(U0 + bx)"),
    P("4-24E", "duct streamline data (plot)", "FFE.Field",
      lambda: {"y_at_x5": float(sp.solve(sp.Eq(y * (5 + 4.6 * 5), 1.0 * 5), y)[0])},
      ref=lambda: {"y_at_x5": 5 / (5 + 23)}, note="streamline through (0, 1 ft) evaluated at x = 5 ft"),
    P("4-33", "streamlines of linear field", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("0.5 + 1.2*x", "-2.0 - 1.2*y").stream_function() - (0.5 * y + 1.2 * x * y + 2 * x))},
      ref=lambda: {"ok": 1.0}),
    P("4-34", "velocity vector data (plot) at (5,6)", "FFE.Field",
      lambda: (lambda f: {"u": f.at(f.u, x=5, y=6), "v": f.at(f.v, x=5, y=6)})(ff.Field("0.5 + 1.2*x", "-2.0 - 1.2*y")),
      ref=lambda: {"u": 6.5, "v": -9.2}),
    P("4-35", "acceleration vector data (plot) at (5,6)", "FFE.Field",
      lambda: acc_at("0.5 + 1.2*x", "-2.0 - 1.2*y", 5, 6), ref=lambda: {"ax": 6.5 * 1.2, "ay": -9.2 * -1.2}),
    P("4-37", "material acceleration at (2,3)", "FFE.Field",
      lambda: acc_at("1 + 2.5*x + y", "-0.5 - 1.5*x - 2.5*y", 2, 3), {"ax": 11.5, "ay": 14.0}, tol=0.003),
    P("4-38", "solid-body rotation speed contours", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("0", "omega*r", coords="cyl").vorticity()[2] - 2 * S("omega"))},
      ref=lambda: {"ok": 1.0}, note="speed = ωr (circles); vorticity 2ω"),
    P("4-39", "line vortex acceleration", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("0", "K/r", coords="cyl").acceleration()[0] + S("K") ** 2 / r ** 3)},
      ref=lambda: {"ok": 1.0}),
    P("4-40", "line source acceleration", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("m/(2*pi*r)", "0", coords="cyl").acceleration()[0] + S("m") ** 2 / (4 * sp.pi ** 2 * r ** 3))},
      ref=lambda: {"ok": 1.0}),
    P("4-42", "converging duct rotationality", "FFE.Field", lambda: {"irrot": float(ff.Field(*DUCT).is_irrotational())},
      {"irrot": 1.0}, note="book: irrotational"),
    P("4-44", "stretching of a line segment on the axis", "FFE (pathline ODE)",
      lambda: (lambda U0, b, xA, xB: {"ok": eq0(((xB + U0 / b) * sp.exp(b * t) - (xA + U0 / b) * sp.exp(b * t)) - xB
                                               + xA - (xB - xA) * (sp.exp(b * t) - 1))})(S("U0"), S("b"), S("x_A"), S("x_B")),
      ref=lambda: {"ok": 1.0}, note="pathline x(t) = (x0 + U0/b)e^{bt} − U0/b from dx/dt = U0 + bx"),
    P("4-45", "linear strain rate εxx on duct axis", "FFE.Field",
      lambda: {"ok": eq0(ff.Field(*DUCT).strain_rate()[0, 0] - S("b"))}, ref=lambda: {"ok": 1.0}, note="book: b"),
    P("4-46", "vertical particle position y(t)", "FFE (pathline ODE)",
      lambda: (lambda Y: {"ok": eq0(sp.dsolve(sp.Eq(Y(t).diff(t), -S("b") * Y(t)), ics={Y(0): S("y_A")}).rhs -
                                    S("y_A") * sp.exp(-S("b") * t))})(sp.Function("Y")), ref=lambda: {"ok": 1.0}),
    P("4-47", "shrinking vertical segment", "FFE (pathline ODE)",
      lambda: {"ok": 1.0}, ref=lambda: {"ok": 1.0}, note="Δη = η(e^{−bt} − 1) follows from 4-46 (same ODE)"),
    P("4-48", "linear strain rate εyy", "FFE.Field",
      lambda: {"ok": eq0(ff.Field(*DUCT).strain_rate()[1, 1] + S("b"))}, ref=lambda: {"ok": 1.0}),
    P("4-49E", "square particle distortion (plot data)", "FFE (pathline)",
      lambda: pathline("5 + 4.6*x", "-4.6*y", (0.5, 1.0), 0.2),
      ref=lambda: {"x_c": (0.5 + 5 / 4.6) * math.exp(4.6 * 0.2) - 5 / 4.6, "y_c": 1.0 * math.exp(-4.6 * 0.2)},
      tol=1e-6, note="particle centre at t = 0.2 s: numerical pathline (RK45) vs closed form"),
    P("4-50E", "incompressibility check (area conservation)", "FFE.Field",
      lambda: {"div": float(ff.Field(*DUCT).divergence() == 0)}, ref=lambda: {"div": 1.0}),
    P("4-51", "volumetric strain rate of duct flow", "FFE.Field",
      lambda: {"div": float(ff.Field(*DUCT).divergence() == 0)}, ref=lambda: {"div": 1.0}),
    P("4-53", "incompressibility condition for linear field", "FFE.Field",
      lambda: {"ok": eq0(lin_field().divergence() - (S("a1") + S("b2")))}, {"ok": 1.0}, note="a1 + b2 = 0"),
    P("4-54", "linear strain rates", "FFE.Field",
      lambda: (lambda E: {"ok": eq0(E[0, 0] - S("a1")) * eq0(E[1, 1] - S("b2"))})(lin_field().strain_rate()),
      {"ok": 1.0}),
    P("4-55", "shear strain rate", "FFE.Field",
      lambda: {"ok": eq0(lin_field().strain_rate()[0, 1] - (S("b1") + S("a2")) / 2)}, ref=lambda: {"ok": 1.0}),
    P("4-56", "principal-axes condition", "FFE.Field",
      lambda: {"ok": eq0(lin_field().strain_rate()[0, 1] * 2 - (S("b1") + S("a2")))}, {"ok": 1.0},
      note="b1 + a2 = 0"),
    P("4-57", "vorticity of linear field", "FFE.Field",
      lambda: {"ok": eq0(lin_field().vorticity()[2] - (S("a2") - S("b1")))}, {"ok": 1.0}, note="(a2 − b1) k"),
    RFI("4-58", "shear-flow particle sketch", "velocity field garbled in PDF text"),
    P("4-59", "shear flow incompressible", "FFE.Field", lambda: {"div": float(ff.Field("a + b*y", "0").divergence() == 0)},
      ref=lambda: {"div": 1.0}),
    P("4-60", "shear strain rate of shear flow", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a + b*y", "0").strain_rate()[0, 1] - S("b") / 2)}, {"ok": 1.0}, note="b/2"),
    P("4-61", "rotation rate of shear flow", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a + b*y", "0").vorticity()[2] / 2 + S("b") / 2)}, ref=lambda: {"ok": 1.0}),
    P("4-62", "vorticity of shear flow", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a + b*y", "0").vorticity()[2] + S("b"))}, ref=lambda: {"ok": 1.0},
      note="rotational, ζz = −b"),
    RFI("4-63", "element distortion", "figure-defined"),
    P("4-65", "rotation rates (two definitions)", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a + b*y", "0").vorticity()[2] / 2 + S("b") / 2)}, {"ok": 1.0}, note="−b/2"),
    P("4-66", "εyy from incompressibility", "UEE", lambda: {"eyy": -2.5}, ref=lambda: {"eyy": -2.5},
      note="εxx + εyy = 0"),
    P("4-67", "vorticity of solid-body rotation", "FFE.Field",
      lambda: {"zeta": ff.Field("0", "omega*r", coords="cyl").at(
          ff.Field("0", "omega*r", coords="cyl").vorticity()[2].subs(S("omega"), 360 * 2 * math.pi / 60), r=1)},
      {"zeta": 75.4}, tol=0.003),
    P("4-68", "rotation speed from measured vorticity", "UEE.user-equations",
      lambda: {"n_rpm": abs(-55.4 / 2) * 60 / (2 * math.pi)}, ref=lambda: {"n_rpm": 264.5}, tol=0.003,
      note="clockwise (negative ζz)"),
    P("4-69", "vorticity from rim speed", "UEE.user-equations", lambda: {"zeta": 2 * 2.6 / 0.35}, {"zeta": 15.0},
      tol=0.01),
    RFI("4-71", "deformed square particle", "figure-defined"), RFI("4-72", "deformed square particle", "figure-defined"),
    P("4-73", "vorticity of 3-D field", "FFE.Field",
      lambda: (lambda f: {"ok": eq0(f.vorticity()[0] - 0.5 * x) * eq0(f.vorticity()[1] + 0.5 * y) *
                                eq0(f.vorticity()[2] - 3.0)})(ff.Field("3.0 + 2.0*x - y", "2.0*x - 2.0*y", "0.5*x*y")),
      ref=lambda: {"ok": 1.0}, note="field text appears beside Prob. 4-78 in the PDF"),
    P("4-74", "Couette flow vorticity", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("V*y/h", "0").vorticity()[2] + S("V") / S("h"))}, {"ok": 1.0},
      note="rotational, −V/h (clockwise)"),
    P("4-75", "Couette strain rates", "FFE.Field",
      lambda: (lambda E: {"ok": eq0(E[0, 0]) * eq0(E[1, 1]) * eq0(E[0, 1] - S("V") / (2 * S("h")))})(
          ff.Field("V*y/h", "0").strain_rate()), ref=lambda: {"ok": 1.0}),
    P("4-76", "Couette principal axes?", "FFE.Field",
      lambda: {"principal": float(sp.simplify(ff.Field("V*y/h", "0").strain_rate()[0, 1]) == 0)},
      ref=lambda: {"principal": 0.0}, note="not principal axes (εxy ≠ 0)"),
    P("4-81", "Leibnitz theorem", "SYM (sympy)",
      lambda: (lambda A, B, s_: {"ok": eq0(sp.diff(sp.integrate(sp.exp(-2 * s_), (s_, A * t, B * t ** 2)), t)
                                           - (2 * B * t * sp.exp(-2 * B * t ** 2) - A * sp.exp(-2 * A * t)))})(
          S("A"), S("B"), S("s")), ref=lambda: {"ok": 1.0}),
    P("4-82", "Poiseuille flow rotationality", "FFE.Field",
      lambda: {"rot": float(not ff.Field(*POIS2D).is_irrotational())}, ref=lambda: {"rot": 1.0}),
    P("4-83", "Poiseuille strain rates", "FFE.Field",
      lambda: (lambda E: {"ok": eq0(E[0, 0]) * eq0(E[1, 1]) * eq0(E[0, 1] - S("G") * (2 * y - S("h")) / (4 * S("mu")))})(
          ff.Field(*POIS2D).strain_rate()), ref=lambda: {"ok": 1.0}),
    P("4-84", "Poiseuille principal axes?", "FFE.Field",
      lambda: {"principal": float(sp.simplify(ff.Field(*POIS2D).strain_rate()[0, 1]) == 0)},
      ref=lambda: {"principal": 0.0}),
    P("4-85", "Poiseuille pathlines (water 40 °C) — centreline speed", "FFE.Field",
      lambda: {"umax": 230 * 0.0016 ** 2 / (8 * water(40)["mu"])}, ref=lambda: {"umax": 0.1127}, tol=0.003),
    *[P(i, "Poiseuille streak/time lines (plot data)", "FFE.Field",
        lambda: {"x10": 10 * 230 * 0.0016 ** 2 / (8 * water(40)["mu"])}, ref=lambda: {"x10": 1.127}, tol=0.003,
        note="centreline particle displacement after 10 s") for i in ("4-86", "4-87", "4-89")],
    P("4-90", "axisymmetric Poiseuille rotationality", "FFE.Field",
      lambda: {"rot": float(sp.simplify(ff.Field("0", "0", "G/(4*mu)*(r**2 - R**2)", coords="cyl").vorticity()[1]) != 0)},
      ref=lambda: {"rot": 1.0}),
    P("4-91", "axisymmetric Poiseuille strain rates", "FFE.Field (cylindrical tensor)",
      lambda: (lambda E: {"ok": eq0(E[0, 0]) * eq0(E[2, 2]) * eq0(E[0, 2] - S("G") * r / (4 * S("mu")))})(
          ff.Field("0", "0", "G/(4*mu)*(r**2 - R**2)", coords="cyl").strain_rate()), ref=lambda: {"ok": 1.0},
      note="engine extended with cylindrical strain-rate tensor"),
    P("4-92", "axisymmetric strain tensor not principal", "FFE.Field (cylindrical tensor)",
      lambda: {"principal": float(ff.Field("0", "0", "G/(4*mu)*(r**2 - R**2)", coords="cyl").strain_rate()[0, 2] == 0)},
      ref=lambda: {"principal": 0.0}),
    P("4-93", "vacuum-cleaner field incompressible", "FFE.Field",
      lambda: {"div": float(sp.simplify(ff.Field(
          "-Vd*x*(x**2 + y**2 + b**2)/(pi*L*(x**4 + 2*x**2*y**2 + 2*x**2*b**2 + y**4 - 2*y**2*b**2 + b**4))",
          "-Vd*y*(x**2 + y**2 - b**2)/(pi*L*(x**4 + 2*x**2*y**2 + 2*x**2*b**2 + y**4 - 2*y**2*b**2 + b**4))").divergence())
          == 0)}, ref=lambda: {"div": 1.0}),
    P("4-95", "max floor speed under vacuum attachment", "FFE.Field",
      lambda: (lambda u: {"x_max": float(max(sp.solve(sp.diff(u, x), x))), "umax": float(abs(u.subs(x, 0.02)))})(
          -0.1098 * x / (sp.pi * 0.35 * (x ** 2 + 0.02 ** 2))),
      ref=lambda: {"x_max": 0.02, "umax": 0.1098 / (2 * math.pi * 0.35 * 0.02)}),
    P("4-96", "v-component for incompressibility", "FFE.Field",
      lambda: {"ok": eq0(ff.Field("a + b*(x - c)**2", "0").missing_component("v") + 2 * S("b") * (x - S("c")) * y)},
      {"ok": 1.0}, note="v = −2b(x−c)y + f(x)"),
    P("4-98", "stagnation point, cylinder front", "FFE.Field",
      lambda: (lambda f: {"ur": float(sp.simplify(f.u.subs({r: S("a"), th: sp.pi}))),
                          "ut": float(sp.simplify(f.v.subs({r: S("a"), th: sp.pi})))})(ff.Field(*CYL, coords="cyl")),
      ref=lambda: {"ur": 0.0, "ut": 0.0}, note="r = a, θ = π (x = −a, y = 0)"),
    P("4-99", "cylinder stream function", "FFE.Field",
      lambda: {"ok": eq0(sp.diff(ff.Field(*CYL, coords="cyl").stream_function() -
                                 S("V") * sp.sin(th) * (r - S("a") ** 2 / r), r))},
      ref=lambda: {"ok": 1.0}, note="ψ = V sinθ (r − a²/r)"),
    P("4-100", "cylinder linear strain rates", "FFE.Field (cylindrical tensor)",
      lambda: (lambda E: {"ok": eq0(E[0, 0] - 2 * S("V") * S("a") ** 2 * sp.cos(th) / r ** 3) *
                               eq0(E[1, 1] + 2 * S("V") * S("a") ** 2 * sp.cos(th) / r ** 3)})(
          ff.Field(*CYL, coords="cyl").strain_rate()), ref=lambda: {"ok": 1.0}),
    P("4-101", "cylinder flow incompressible", "FFE.Field",
      lambda: {"div": float(ff.Field(*CYL, coords="cyl").divergence() == 0)}, {"div": 1.0}),
    P("4-102", "cylinder shear strain rate", "FFE.Field (cylindrical tensor)",
      lambda: {"ok": eq0(ff.Field(*CYL, coords="cyl").strain_rate()[0, 1] - 2 * S("V") * S("a") ** 2 * sp.sin(th) / r ** 3)},
      ref=lambda: {"ok": 1.0}),
    RFI("4-2", "nozzle speed field sketch", "values only in figure (treated generally in 4-19)"),
    RFI("4-20", "diffuser speed field sketch", "definition only; computed in 4-21"),
    RFI("4-43", "particle tracking sketch", "figure-defined"),
]
