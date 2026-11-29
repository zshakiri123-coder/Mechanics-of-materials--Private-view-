"""Chapter 6 end-of-chapter problems (linear & angular momentum)."""
import math
import sympy as sp
from . import P, RFI
from ..core.units import si, to
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines import cv_momentum as cv
from ..engines import turbomachinery as tm

g = 9.81
RHO_US = 62.4 / 32.174          # slug/ft³
A5 = math.pi * 0.05 ** 2 / 4
FIG = "geometry/data only in the figure or truncated in the PDF text"


def _elbow(dz, theta, beta=1.03):
    A = math.pi * 0.1 ** 2 / 4
    r = run("momentum_bend", {"mdot": 25, "rho": 1000, "A1": A, "A2": A, "th": theta, "beta": beta},
            extra=[f"P1g/(rho*9.81) + V1**2/(2*9.81) = V2**2/(2*9.81) + {dz}"])
    return {"P1g_kPa": r["P1g"] / 1e3, "FRx": r["FRx"], "FRz": r["FRz"]}


def _p632():
    A1, A2 = math.pi * 0.15 ** 2, math.pi * 0.075 ** 2
    V1 = 5.0; Q = V1 * A1; V2 = Q / A2
    P2 = 300e3 + 1000 * (V1 ** 2 - V2 ** 2) / 2
    r = cv.solve_cv([cv.port("in", (1, 0, 0), V=V1, A=A1, P_gage=300e3, beta=1.04),
                     cv.port("out", (0, 0, -1), V=V2, A=A2, P_gage=P2, beta=1.04)])
    return {"FRx": r.FRx, "FRz": r.FRz}


def _p647():
    A = math.pi * 0.12 ** 2 / 4; V = 4.0
    r = cv.solve_cv([cv.port("in", (0, 0, 1), V=V, A=A, r=(0, 0, 0)),
                     cv.port("out", (0, 0, -1), V=V, A=A, r=(2, 0, 3))],
                    body_forces=[((0, 0, -15 * 2 * g), (1, 0, 3)), ((0, 0, -15 * 3 * g), (0, 0, 1.5))])
    return {"M_A": r.MR[1]}


def _p668():
    t, VT, VF, m, gg = sp.symbols("t V_T V_F m g", positive=True)
    E = sp.exp(-2 * gg * t / VF)
    V = VF * (VT + VF + (VT - VF) * E) / (VT + VF - (VT - VF) * E)
    k = m * gg / VF ** 2
    return {"ode": float(sp.simplify(m * sp.diff(V, t) - (m * gg - k * V ** 2)) == 0),
            "ic": float(sp.simplify(V.subs(t, 0) - VT) == 0)}


CASES = [
    P("6-21", "plate moving toward a jet at V/2", "UEE.jet_plate",
      lambda: {"ratio": run("jet_plate", {"rho": 1, "A": 1, "Vj": 1, "Vp": -0.5, "th": "90 deg"})["FR"] /
               run("jet_plate", {"rho": 1, "A": 1, "Vj": 1, "Vp": 0, "th": "90 deg"})["FR"]},
      ref=lambda: {"ratio": 2.25}, note="relative velocity 1.5V → force 2.25F"),
    P("6-22", "90° elbow: inlet pressure & anchoring force (β = 1.03)", "UEE.momentum_bend",
      lambda: _elbow(0.35, math.pi / 2),
      ref=lambda: (lambda V, A: {"P1g_kPa": 9.81 * 0.35, "FRx": -1.03 * 25 * V - 9810 * 0.35 * A,
                                 "FRz": 1.03 * 25 * V})(25 / (1000 * math.pi * 0.0025), math.pi * 0.0025)),
    P("6-23", "U-turn (two elbows)", "UEE.momentum_bend",
      lambda: (lambda r: {"P1g_kPa": r["P1g_kPa"], "F": abs(r["FRx"])})(_elbow(0.70, math.pi)),
      {"P1g_kPa": 6.87, "F": 218}, tol=0.005),
    P("6-24E", "jet flow rate from plate force", "UEE.user-equations",
      lambda: {"Q": to(solve(["F = rho*Q*V"], {"F": "350 lbf", "rho": "62.4 lbm/ft3", "V": "30 ft/s"})["Q"], "ft3/s")},
      ref=lambda: {"Q": 350 / (RHO_US * 30)}),
    P("6-25", "reducing 45° elbow: inlet pressure & x-force", "UEE.momentum_bend",
      lambda: (lambda r: {"P1g_kPa": r["P1g"] / 1e3, "FRx": r["FRx"]})(
          run("momentum_bend", {"mdot": 30, "rho": 1000, "A1": "150 cm2", "A2": "25 cm2", "th": "45 deg", "beta": 1.03},
              extra=["P1g/(rho*9.81) + V1**2/(2*9.81) = V2**2/(2*9.81) + 0.4"])),
      ref=lambda: (lambda P1: {"P1g_kPa": P1 / 1e3, "FRx": 1.03 * 30 * (12 * math.cos(math.pi / 4) - 2) - P1 * 0.015})(
          1000 * (144 - 4) / 2 + 9810 * 0.4), note="FRz needs the elbow mass (truncated in PDF)"),
    P("6-27", "jet on a moving cart: brake force & power", "UEE.user-equations",
      lambda: (lambda r: {"F": r["F"], "W_kW": r["W"] / 1e3})(solve(["F = mdot*(Vj - Vc)", "W = F*Vc"],
                                                                  {"mdot": 25, "Vj": 15, "Vc": 5})),
      {"F": 250, "W_kW": 1.25}, tol=0.003, note="book uses the stated 25 kg/s as the rate striking the cart"),
    P("6-28", "cart acceleration when brakes fail", "UEE.user-equations",
      lambda: {"a": solve(["F = m*a"], {"F": 250, "m": 300})["a"]}, ref=lambda: {"a": 250 / 300}),
    P("6-29E", "jet splitter forces", "CVE.solve_cv",
      lambda: (lambda r: {"FRx": to(r.FRx, "lbf"), "FRz": to(r.FRz, "lbf")})(cv.solve_cv([
          cv.port("in", (1, 0, 0), mdot=1000 * 0.0283168 * 100 * (RHO_US * 32.174 * 16.0185 / 1000) / 1000 * 1000 / 1000 * 0 +
                  si("62.4 lbm/ft3") * si("100 ft3"), V="20 ft/s"),
          cv.port("out", (1, 0, 1), mdot=si("62.4 lbm/ft3") * si("50 ft3"), V="20 ft/s"),
          cv.port("out", (1, 0, -1), mdot=si("62.4 lbm/ft3") * si("50 ft3"), V="20 ft/s")])),
      ref=lambda: {"FRx": RHO_US * 100 * 20 * (math.cos(math.pi / 4) - 1), "FRz": 0.0}, tol=0.003),
    P("6-30E", "splitter force vs angle (parametric)", "UEE.jet_plate",
      lambda: {f"F{a}": to(run("jet_plate", {"rho": "62.4 lbm/ft3", "A": si("100 ft3") / si("20 ft"), "Vj": "20 ft/s",
                                             "th": f"{a} deg"})["FR"], "lbf") for a in (45, 90, 180)},
      ref=lambda: {f"F{a}": RHO_US * 100 * 20 * (1 - math.cos(math.radians(a))) for a in (45, 90, 180)}),
    P("6-31", "plate acceleration when jet first strikes", "UEE.user-equations",
      lambda: {"a": solve(["m*a = rho*A*V**2"], {"m": 1000, "rho": 1000, "A": A5, "V": 18})["a"]},
      ref=lambda: {"a": 1000 * A5 * 324 / 1000}),
    P("6-32", "90° reducing bend: resultant force (β = 1.04)", "CVE.solve_cv", _p632,
      ref=lambda: (lambda A1, A2: (lambda m, P2: {"FRx": -1.04 * m * 5 - 300e3 * A1,
                                                 "FRz": -1.04 * m * 20 - P2 * A2})(1000 * 5 * A1, 300e3 + 1000 * (25 - 400) / 2))(
          math.pi * 0.15 ** 2, math.pi * 0.075 ** 2), note="gravity and friction neglected (statement)"),
    P("6-34E", "180° deflecting plate force", "UEE.jet_plate",
      lambda: {"F": to(run("jet_plate", {"rho": "62.4 lbm/ft3", "A": math.pi * si("3 in") ** 2 / 4, "Vj": "140 ft/s",
                                         "th": "180 deg"})["FR"], "lbf")},
      ref=lambda: {"F": 2 * RHO_US * math.pi * 1.5 ** 2 / 144 * 140 ** 2}),
    P("6-35E", "135° bent plate: force magnitude & direction", "CVE.solve_cv",
      lambda: (lambda r: {"F": to(r.F, "lbf"), "ang": math.degrees(math.atan2(abs(r.FRz), abs(r.FRx)))})(cv.solve_cv([
          cv.port("in", (1, 0, 0), V="140 ft/s", D="3 in", rho="62.4 lbm/ft3"),
          cv.port("out", (math.cos(math.radians(135)), 0, math.sin(math.radians(135))), V="140 ft/s", D="3 in",
                  rho="62.4 lbm/ft3")])),
      ref=lambda: (lambda F0: {"F": F0 * math.hypot(1 - math.cos(math.radians(135)), math.sin(math.radians(135))),
                               "ang": 22.5})(RHO_US * math.pi * 1.5 ** 2 / 144 * 140 ** 2)),
    P("6-36", "firefighters' nozzle holding force", "UEE.user-equations",
      lambda: {"F": solve(["V = Q/(pi*D**2/4)", "F = rho*Q*V"], {"Q": "5 m3/min", "D": "6 cm", "rho": 1000})["F"]},
      ref=lambda: (lambda Q: {"F": 1000 * Q * Q / (math.pi * 0.0009)})(5 / 60),
      note="exit diameter 6 cm and 5 m³/min (statement split across columns in the PDF)"),
    P("6-37", "jet on a plate moving away", "UEE.jet_plate",
      lambda: {"F": run("jet_plate", {"rho": 1000, "A": A5, "Vj": 30, "Vp": 10, "th": "90 deg"})["FR"]},
      ref=lambda: {"F": 1000 * A5 * 400}),
    P("6-38", "plate force vs plate speed (parametric)", "UEE.jet_plate",
      lambda: {f"F{v}": run("jet_plate", {"rho": 1000, "A": A5, "Vj": 30, "Vp": v, "th": "90 deg"})["FR"] for v in (0, 15, 30)},
      ref=lambda: {f"F{v}": 1000 * A5 * (30 - v) ** 2 for v in (0, 15, 30)}),
    P("6-40", "helicopter rpm when loaded (V ∝ rpm, thrust = W)", "UEE.user-equations",
      lambda: {"n": solve(["n2 = n1*sqrt(W2/W1)"], {"n1": 400, "W1": 10000, "W2": 25000})["n2"]},
      ref=lambda: {"n": 400 * math.sqrt(2.5)}, note="answers '489 rpm, 22 %' printed here belong to Prob. 6-41"),
    P("6-41", "helicopter hovering at 3000 m", "UEE.user-equations",
      lambda: (lambda r: {"n": r["n2"], "pct": 100 * (r["Pr"] - 1)})(
          solve(["n2 = n1*sqrt(r1/r2)", "Pr = sqrt(r1/r2)"], {"n1": 400, "r1": 1.18, "r2": 0.79})),
      {"n": 489, "pct": 22}, tol=0.01, note="power ∝ ρAV³ with ρAV² fixed ⇒ ∝ ρ^(−1/2)"),
    P("6-42", "sluice-gate force by momentum (numeric check of derived formula)", "CVE.solve_cv",
      lambda: (lambda q, y1, y2: {"F": -cv.solve_cv([
          cv.port("in", (1, 0, 0), V=q / y1, A=y1, P_gage=9810 * y1 / 2),
          cv.port("out", (1, 0, 0), V=q / y2, A=y2, P_gage=9810 * y2 / 2)]).FRx})(2.0, 3.0, 0.5),
      ref=lambda: (lambda q, y1, y2: {"F": 1000 * q * (q / y1 - q / y2) + 9810 * (y1 ** 2 - y2 ** 2) / 2})(2.0, 3.0, 0.5),
      note="book result F_R = ṁ(V1 − V2) + ρg(y1² − y2²)/2 checked at q = 2 m²/s, y1 = 3 m, y2 = 0.5 m"),
    P("6-43", "axial force on a centrifugal pump shaft", "UEE.user-equations",
      lambda: {"F": solve(["F = rho*Q*V"], {"rho": 1000, "Q": 0.12, "V": 7})["F"]}, ref=lambda: {"F": 840.0}),
    P("6-47", "moment at the base of a pipe discharging downward", "CVE.solve_cv", _p647,
      ref=lambda: (lambda m: {"M_A": 2 * m * 4 - 15 * 2 * g * 1})(1000 * math.pi * 0.0036 * 4)),
    RFI("6-48E", "sprinkler generator", "arm length truncated in PDF text"),
    RFI("6-49E", "stuck sprinkler moment", "depends on 6-48E data"),
    RFI("6-50", "three-arm sprinkler", FIG),
    RFI("6-53", "centrifugal blower", FIG),
    P("6-54", "centrifugal blower minimum power (ρ = 1.2)", "TME.euler_centrifugal",
      lambda: {"W": tm.euler_centrifugal("700 rpm", 0.70, 0.20, 0.082, 0.45, 0.056, alpha1=0, alpha2="50 deg", rho=1.2).bhp},
      ref=lambda: (lambda w, V2n: {"W": 1.2 * 0.70 * w * 0.45 * V2n * math.tan(math.radians(50))})(
          700 * 2 * math.pi / 60, 0.70 / (2 * math.pi * 0.45 * 0.056)), note="air density 1.2 kg/m³ assumed"),
    P("6-55", "blower power vs discharge angle (parametric)", "TME.euler_centrifugal",
      lambda: {f"W{a}": tm.euler_centrifugal("700 rpm", 0.70, 0.20, 0.082, 0.45, 0.056, alpha2=f"{a} deg", rho=1.2).bhp
               for a in (0, 45, 85)},
      ref=lambda: {f"W{a}": 1.2 * 0.7 * (700 * 2 * math.pi / 60) * 0.45 * 0.70 / (2 * math.pi * 0.45 * 0.056) *
                   math.tan(math.radians(a)) for a in (0, 45, 85)}),
    P("6-56E", "pump impeller torque", "UEE.user-equations",
      lambda: {"T": to(solve(["T = rho*Q*r2*V2t"], {"rho": "62.4 lbm/ft3", "Q": "80 cfm", "r2": "1 ft",
                                                    "V2t": "180 ft/s"})["T"], "lbf*ft")},
      ref=lambda: {"T": RHO_US * 80 / 60 * 1 * 180}),
    P("6-57", "centrifugal pump minimum power", "TME.euler_centrifugal",
      lambda: {"W_kW": tm.euler_centrifugal("1200 rpm", 0.15, 0.065, 0.08, 0.15, 0.035, alpha2="60 deg", rho=1000).bhp / 1e3},
      ref=lambda: (lambda V2n: {"W_kW": 1000 * 0.15 * (1200 * 2 * math.pi / 60) * 0.15 * V2n * math.tan(math.pi / 3) / 1e3})(
          0.15 / (2 * math.pi * 0.15 * 0.035))),
    RFI("6-58", "U-section flange forces", FIG),
    P("6-59", "tripod failure reconstruction", "UEE.user-equations",
      lambda: (lambda r: {"V": r["V"], "Q": r["Q"], "Vn": r["Vn"]})(
          solve(["F = rho*A*V**2", "Q = V*A", "Vn = sqrt(2*F/m*s)"], {"F": 1800, "rho": 1000, "A": A5, "m": 10, "s": 0.6})),
      {"V": 30.2, "Q": 0.0593, "Vn": 14.7}, tol=0.005),
    P("6-60", "jet engine thrust (before reverser)", "UEE.rocket",
      lambda: {"F": run("rocket", {"mdot_f": 18, "Vf": 250, "m": 1, "dt": 1})["Fth"]}, ref=lambda: {"F": 4500.0}),
    P("6-61", "braking force vs reverser angle (parametric)", "CVE.solve_cv",
      lambda: {f"F{a}": cv.solve_cv([cv.port("in", (1, 0, 0), mdot=18, V=0),
                                     cv.port("out", (-math.cos(math.radians(a)), 0, math.sin(math.radians(a))), mdot=18,
                                             V=250)]).FRx for a in (0, 90, 160)},
      ref=lambda: {f"F{a}": -18 * 250 * math.cos(math.radians(a)) for a in (0, 90, 160)}, tol=0.003,
      note="x = flight direction; exhaust leaves at angle a measured from rearward"),
    P("6-62E", "spacecraft retro-rocket deceleration", "UEE.rocket",
      lambda: (lambda r: {"a": to(r["a"], "ft/s2"), "dV": to(r["dV"], "ft/s")})(
          run("rocket", {"mdot_f": "150 lbm", "Vf": "5000 ft/s", "m": "18000 lbm", "dt": 5})),
      ref=lambda: {"a": 150 * 5000 / 18000, "dV": 5 * 150 * 5000 / 18000}),
    P("6-63", "jet on stationary plate", "UEE.jet_plate",
      lambda: {"F": run("jet_plate", {"rho": 1000, "A": A5, "Vj": 30, "th": "90 deg"})["FR"]}, ref=lambda: {"F": 1000 * A5 * 900}),
    P("6-64", "jet on a 45° cone", "UEE.jet_plate",
      lambda: {"F": run("jet_plate", {"rho": 1000, "A": A5, "Vj": 30, "th": "45 deg"})["FR"]},
      ref=lambda: {"F": 1000 * A5 * 900 * (1 - math.cos(math.pi / 4))}),
    P("6-65", "skater propelled by a hose jet", "UEE.user-equations",
      lambda: (lambda r: {"v5": r["v5"], "x5": r["x5"], "t5": r["t"], "v_at5m": r["vx"]})(
          solve(["a = rho*A*V**2/m", "v5 = a*5", "x5 = a*25/2", "5 = a*t**2/2", "vx = a*t"],
                {"rho": 1000, "A": math.pi * 0.0001, "V": 10, "m": 60})),
      {"v5": 2.62, "x5": 6.54, "t5": 4.4, "v_at5m": 2.3}, tol=0.02),
    P("6-66", "jet-lifted platform", "UEE.user-equations",
      lambda: (lambda r: {"Vmin": r["Vmin"], "t": r["t"]})(
          solve(["4*rho*A*Vmin**2 = m*g", "a = (4*rho*A*V**2 - m*g)/m", "H = a*t**2/2"],
                {"rho": 1000, "A": A5, "m": 150, "g": g, "V": 15, "H": 10})),
      {"Vmin": 13.7, "t": 3.2}, tol=0.01),
    P("6-68", "parachutist velocity history (symbolic ODE check)", "SYM (sympy)", _p668, {"ode": 1.0, "ic": 1.0}),
    P("6-71", "mixed-flow pump axial shaft force", "CVE.solve_cv",
      lambda: {"F": cv.solve_cv([cv.port("in", (1, 0, 0), mdot=200, V=5),
                                 cv.port("out", (math.cos(math.pi / 3), 0, math.sin(math.pi / 3)), mdot=200, V=10)]).FRx},
      ref=lambda: {"F": 200 * (10 * 0.5 - 5)}, note="V2 = 10 m/s (half area); axial components cancel → 0"),
    RFI("6-67E", "fan levitation", "fan data truncated in PDF text"),
    RFI("6-73", "two-arm sprinkler rotation", FIG), RFI("6-74", "sprinkler rate vs angle", FIG),
]
