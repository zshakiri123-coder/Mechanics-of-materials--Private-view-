"""Chapter 11 items completed from the PDF pages. Where the book reads a coefficient off a chart or table
(Fig. 11-34, Table 11-2) the value used is stated in the note."""
import math
from scipy import optimize
from . import P, DES, RFI
from ..core.props import air
from ..engines import external_flow as ef
from ..engines.equation_engine import solve

g = 9.81


def _car(V):
    return 0.04 * 950 * g + 0.5 * 1.20 * 0.32 * 1.8 * V * V


def _p11_25E(eng=True):
    V = 55 * 5280 / 3600; dA = 3.0
    dF = (ef.drag_lift(V, dA, rho=0.075, CD=0.3).FD if eng else 0.3 * dA * 0.075 * V * V / 2)       # lbm·ft/s²
    work = dF / 32.174 * 12000 * 5280                                     # ft·lbf per year
    m_fuel = work / 778.17 / (0.32 * 20000)                               # lbm
    gal = m_fuel / 50 * 7.48052
    return {"gal": gal, "usd": 2.20 * gal}


def _p11_51(eng=True):
    a = air(60); V, L, b = 3.0, 1.2, 15 / 60 * 2
    if eng:
        return {"F": 2 * ef.flat_plate(V, L, b=b, rho=a["rho"], mu=a["mu"]).FD}
    Re = V * L / a["nu"]
    return {"F": 2 * 1.328 / math.sqrt(Re) * 0.5 * a["rho"] * V * V * L * b}


def _p11_69(eng=True):
    rho = 88e3 / (287 * 278.15); V = 40 / 3.6; D, L = 0.2, 2.0
    CD = ef.cd_cylinder(V * D / air(5)["nu"]) if eng else 1.2
    F = CD * 0.5 * rho * V * V * D * L
    W = 513 * math.pi * D * D / 4 * L * g
    return {"theta": math.degrees(math.atan2(W, F)), "T": math.hypot(W, F)}


CASES = [
    P("11-24", "friction-drag coefficient of a sphere at high Re", "EFE (drag split)", lambda: {"CDf": 0.2 * (5.2 - 4.9) / 5.2}, {"CDf": 0.0115},
      tol=0.005, note="C_D = 0.2 (high-Re sphere, Fig. 11-34) × friction share 0.3/5.2"),
    P("11-25E", "fuel saved by reducing frontal area 18 → 15 ft² (US)", "EFE.drag_lift", lambda: _p11_25E(True), ref=lambda: _p11_25E(False),
      note="C_D = 0.3 assumed for the car (not given in the statement)"),
    DES("11-26E", "parametric", "EES parametric study of Prob. 11-25E (plot)"),
    P("11-30", "RV roof tank: added power, end-on and side-on", "EFE.drag_lift",
      lambda: (lambda rho, V: {"Wa_kW": ef.drag_lift(V, math.pi * 0.25 ** 2, rho=rho, CD=0.9).FD * V / 1e3,
                               "Wb_kW": ef.drag_lift(V, 2 * 0.5, rho=rho, CD=0.8).FD * V / 1e3})(87e3 / (287 * 293.15), 95 / 3.6),
      {"Wa_kW": 1.67, "Wb_kW": 7.55}, tol=0.01, note="Table 11-2: C_D = 0.9 (axial, L/D = 4), 0.8 (transverse, L/D = 4)"),
    P("11-31E", "fuel use per unit time: 55 → 75 mi/h", "EFE (power ∝ V³)", lambda: {"pct": 100 * ((75 / 55) ** 3 - 1)},
      ref=lambda: {"pct": 153.55}, tol=1e-3, note="fuel rate ∝ drag power F_D·V ∝ V³"),
    P("11-35", "stuck cup anemometer: torque on the pivot", "EFE.drag_lift",
      lambda: {"T": (ef.drag_lift(15, math.pi * 0.04 ** 2, rho=1.25, CD=1.42).FD - ef.drag_lift(15, math.pi * 0.04 ** 2, rho=1.25, CD=0.38).FD) * 0.125},
      ref=lambda: {"T": 0.5 * 1.25 * 225 * math.pi * 0.0016 * (1.42 - 0.38) * 0.125}, note="Table 11-2 hemispherical cups: 1.42 (open), 0.38 (convex)"),
    DES("11-36", "parametric", "EES parametric study of Prob. 11-35"),
    P("11-38", "car: speed where rolling = aero drag, and top speed", "EFE + UEE",
      lambda: {"V_eq_kmh": 3.6 * math.sqrt(0.04 * 950 * g / (0.5 * 1.2 * 0.32 * 1.8)),
               "Vmax_kmh": 3.6 * optimize.brentq(lambda V: _car(V) * V - 80e3, 1, 150)},
      ref=lambda: {"V_eq_kmh": 3.6 * math.sqrt(372.78 / 0.3456),
                   "Vmax_kmh": 3.6 * solve(["0.3456*V**3 + 372.78*V = 80000"], {}, bounds={"V": (1, 150)})["V"]}, tol=0.002),
    P("11-39", "power vs speed (sample 90 km/h)", "EFE", lambda: {"W_kW": _car(25.0) * 25.0 / 1e3},
      ref=lambda: {"W_kW": (372.78 + 0.3456 * 625) * 25 / 1e3}, tol=0.002),
    P("11-41", "garbage can tipped by wind", "EFE.drag_lift",
      lambda: {"V_kmh": 3.6 * math.sqrt(2 * (150 * math.pi * 0.16 * 1.2 * g * 0.4 / 0.6) / (0.7 * 1.25 * 0.8 * 1.2))}, {"V_kmh": 186},
      note="ENGINE ≠ BOOK: moments about the tipping edge (W·0.4 m = F_D·0.6 m) give 135 km/h; the printed 186 km/h is not reproduced "
           "with the stated C_D = 0.7, ρ = 1.25 and 150 kg/m³"),
    P("11-42E", "sunroof open: extra power at 35 and 70 mi/h (US)", "EFE.drag_lift",
      lambda: {f"hp_{v}": ef.drag_lift(v * 5280 / 3600, 18, rho=0.075, CD=0.41 - 0.32).FD / 32.174 * v * 5280 / 3600 / 550 for v in (35, 70)},
      ref=lambda: {f"hp_{v}": 0.09 * 0.5 * 0.075 * (v * 5280 / 3600) ** 3 * 18 / 32.174 / 550 for v in (35, 70)}),
    P("11-51", "air drag on a moving plastic sheet", "EFE.flat_plate (laminar, both sides)", lambda: _p11_51(True), ref=lambda: _p11_51(False), tol=0.01,
      note="flow length 1.2 m (sheet width), exposed length 0.5 m (15 m/min × 2 s), air 60 °C"),
    P("11-69", "log on a crane in wind: cable angle and tension", "EFE.cd_cylinder", lambda: _p11_69(True), ref=lambda: _p11_69(False), tol=0.015,
      note="reference uses C_D = 1.2 read from Fig. 11-34; the engine correlation gives C_D ≈ 1.0 at Re = 1.6×10⁵ (angle differs by ~1°)"),
    P("11-70", "ping-pong ball held up by an air jet", "EFE.terminal_velocity",
      lambda: {"V": ef.terminal_velocity(0.038, 0.0026 / (math.pi * 0.038 ** 3 / 6), rho=air(25)["rho"], mu=air(25)["mu"]).V},
      ref=lambda: {"V": math.sqrt(2 * 0.0026 * g / (0.5 * air(25)["rho"] * math.pi * 0.038 ** 2 / 4))}, tol=0.06,
      note="reference: C_D = 0.5 (Fig. 11-34); engine: Clift–Gauvin C_D(Re) with buoyancy"),
    P("11-82", "backspin tennis ball: rise or fall?", "EFE.drag_lift",
      lambda: (lambda L_: {"lift_N": L_, "result": "fall" if L_ < 0.057 * g else "rise"})(
          ef.drag_lift(92 / 3.6, math.pi * 0.032 ** 2, rho=1.184, CL=0.21).FL),
      ref=lambda: {"lift_N": 0.21 * 0.5 * 1.184 * (92 / 3.6) ** 2 * math.pi * 0.032 ** 2, "result": "fall"},
      note="C_L ≈ 0.21 at ωD/2V = 0.55 (Fig. 11-53); even C_L = 0.4 gives lift < weight"),
    *[RFI(i, "chart / truncated", "needs an airfoil or spinning-ball chart value, or the statement is truncated")
      for i in ("11-29", "11-33", "11-47E", "11-89", "11-90", "11-91", "11-93E", "11-97", "11-101E", "11-102", "11-104", "11-105")],
]
