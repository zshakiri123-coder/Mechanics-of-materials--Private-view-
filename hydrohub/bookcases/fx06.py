"""Chapter 6 items completed from the PDF pages (figure data / statements missing from the extracted text)."""
import math
import sympy as sp
from scipy import integrate, optimize
from . import P
from ..core.units import si, to
from ..engines.equation_engine import solve

g = 9.81
GAL = 0.13368055               # ft3 per US gallon


def _spr48(n_rpm):
    Q = 8 * GAL; Aj = math.pi * (0.5 / 12) ** 2 / 4; Vj = Q / 2 / Aj; w = n_rpm * math.pi / 30
    m = 62.4 * Q / 32.174                                  # slug/s
    r = solve(["T = m*r*(Vj - w*r)", "W = T*w"], {"m": m, "r": 2.0, "Vj": Vj, "w": w})
    return r


def _p6_53():
    rho = 95e3 / (287 * 293.15); w = 800 * math.pi / 30
    r = solve(["Wsh = rho*Q*w**2*(r2**2 - r1**2)", "V1n = Q/(2*pi*r1*b1)", "V2n = Q/(2*pi*r2*b2)"],
              {"Wsh": 120, "rho": rho, "w": w, "r1": 0.15, "r2": 0.30, "b1": 0.061, "b2": 0.034})
    return {"Q": r["Q"], "V1n": r["V1n"], "V2n": r["V2n"]}


def _p6_58():
    A = lambda d: math.pi * d * d / 4
    V1, V2, V3 = 30 / (1000 * A(0.05)), 22 / (1000 * A(0.10)), 8 / (1000 * A(0.03))
    r = solve(["FRx + P1g*A1 + P2g*A2 = b*(m2*(-V2) - m1*V1)", "FRz = b*m3*V3"],
              {"P1g": 100e3, "P2g": 50e3, "A1": A(0.05), "A2": A(0.10), "b": 1.03, "m1": 30, "m2": 22, "m3": 8, "V1": V1, "V2": V2, "V3": V3})
    return {"FRx": r["FRx"], "FRz": r["FRz"]}


def _cart(t_end=5.0, rho=1000, A=1e-3, Vj=10.0, mc=20.0):
    s = integrate.solve_ivp(lambda t, y: [rho * A * (Vj - y[1]), rho * A * (Vj - y[1]) ** 2 / y[0]], (0, t_end), [mc, 0.0], rtol=1e-11, atol=1e-12)
    return s.y[1, -1]


def _plate(mdot=12.0, mp=10.0, A=1e-3, rho=1000.0):
    Vj = mdot / (rho * A)
    Vss = Vj - math.sqrt(mp * g / (rho * A))
    ev = lambda t, y: y[0] - 0.9 * Vss
    ev.terminal = True
    s = integrate.solve_ivp(lambda t, y: [rho * A * (Vj - y[0]) ** 2 / mp - g], (0, 100), [0.0], events=ev, rtol=1e-11, atol=1e-12)
    return {"mdot_min": math.sqrt(rho * A * mp * g), "V_ss": Vss, "t90": s.t_events[0][0]}


def _plate_ref(mdot=12.0, mp=10.0, A=1e-3, rho=1000.0):
    Vj = mdot / (rho * A); Vss = Vj - math.sqrt(mp * g / (rho * A))
    t90 = integrate.quad(lambda V: mp / (rho * A * (Vj - V) ** 2 - mp * g), 0, 0.9 * Vss)[0]
    return {"mdot_min": math.sqrt(1000 * 1e-3 * 10 * 9.81), "V_ss": Vss, "t90": t90}


def _spr73(theta):
    Vj = 0.06 / 2 / (math.pi * 0.01 ** 2)
    return solve(["0 = m*r*(Vj*cos(th) - w*r)"], {"m": 60, "r": 0.45, "Vj": Vj, "th": math.radians(theta)})["w"] * 30 / math.pi


CASES = [
    P("6-48E", "lawn-sprinkler generator power (US)", "UEE.sprinkler (angular momentum)",
      lambda: {"W_kW": _spr48(250)["W"] * 1.3558179 / 1e3}, ref=lambda: (lambda Vj: {"W_kW": 62.4 * 8 * GAL / 32.174 * 2 * (Vj - 250 * math.pi / 30 * 2)
                                                                                              * 250 * math.pi / 30 * 1.3558179 / 1e3})(4 * GAL / (math.pi * (0.5 / 12) ** 2 / 4)),
      note="statement completed from the PDF page: r = 2 ft, jets 0.5 in, 8 gal/s, 250 rpm"),
    P("6-49E", "stuck sprinkler head: moment (US)", "UEE.sprinkler (angular momentum)", lambda: {"T_lbfft": _spr48(0)["T"]},
      ref=lambda: {"T_lbfft": 62.4 * 8 * GAL / 32.174 * 2 * 4 * GAL / (math.pi * (0.5 / 12) ** 2 / 4)}),
    P("6-50", "three-arm sprinkler with 50 N·m bearing torque: rpm", "UEE.sprinkler (angular momentum)",
      lambda: {"n_rpm": solve(["T0 = m*r*(Vj - w*r)"], {"T0": 50, "m": 40, "r": 0.40, "Vj": 0.04 / 3 / (math.pi * 0.012 ** 2 / 4)})["w"] * 30 / math.pi},
      ref=lambda: {"n_rpm": (0.04 / 3 / (math.pi * 0.012 ** 2 / 4) - 50 / (40 * 0.4)) / 0.4 * 30 / math.pi}, note="r = 40 cm from the PDF text"),
    P("6-53", "centrifugal blower: flow rate and normal velocities", "UEE (Euler turbomachine)", _p6_53,
      ref=lambda: (lambda Q: {"Q": Q, "V1n": Q / (2 * math.pi * 0.15 * 0.061), "V2n": Q / (2 * math.pi * 0.30 * 0.034)})(
          120 / (95e3 / (287 * 293.15) * (800 * math.pi / 30) ** 2 * (0.09 - 0.0225)))),
    P("6-58", "U-section: x- and z-forces on the flanges", "UEE (linear momentum)", _p6_58,
      ref=lambda: {"FRx": 1.03 * (-22 * 22 / (1000 * math.pi * 0.0025) - 30 * 30 / (1000 * math.pi * 0.000625)) - 100e3 * math.pi * 0.000625 - 50e3 * math.pi * 0.0025,
                   "FRz": 1.03 * 8 * 8 / (1000 * math.pi * 0.000225)}, note="Fig. P6-58: diameters 5, 10, 3 cm; gravity neglected"),
    P("6-67E", "levitating box fan: exit velocity, flow, power (US)", "UEE (linear momentum)",
      lambda: (lambda r: {"V": r["V"], "Q": r["Q"], "W_hp": r["W"] / 550})(solve(
          ["F = rho*A*V**2/gc", "Q = A*V", "W = rho*A*V**3/(2*gc)"], {"F": 5, "rho": 0.078, "A": math.pi * 9 / 4, "gc": 32.174}, bounds={"V": (0, 500)})),
      ref=lambda: (lambda V: {"V": V, "Q": math.pi * 9 / 4 * V, "W_hp": 0.078 * math.pi * 9 / 4 * V ** 3 / 2 / 32.174 / 550})(
          math.sqrt(5 * 32.174 / (0.078 * math.pi * 9 / 4)))),
    P("6-69", "jet-driven cart filling with water: V(t)", "ODE (RK45)", lambda: {"V5": _cart()},
      ref=lambda: {"V5": 10 * (1 - 1 / math.sqrt(1 + 2 * 1000 * 1e-3 * 10 * 5 / 20))},
      note="closed form V = V_J[1 − (1 + 2ρAV_J t/m_c)^{-1/2}]; checked with ρ = 1000, A = 10 cm², V_J = 10 m/s, m_c = 20 kg, t = 5 s"),
    P("6-70", "jet-levitated plate: ṁ_min, steady speed, time integral", "ODE (RK45)", _plate, ref=_plate_ref, tol=1e-4,
      note="sample: m_p = 10 kg, A = 10 cm², ṁ = 12 kg/s; t from ∫ m_p dV/[ρA(V_J − V)² − m_p g]"),
    *[P(pid, f"two-arm sprinkler rpm, θ = {th}°", "UEE (angular momentum)", (lambda th=th: lambda: {"n_rpm": _spr73(th)})(),
        ref=(lambda th=th: lambda: {"n_rpm": 0.03 / (math.pi * 1e-4) * math.cos(math.radians(th)) / 0.45 * 30 / math.pi})())
      for pid, th in (("6-73", 0),)],
    P("6-74", "sprinkler rpm vs discharge angle (samples 30° and 60°)", "UEE (angular momentum)",
      lambda: {f"n_{th}": _spr73(th) for th in (30, 60)},
      ref=lambda: {f"n_{th}": 0.03 / (math.pi * 1e-4) * math.cos(math.radians(th)) / 0.45 * 30 / math.pi for th in (30, 60)}),
    P("6-75", "tank propelled by its own jet: acceleration", "SYM (momentum + Torricelli)",
      lambda: (lambda Dt, Do, h, rho, gg: {"ok": float(sp.simplify(rho * sp.pi * Do ** 2 / 4 * 2 * gg * h / (rho * sp.pi * Dt ** 2 / 4 * h) - 2 * gg * (Do / Dt) ** 2) == 0)})(
          *sp.symbols("D D_o h rho g", positive=True)), {"ok": 1.0}, note="a = 2g(D_o/D)² — constant; V = at, x = at²/2"),
]
