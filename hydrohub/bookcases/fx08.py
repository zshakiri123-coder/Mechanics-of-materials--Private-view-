"""Chapter 8 items completed from the PDF pages (Ex 8-9 network, Figs. P8-43, P8-76E, P8-86E, P8-100E,
P8-105/107, P8-117, P8-119/120, 8-131E)."""
import math
from scipy import optimize
from . import P
from ..core.props import water, ROUGHNESS
from ..engines.relations import run
from ..engines.equation_engine import solve
from .pr08 import sj, ref_pipe
from .pr08b import _siphon

g = 9.81
CI = ROUGHNESS["cast_iron"]
EPS_CU = 1.5e-6
A15 = math.pi * 0.015 ** 2 / 4


def _ex8_9():
    base = {"rho": 998, "nu": 1.004e-6, "eps": EPS_CU, "D": 0.015, "g": g, "A": A15}
    a = solve(["18.4 = (f*11/D + 24.7)*V**2/(2*g)", "f = fD(V*D/nu, eps/D)", "Q = V*A"], base, bounds={"V": (0.1, 20)})
    b = solve(["18.4 = f1*5/D*V1**2/(2*g) + (f2*6/D + 24.7)*V2**2/(2*g)",
               "19.4 = f1*5/D*V1**2/(2*g) + (f3*1/D + 26.9)*V3**2/(2*g)",
               "V1 = V2 + V3", "f1 = fD(V1*D/nu, eps/D)", "f2 = fD(V2*D/nu, eps/D)", "f3 = fD(V3*D/nu, eps/D)"], base,
              bounds={"V1": (0.1, 20), "V2": (0.05, 20), "V3": (0.05, 20)}, guesses={"V1": 5, "V2": 2.4, "V3": 2.6})
    return {"Qa_Ls": a["Q"] * 1e3, "Q1_Ls": b["V1"] * A15 * 1e3, "Q2_Ls": b["V2"] * A15 * 1e3, "Q3_Ls": b["V3"] * A15 * 1e3}


def _laminar_incl(theta_deg):
    return run("pipe_laminar_inclined", {"D": 0.015, "L": 15, "mu": 0.24, "rho": 876, "dP": 47e3, "th": f"{theta_deg} deg"})["Q"]


def _laminar_ref(theta_deg):
    return math.pi * 0.015 ** 4 * (47e3 - 876 * g * 15 * math.sin(math.radians(theta_deg))) / (128 * 0.24 * 15)


W70 = water("70 degF")


def _p8_76E(D_in=5.0, eng=True):
    D, L, Q = D_in * 0.0254, 125 * 0.3048, 1.5 * 0.3048 ** 3
    V = Q / (math.pi * D * D / 4); Vr = 6 * 0.3048
    if eng:
        hL = run("pipe", {"Q": Q, "D": D, "L": L, "K": 3 * 0.3 + 1.0, "eps": 0, "rho": W70["rho"], "mu": W70["mu"]})["hL"]
    else:
        hL = ref_pipe(Q, D, L, W70["rho"], W70["mu"], 0, 3 * 0.3 + 1.0)["hL"]
    hp = 12 * 0.3048 - Vr ** 2 / (2 * g) + hL
    return W70["rho"] * g * Q * hp / 0.70 / 1e3


def _orifice(h_in, eng=True):
    dP = (13.6 - 1) * 62.36 * 32.174 * h_in / 12          # lbm/(ft s²) → lbf/ft² × gc
    if eng:
        return run("obstruction_meter", {"Cd": 0.61, "d": 2 / 12, "D": 4 / 12, "dP": dP / 32.174 * 47.880259 / 47.880259 * 32.174, "rho": 62.36})["Q"]
    beta = 0.5; A0 = math.pi * (2 / 12) ** 2 / 4
    return 0.61 * A0 * math.sqrt(2 * dP / (62.36 * (1 - beta ** 4)))


def _venturi(rho, D, d, dP, Cd=0.98):
    return run("obstruction_meter", {"Cd": Cd, "d": d, "D": D, "dP": dP, "rho": rho})["Q"]


def _venturi_ref(rho, D, d, dP, Cd=0.98):
    b = d / D
    return Cd * math.pi * d * d / 4 * math.sqrt(2 * dP / (rho * (1 - b ** 4)))


W15 = water(15)


def _p8_120(D2=0.04, eng=True):
    Q = 0.018
    if eng:
        h1 = run("pipe", {"Q": Q, "D": 0.06, "L": 20, "K": 0.5, "eps": CI, "rho": W15["rho"], "mu": W15["mu"]})["hL"]
        h2 = run("pipe", {"Q": Q, "D": D2, "L": 35, "K": 0.0, "eps": CI, "rho": W15["rho"], "mu": W15["mu"]})["hL"]
    else:
        h1 = ref_pipe(Q, 0.06, 20, W15["rho"], W15["mu"], CI, 0.5)["hL"]; h2 = ref_pipe(Q, D2, 35, W15["rho"], W15["mu"], CI)["hL"]
    V2 = Q / (math.pi * D2 ** 2 / 4)
    hp = V2 ** 2 / (2 * g) + h1 + h2 - 30
    return {"hp": hp, "W_kW": W15["rho"] * g * Q * hp / 1e3}


def _p8_119(eng=True):
    mdot, L, f, eta, years = 10000, 10e3, 0.015, 0.8, 30
    hours = 24 * 365 * years
    if eng:
        def cost(D):
            W = run("pipe", {"Q": mdot / 1000, "D": D, "L": L, "rho": 1000, "mu": 1e-3, "eps": 0})["Wpump"]
            Wf = W * f / run("pipe", {"Q": mdot / 1000, "D": D, "L": L, "rho": 1000, "mu": 1e-3, "eps": 0})["f"]   # use f = 0.015
            return 1e6 * D * D + Wf / eta / 1e3 * hours * 0.06
        return {"D_opt": optimize.minimize_scalar(cost, bounds=(0.3, 10), method="bounded", options={"xatol": 1e-8}).x}
    a = 8 * 1000 * f * L * (mdot / 1000) ** 3 / (math.pi ** 2 * eta) / 1e3 * hours * 0.06
    return {"D_opt": (5 * a / 2e6) ** (1 / 7)}


CASES = [
    P("Ex 8-9", "shower flow before and after flushing the toilet", "UEE (12-equation network)", _ex8_9,
      {"Qa_Ls": 0.53, "Q1_Ls": 0.90, "Q2_Ls": 0.42, "Q3_Ls": 0.48}, tol=0.02, note="Fig. 8-49 data; book rounds to 2 digits"),
    P("8-43", "oil discharge: horizontal, 8° up, 8° down", "UEE.pipe_laminar_inclined",
      lambda: {"Q_h": _laminar_incl(0), "Q_up": _laminar_incl(8), "Q_dn": _laminar_incl(-8)},
      ref=lambda: {"Q_h": _laminar_ref(0), "Q_up": _laminar_ref(8), "Q_dn": _laminar_ref(-8)}, tol=0.005,
      note="Fig. P8-43: 15 m, 1.5 cm, 135 kPa → 88 kPa"),
    P("8-76E", "river pump power with dynamic-pressure inlet (US)", "UEE.pipe", lambda: {"W_kW": _p8_76E()}, ref=lambda: {"W_kW": _p8_76E(eng=False)},
      tol=0.02, note="ΣK = 3×0.3 + exit 1.0; river velocity head credited at the inlet; Δz = 12 ft"),
    P("8-77E", "pump power vs pipe diameter (samples 4 and 10 in)", "UEE.pipe",
      lambda: {f"W_{d}": _p8_76E(d) for d in (4, 10)}, ref=lambda: {f"W_{d}": _p8_76E(d, eng=False) for d in (4, 10)}, tol=0.02),
    P("8-86E", "clothes-dryer vent: flow with a 15-ft duct at constant fan power", "UEE (energy, constant power)",
      lambda: {"Q2": solve(["Q1**3 = Q2**3*(1 + f*L/D + KL)"], {"Q1": 1.2, "f": 0.019, "L": 15, "D": 5 / 12, "KL": 0.9}, bounds={"Q2": (0.01, 2)})["Q2"]},
      ref=lambda: {"Q2": 1.2 / (1 + 0.019 * 15 / (5 / 12) + 0.9) ** (1 / 3)}, note="fan power = ṁV²/2 at the free vent"),
    P("8-100E", "orifice meter, 6-in Hg differential (US)", "UEE.obstruction_meter", lambda: {"Q": _orifice(6)}, ref=lambda: {"Q": _orifice(6, False)},
      note="C_d = 0.61, β = 0.5"),
    P("8-101E", "same with 9-in differential", "UEE.obstruction_meter", lambda: {"Q": _orifice(9)}, ref=lambda: {"Q": _orifice(9, False)}),
    P("8-105", "air Venturi: maximum mass flow", "UEE.obstruction_meter",
      lambda: {"m": 1.204 * _venturi(1.204, 0.15, 0.06, (1000 - 1.204) * g * 0.40)}, {"m": 0.273}, tol=0.005),
    P("8-106", "same with a 7.5-cm neck", "UEE.obstruction_meter",
      lambda: {"m": 1.204 * _venturi(1.204, 0.15, 0.075, (1000 - 1.204) * g * 0.40)},
      ref=lambda: {"m": 1.204 * _venturi_ref(1.204, 0.15, 0.075, (1000 - 1.204) * g * 0.40)}),
    P("8-107", "vertical propane Venturi", "UEE.obstruction_meter", lambda: {"Q": _venturi(514.7, 0.08, 0.05, 7000)},
      ref=lambda: {"Q": _venturi_ref(514.7, 0.08, 0.05, 7000)}, note="the gage reads the piezometric difference directly"),
    P("8-117", "equivalent diameter of a reentrant pipe", "UEE.user-equations",
      lambda: {"Deq_cm": 100 * solve(["Deq = D*(1 + KL + f*L/D)**(-0.25)"], {"D": 0.04, "KL": 0.8, "f": 0.018, "L": 10})["Deq"]},
      ref=lambda: {"Deq_cm": 4 * (1 + 0.8 + 0.018 * 10 / 0.04) ** -0.25}),
    P("8-119", "geothermal pipeline: optimum diameter", "UEE.pipe + optimiser", lambda: _p8_119(True), ref=lambda: _p8_119(False), tol=0.005,
      note="ρ = 1000 kg/m³, f = 0.015, 30 years × 24 h × 365 d at $0.06/kWh, cost = 10⁶D²"),
    P("8-120", "series pipes with a pump: head and power", "UEE.pipe", lambda: _p8_120(0.04), ref=lambda: _p8_120(0.04, False), tol=0.02,
      note="Fig. P8-120: 20 m × 6 cm, 35 m × 4 cm, 30 m head, sharp entrance; exit velocity head kept (α = 1)"),
    P("8-121", "pumping head vs second-pipe diameter (samples 5 and 10 cm)", "UEE.pipe",
      lambda: {f"hp_{d}": _p8_120(d / 100)["hp"] for d in (5, 10)}, ref=lambda: {f"hp_{d}": _p8_120(d / 100, False)["hp"] for d in (5, 10)}, tol=0.03),
    P("8-131E", "siphon with the full 12-ft tube: fill times (US)", "UEE.pipe_reservoirs",
      lambda: {"t_full": _siphon(4, L_ft=12), "t_empty": _siphon(3, L_ft=12)},
      ref=lambda: {"t_full": _siphon(4, L_ft=12, eng=False), "t_empty": _siphon(3, L_ft=12, eng=False)}, tol=0.01),
]
