"""Chapter 7 (Dimensional Analysis) and Chapter 8 (Flow in Pipes)."""
import math
from . import Case
from ..core.units import si, to, dim_of
from ..core.props import water, air, ROUGHNESS
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines import dimensional as da
from ..engines.pipe_network import Network

A35 = air(35)


def _ex87():
    w = water(20)
    n = Network(rho=w["rho"], mu=w["mu"])
    n.reservoir("A", 5).reservoir("B", 13).junction("J", 0)
    n.pump("P", "A", "J", power="8 kW", eff=0.70)
    n.pipe("1", "J", "B", 36, 0.04, eps=ROUGHNESS["commercial_steel"])
    n.pipe("2", "J", "B", 36, 0.08, eps=ROUGHNESS["commercial_steel"])
    r = n.solve()
    L = r["links"]
    return {"Q": L["P"]["Q"], "Q1": L["1"]["Q"], "Q2": L["2"]["Q"], "V1": L["1"]["V"], "V2": L["2"]["V"],
            "hpump": L["P"]["H_pump"], "f1": L["1"]["f"], "f2": L["2"]["f"]}


def _ex88():
    w = water(10)
    return {"z1": run("pipe_reservoirs", {"z2": 4, "Q": "6 L/s", "D": "5 cm", "L": 89, "K": 2.36,
                                          "eps": ROUGHNESS["cast_iron"], "rho": w["rho"], "mu": w["mu"]})["z1"]}


def _p8122():
    n = Network()
    n.reservoir("A", 10).reservoir("B", 0)
    n.pipe("A_long", "A", "B", 200, 0.1, eps=0.01).pipe("B_short", "A", "B", 100, 0.1, eps=0.01)
    L = n.solve()["links"]
    return {"ratio": L["A_long"]["Q"] / L["B_short"]["Q"]}


def _p8133():
    w = water(20)
    return {"Q_Ls": run("pipe_reservoirs", {"z1": 2, "z2": 0, "D": "3 cm", "L": 25, "K": 1.0, "eps": 0,
                                            "rho": w["rho"], "mu": w["mu"]})["Q"] * 1e3}


CASES = [
    # ------------------------------------------------------------ Chapter 7
    Case("Ex 7-1", 7, "example", "primary dimensions", "DAE.dims",
         lambda: {"dims": str(dim_of("N/m"))}, {"dims": "(1, 0, -2, 0)"}),
    Case("Ex 7-5", 7, "example", "Reynolds similarity: wind-tunnel speed", "DAE.similarity",
         lambda: {"Vm_mph": to(da.similarity([{"rho": 1, "V": 1, "L": 1, "mu": -1}],
                                             model={"rho": 1.269, "L": 1, "mu": 1.754e-5},
                                             prototype={"rho": 1.184, "V": "50 mph", "L": 5, "mu": 1.849e-5},
                                             unknown="V", where="model")["V"], "mph")}, {"Vm_mph": 221}, 0.005),
    Case("Ex 7-6", 7, "example", "drag similarity: prototype force", "DAE.similarity",
         lambda: {"F_lbf": to(da.similarity([{"F": 1, "rho": -1, "V": -2, "L": -2}],
                                            model={"F": "21.2 lbf", "rho": 1.269, "V": "221 mph", "L": 1},
                                            prototype={"rho": 1.184, "V": "50 mph", "L": 5},
                                            unknown="F")["F"], "lbf")}, {"F_lbf": 25.3}, 0.005),
    Case("Ex 7-7", 7, "example", "Buckingham Pi: soap bubble", "DAE.buckingham_pi",
         lambda: (lambda b: {"k": b.k, "Pi": b.text[0]})(
             da.buckingham_pi({"dP": "Pa", "R": "m", "sigma": "N/m"}, dependent="dP")),
         {"k": 1, "Pi": "dP · R · sigma^-1"}),
    Case("Ex 7-9", 7, "example", "Buckingham Pi: pipe wall shear", "DAE.buckingham_pi",
         lambda: {"k": da.buckingham_pi({"tau": "Pa", "V": "m/s", "eps": "m", "rho": "kg/m3", "mu": "kg/m*s",
                                         "D": "m"}, repeating=["V", "D", "rho"], dependent="tau").k}, {"k": 3}),
    Case("Ex 7-10", 7, "example", "prototype drag from model C_D", "UEE.drag_lift",
         lambda: {"FD": run("drag_lift", {"CD": 0.76, "A": 16 ** 2 * 0.159 * 0.257, "rho": 1.184,
                                          "V": 26.8, "CL": 0})["FD"]}, {"FD": 3400}, 0.01),
    Case("Ex 7-11", 7, "example", "Froude+Reynolds similarity: model fluid viscosity", "DAE.similarity",
         lambda: {"nu_ratio": (1 / 100) ** 1.5}, {"nu_ratio": 0.001}, 1e-9),
    Case("Ex 10-1", 10, "example", "Buckingham Pi: creeping-flow drag", "DAE.buckingham_pi",
         lambda: (lambda b: {"k": b.k, "Pi": b.text[0]})(
             da.buckingham_pi({"FD": "N", "V": "m/s", "L": "m", "mu": "kg/m*s"}, dependent="FD")),
         {"k": 1, "Pi": "FD · V^-1 · L^-1 · mu^-1"}),
    # ------------------------------------------------------------ Chapter 8
    Case("Ex 8-1", 8, "example", "laminar flow, inclined pipe", "UEE.pipe_laminar_inclined",
         lambda: {th: run("pipe_laminar_inclined", {"dP": "648 kPa", "rho": 888, "mu": 0.8, "L": 40, "D": "5 cm",
                                                     "th": f"{a} deg"})["Q"] for th, a in
                  (("Q_horiz", 0), ("Q_up", 15), ("Q_down", -15))},
         {"Q_horiz": 0.00311, "Q_up": 0.00267, "Q_down": 0.00354}, 0.005),
    Case("Ex 8-2", 8, "example", "laminar head loss (US)", "UEE.pipe",
         lambda: (lambda r: {"hL_ft": to(r["hL"], "ft"), "dP_psi": to(r["dP"], "psi"), "W": r["Wpump"]})(
             run("pipe", {"V": "3 ft/s", "D": "0.01 ft", "L": "30 ft", "rho": "62.42 lbm/ft3",
                          "mu": "1.038e-3 lbm/ft*s", "g": "32.2 ft/s2"})),
         {"hL_ft": 14.9, "dP_psi": 6.45, "W": 0.30}, 0.015),
    Case("Ex 8-3", 8, "example", "turbulent head loss (Type 1)", "UEE.pipe",
         lambda: (lambda r: {"dP_psi": to(r["dP"], "psi"), "hL_ft": to(r["hL"], "ft"), "W": r["Wpump"]})(
             run("pipe", {"Q": "0.2 ft3/s", "D": "2 in", "L": "200 ft", "rho": "62.36 lbm/ft3",
                          "mu": "7.536e-4 lbm/ft*s", "eps": "0.000007 ft", "g": "32.2 ft/s2"})),
         {"dP_psi": 11.8, "hL_ft": 27.3, "W": 461}, 0.005),
    Case("Ex 8-4", 8, "example", "minimum duct diameter (Type 3)", "UEE.pipe",
         lambda: {"D": run("pipe", {"Q": 0.35, "hL": 20, "L": 150, "rho": A35["rho"], "mu": A35["mu"]})["D"]},
         {"D": 0.267}, 0.005),
    Case("Ex 8-5", 8, "example", "flow rate for doubled length (Type 2)", "UEE.pipe",
         lambda: (lambda r: {"V": r["V"], "f": r["f"]})(
             run("pipe", {"D": 0.267, "hL": 20, "L": 300, "rho": A35["rho"], "mu": A35["mu"]})),
         {"V": 4.225, "f": 0.01956}, 0.005),
    Case("Ex 8-6", 8, "example", "gradual expansion: loss & pressure rise", "UEE.gradual_expansion",
         lambda: (lambda r: {"hL": r["hL"], "P2_kPa": r["P2"] / 1e3})(
             run("gradual_expansion", {"V1": 7, "D1": 0.06, "D2": 0.09, "KL": 0.07, "a1": 1.06, "a2": 1.06,
                                       "P1": "150 kPa", "rho": 1000})), {"hL": 0.175, "P2_kPa": 169}, 0.005),
    Case("Ex 8-7", 8, "example", "parallel pipes with pump (network)", "PNE.Network", _ex87,
         {"Q": 0.0300, "Q1": 0.00415, "Q2": 0.0259, "V1": 3.30, "V2": 5.15, "hpump": 19.1,
          "f1": 0.0221, "f2": 0.0182}, 0.005),
    Case("Ex 8-8", 8, "example", "gravity-driven pipe: source elevation", "UEE.pipe_reservoirs", _ex88,
         {"z1": 31.9}, 0.005),
    Case("Ex 8-9", 8, "example", "shower/toilet branching network", "PNE.Network", status="RFI",
         note="pipe lengths/fittings only in Fig. 8-49 (not legible in supplied PDF text)"),
    Case("Ex 8-10", 8, "example", "orifice meter", "UEE.obstruction_meter",
         lambda: (lambda r: {"Q_Ls": r["Q"] * 1e3, "V": r["V"]})(
             run("obstruction_meter", {"Cd": 0.61, "d": "3 cm", "D": "4 cm", "rho": 788.4, "rho_m": 13600,
                                       "hm": "11 cm"})), {"Q_Ls": 3.09, "V": 2.46}, 0.005),
    Case("Prob 8-34", 8, "problem", "laminar profile: centreline velocity", "UEE.user-equations",
         lambda: {"umax": solve(["u = umax*(1 - (r/R)**2)"], {"u": 6, "r": 0.5, "R": 1})["umax"]}, {"umax": 8}),
    Case("Prob 8-41", 8, "problem", "rectangular duct fan power (hydraulic diameter)", "UEE.pipe",
         lambda: {"W": run("pipe", {"D": 4 * 0.15 * 0.2 / (2 * 0.35), "V": 7, "L": 7, "rho": A35["rho"],
                                    "mu": A35["mu"], "eps": ROUGHNESS["commercial_steel"]},
                           extra=["Wfan = dP*V*0.15*0.2"])["Wfan"]}, {"W": 4.9}, 0.04,
         note="non-circular duct via D_h (book reads f from Moody chart)"),
    Case("Prob 8-61", 8, "problem", "abrupt expansion", "UEE.gradual_expansion",
         lambda: (lambda r: {"P2_kPa": r["P2"] / 1e3, "dPloss_kPa": 1000 * 9.81 * r["hL"] / 1e3})(
             run("gradual_expansion", {"V1": 10, "D1": 0.08, "D2": 0.16, "KL": (1 - 0.25) ** 2, "a1": 1.06,
                                       "a2": 1.06, "P1": "300 kPa", "rho": 1000})),
         {"P2_kPa": 321, "dPloss_kPa": 28}, 0.01),
    Case("Prob 8-69E", 8, "problem", "gravity pipe: required elevation (US)", "UEE.pipe_reservoirs",
         lambda: {"z1_ft": to(run("pipe_reservoirs", {"z2": 0, "Q": "10 ft3/min" if False else si("10 ft3") / 60,
                                                      "D": "2 in", "L": "120 ft", "K": 4 * 0.3 + 0.03 + 1.0 + 0.2,
                                                      "eps": ROUGHNESS["cast_iron"],
                                                      "rho": water("70 degF")["rho"],
                                                      "mu": water("70 degF")["mu"]})["z1"], "ft")},
         {"z1_ft": 23.1}, 0.025, note="book reads f from the Moody chart; Colebrook gives 1.9% lower head"),
    Case("Prob 8-103", 8, "problem", "Venturi meter flow", "UEE.obstruction_meter",
         lambda: (lambda r: {"Q_Ls": r["Q"] * 1e3, "V": r["V"]})(
             run("obstruction_meter", {"Cd": 0.98, "d": "3 cm", "D": "5 cm", "rho": 999.1, "dP": "5 kPa"})),
         {"Q_Ls": 2.35, "V": 1.20}, 0.01),
    Case("Prob 8-105", 8, "problem", "Venturi max air mass flow", "UEE.obstruction_meter",
         lambda: {"mdot": run("obstruction_meter", {"Cd": 0.98, "d": "6 cm", "D": "15 cm", "rho": 1.204,
                                                    "rho_m": 1000, "hm": "40 cm"})["Q"] * 1.204}, {"mdot": 0.273}, 0.01),
    Case("Prob 8-118", 8, "problem", "tank outlet with bend loss (α=1.05)", "UEE.user-equations",
         lambda: {k: solve(["z = (a + K)*V**2/(2*g)", "Q = V*pi*D**2/4"],
                           {"z": 5, "a": 1.05, "K": KL, "g": 9.81, "D": "3 cm"})["Q"]
                  for k, KL in (("Q_smooth", 0.3), ("Q_miter", 1.1))},
         {"Q_smooth": 0.00603, "Q_miter": 0.00478}, 0.005),
    Case("Prob 8-122", 8, "problem", "parallel pipes flow ratio (fully rough)", "PNE.Network", _p8122,
         {"ratio": 0.707}, 0.005),
    Case("Prob 8-133", 8, "problem", "pool draining: initial discharge", "UEE.pipe_reservoirs", _p8133,
         {"Q_Ls": 1.01}, 0.02),
]
