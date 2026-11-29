"""Chapter 5 (Mass, Bernoulli, Energy) and Chapter 6 (Momentum)."""
import math
import sympy as sp
from . import Case
from ..core.units import si, to
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines import cv_momentum as cv

BERN_PIPE = ["P1/(rho*g) + V1**2/(2*g) = P2/(rho*g) + V2**2/(2*g)", "Q = V1*pi*D1**2/4", "Q = V2*pi*D2**2/4"]


def _beta_laminar():
    y = sp.symbols("y", positive=True)       # y = r/R
    u = 2 * (1 - y ** 2)                     # V/Vavg
    return float(sp.integrate(u ** 2 * 2 * y, (y, 0, 1)))


def _flange():
    Q = si("18.5 gpm"); D = si("0.065 ft"); A = math.pi * D * D / 4; rho = si("62.3 lbm/ft3")
    V = Q / A
    r = cv.solve_cv([cv.port("in", (1, 0, 0), V=V, A=A, rho=rho, P_gage="13 psi"),
                     cv.port("out", (0, 0, -1), V=V, A=A, rho=rho)],
                    body_forces=[((0, 0, -si("12.8 lbf")), (0, 0, 0))])
    return {"FRx_lbf": to(r.FRx, "lbf"), "FRz_lbf": to(r.FRz, "lbf")}


def _bending():
    D = 0.1; A = math.pi * D * D / 4; V = 3.0
    w = 12 * 9.81
    r = cv.solve_cv([cv.port("in", (0, 0, 1), V=V, A=A, r=(0, 0, 0)),
                     cv.port("out", (1, 0, 0), V=V, A=A, r=(1, 0, 2))],
                    body_forces=[((0, 0, -w * 1.0), (0.5, 0, 2))], moment_point=(0, 0, 0))
    L = solve(["(L/2)*L*w = r2*mdot*V2"], {"w": w, "r2": 2, "mdot": 1000 * V * A, "V2": V})["L"]
    return {"M_A": abs(r.MR[1]), "L": L}


CASES = [
    Case("Ex 5-1", 5, "example", "continuity (nozzle)", "UEE.continuity",
         lambda: (lambda r: {"Q_Ls": r["Q"] * 1e3, "V2": r["V2"]})(
             run("continuity", {"Q": si("10 gal") / 50, "D1": "2 cm", "D2": "0.8 cm", "rho": 1000})),
         {"Q_Ls": 0.757, "V2": 15.1}),
    Case("Ex 5-2", 5, "example", "tank draining time", "UEE.tank_drain",
         lambda: {"t": run("tank_drain", {"h0": "4 ft", "h2": "2 ft", "Dtank": "3 ft", "Djet": "0.5 in",
                                          "g": "32.2 ft/s2"})["t"]}, {"t": 757}),
    Case("Ex 5-3", 5, "example", "turbine–generator efficiencies", "UEE.turbine_gen",
         lambda: (lambda r: {"eta_o": r["eta_overall"], "eta_t": r["eta_turb"], "Wsh_kW": r["Wshaft"] / 1e3})(
             run("turbine_gen", {"mdot": 5000, "h": 50, "Welec": "1862 kW", "eta_gen": 0.95})),
         {"eta_o": 0.76, "eta_t": 0.80, "Wsh_kW": 1964}, 0.005),
    Case("Ex 5-5", 5, "example", "Bernoulli: jet height", "UEE.bernoulli",
         lambda: {"z2": run("bernoulli", {"P1": "400 kPa", "V1": 0, "z1": 0, "P2": 0, "V2": 0, "rho": 1000})["z2"]},
         {"z2": 40.8}),
    Case("Ex 5-6", 5, "example", "Torricelli", "UEE.torricelli",
         lambda: {"V": run("torricelli", {"h": 5})["V"]}, {"V": 9.9}),
    Case("Ex 5-7b", 5, "example", "siphon minimum pressure", "UEE.bernoulli",
         lambda: {"P3_kPa": run("bernoulli", {"P1": "101.3 kPa", "V1": 0, "z1": 0, "V2": 0, "z2": 2.75,
                                              "rho": 750})["P2"] / 1e3}, {"P3_kPa": 81.1}),
    Case("Ex 5-7a", 5, "example", "siphon time (book used D=5 mm)", "UEE.user-equations",
         lambda: {"t": solve(["V = sqrt(2*g*h)", "Q = V*pi*D**2/4", "t = Vol/Q"],
                             {"g": 9.81, "h": 0.75, "D": "5 mm", "Vol": "4 L"})["t"]}, {"t": 53.1}, 0.01,
         note="PDF statement says 4 mm, book solution uses Q=0.0753 L/s which corresponds to 5 mm"),
    Case("Ex 5-8", 5, "example", "Pitot tube", "UEE.torricelli",
         lambda: {"V": run("torricelli", {"h": "12 cm"})["V"]}, {"V": 1.53}),
    Case("Ex 5-9a", 5, "example", "hurricane storm surge (manometry)", "UEE.user-equations",
         lambda: {"h_ft": to(solve(["rHg*dh = rsw*h"], {"rHg": "848 lbm/ft3", "dh": "8 inHg" if False else "8 in",
                                                      "rsw": "64 lbm/ft3"})["h"], "ft")}, {"h_ft": 8.83}, 0.005),
    Case("Ex 5-9b", 5, "example", "dynamic head of 155 mph wind", "UEE.user-equations",
         lambda: {"h_air_ft": to(solve(["h = V**2/(2*g)"], {"V": "155 mph", "g": "32.2 ft/s2"})["h"], "ft")},
         {"h_air_ft": 803}, 0.005),
    Case("Ex 5-12", 5, "example", "pump efficiency & frictional heating", "UEE.user-equations",
         lambda: (lambda r: {"eta": r["eta"], "dT": r["dT"]})(
             solve(["Wsh = eta_m*We", "Wu = Q*(P2 - P1)", "eta = Wu/Wsh", "dT = (Wsh - Wu)/(rho*Q*c)"],
                   {"eta_m": 0.9, "We": "15 kW", "Q": "50 L/s", "P1": "100 kPa", "P2": "300 kPa",
                    "rho": 1000, "c": 4180})), {"eta": 0.741, "dT": 0.017}, 0.02),
    Case("Ex 5-13", 5, "example", "hydroelectric power", "UEE.hydro_power",
         lambda: {"We_MW": run("hydro_power", {"Q": 100, "z1": 120, "hL": 35, "eta": 0.8})["Welec"] / 1e6},
         {"We_MW": 66.7}),
    Case("Ex 5-14", 5, "example", "fan selection (energy eq., α=1.10)", "UEE.user-equations",
         lambda: (lambda r: {"We": r["We"], "dP": r["dP"]})(
             solve(["Q = Vol/t", "mdot = rho*Q", "V = Q/(pi*D**2/4)", "Wu = mdot*a2*V**2/2", "We = Wu/eta",
                    "dP = rho*Wu/mdot"], {"Vol": 0.12 * 0.4 * 0.4 / 2, "t": 1, "rho": 1.2, "D": "5 cm",
                                          "a2": 1.10, "eta": 0.30})), {"We": 0.50, "dP": 15.8}, 0.015),
    Case("Ex 5-15", 5, "example", "pumping: head loss", "UEE.energy_eq",
         lambda: (lambda r: {"hL": r["hL"], "Wloss_kW": r["Wloss"] / 1e3})(
             run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 0, "z1": 0, "z2": 45, "Q": 0.03, "rho": 1000,
                               "Wpump_u": "20 kW", "hturb": 0, "Wturb_e": 0})), {"hL": 23.0, "Wloss_kW": 6.76}),
    Case("Prob 5-7", 5, "problem", "compressible continuity (nozzle)", "UEE.user-equations",
         lambda: (lambda r: {"mdot": r["mdot"], "A2_cm2": r["A2"] * 1e4})(
             solve(["mdot = r1*V1*A1", "mdot = r2*V2*A2"], {"r1": 2.21, "V1": 30, "A1": "80 cm2",
                                                          "r2": 0.762, "V2": 180})), {"mdot": 0.530, "A2_cm2": 38.7}),
    Case("Prob 5-19", 5, "problem", "river mechanical energy", "UEE.user-equations",
         lambda: {"W_MW": solve(["W = rho*Q*(V**2/2 + g*h)"], {"rho": 1000, "Q": 500, "V": 3, "g": 9.81,
                                                               "h": 90})["W"] / 1e6}, {"W_MW": 444}),
    Case("Prob 5-23E", 5, "problem", "pump efficiency from temperature rise", "UEE.user-equations",
         lambda: {"eta": solve(["eta = 1 - rho*Q*c*dT/W"], {"rho": "62.4 lbm/ft3", "Q": "1.5 cfs",
                                                            "c": 4186.8, "dT": "0.072 dF", "W": "27 hp"})["eta"]},
         {"eta": 0.647}),
    Case("Prob 5-41", 5, "problem", "Torricelli (gas tank)", "UEE.torricelli",
         lambda: {"V": run("torricelli", {"h": 0.3})["V"]}, {"V": 2.43}),
    Case("Prob 5-45", 5, "problem", "pressurised tank discharge", "UEE.bernoulli",
         lambda: {"Q": run("bernoulli", {"P1": "200 kPa", "V1": 0, "z1": 3, "P2": 0, "z2": 0, "rho": 1000},
                           extra=["Q = V2*pi*0.1**2/4"])["Q"]}, {"Q": 0.168}),
    Case("Prob 5-49E", 5, "problem", "Bernoulli + mercury manometer", "UEE.user-equations",
         lambda: {"h_in": to(solve(BERN_PIPE + ["P1 - P2 = (rm - rho)*g*h"],
                                   {"rho": "62.4 lbm/ft3", "rm": "847 lbm/ft3", "g": 9.81, "Q": "1 gal",
                                    "D1": "4 in", "D2": "2 in", "P2": 0})["h"], "in")}, {"h_in": 0.52}),
    Case("Prob 5-59", 5, "problem", "pressurised tank jet height", "UEE.bernoulli",
         lambda: {"z2": run("bernoulli", {"P1": "2 atm", "V1": 0, "z1": 20, "P2": 0, "V2": 0, "rho": 1000})["z2"]},
         {"z2": 40.7}),
    Case("Prob 5-61E", 5, "problem", "Pitot-static air velocity", "UEE.user-equations",
         lambda: {"V_fts": to(solve(["rho = P/(R*T)", "V = sqrt(2*dP/rho)"],
                                    {"P": "13.4 psi", "R": 287.0, "T": "70 degF", "dP": "0.15 psi"})["V"], "ft/s")},
         {"V_fts": 143}),
    Case("Prob 5-71E", 5, "problem", "hydro plant minimum flow", "UEE.user-equations",
         lambda: {"mdot_lbm": to(solve(["We = eta*mdot*g*h"], {"We": "100 kW", "eta": 0.83, "g": 9.81,
                                                               "h": "240 ft"})["mdot"], "lbm")}, {"mdot_lbm": 370}),
    Case("Prob 5-74", 5, "problem", "pump mechanical efficiency", "UEE.energy_eq",
         lambda: {"eta": run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 0, "z1": 0, "z2": 25, "hL": 7,
                                           "Q": "25 L/s", "rho": 1000, "hturb": 0},
                             extra=["eta = Wpump_u/10000"])["eta"]}, {"eta": 0.785}),
    Case("Prob 5-77", 5, "problem", "reducer head loss (α = 1.05)", "UEE.energy_eq",
         lambda: {"hL": run("energy_eq", {"P1": "470 kPa", "P2": "440 kPa", "z1": 0, "z2": 0, "a1": 1.05,
                                          "a2": 1.05, "rho": 1000, "hpump": 0, "hturb": 0, "Q": 0.035},
                            extra=["Q = V1*pi*0.15**2/4", "Q = V2*pi*0.08**2/4"])["hL"]}, {"hL": 0.68}),
    Case("Prob 5-81", 5, "problem", "valve head loss & power", "UEE.user-equations",
         lambda: (lambda r: {"hL": r["hL"], "W": r["W"]})(
             solve(["hL = dP/(rho*g)", "W = Q*dP"], {"dP": "2 kPa", "rho": 1000, "g": 9.81, "Q": "20 L/s"})),
         {"hL": 0.204, "W": 40}),
    Case("Prob 5-92", 5, "problem", "nozzle exit density", "UEE.user-equations",
         lambda: {"r2": solve(["r1*A1*V1 = r2*A2*V2"], {"r1": 4.18, "A1": 2, "A2": 1, "V1": 120, "V2": 380})["r2"]},
         {"r2": 2.64}),
    Case("Prob 5-95", 5, "problem", "air flow reducer water manometer", "UEE.user-equations",
         lambda: {"h_cm": solve(BERN_PIPE + ["P1 - P2 = (rm - rho)*g*h"],
                                {"rho": 1.2, "rm": 1000, "g": 9.81, "Q": "200 L/s", "D1": "20 cm",
                                 "D2": "10 cm", "P2": 0})["h"] * 100}, {"h_cm": 3.7}),
    Case("Prob 5-102", 5, "problem", "tank drain with head loss", "UEE.energy_eq",
         lambda: {"V2": run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "z1": 2, "z2": 0, "hL": 1.5, "hpump": 0,
                                          "hturb": 0, "rho": 1000})["V2"]}, {"V2": 3.13}),
    # ------------------------------------------------------------ Chapter 6
    Case("Ex 6-1", 6, "example", "momentum-flux correction (laminar)", "SYM.integral",
         lambda: {"beta": _beta_laminar()}, {"beta": 4 / 3}, 1e-9),
    Case("Ex 6-2", 6, "example", "deflector elbow anchoring force", "UEE.momentum_bend",
         lambda: (lambda r: {"P1g_kPa": r["P1g"] / 1e3, "FRx": r["FRx"], "FRz": r["FRz"]})(
             run("momentum_bend", {"mdot": 14, "rho": 1000, "A1": "113 cm2", "A2": "7 cm2", "th": "30 deg",
                                   "beta": 1.03},
                 extra=["P1g/(rho*9.81) + V1**2/(2*9.81) = V2**2/(2*9.81) + 0.3"])),
         {"P1g_kPa": 202.2, "FRx": -2053, "FRz": 144}, 0.005),
    Case("Ex 6-3", 6, "example", "reversing elbow", "UEE.momentum_bend",
         lambda: {"FRx": run("momentum_bend", {"mdot": 14, "rho": 1000, "A1": "113 cm2", "A2": "7 cm2",
                                               "th": math.pi, "beta": 1.03, "P1g": 202200})["FRx"]},
         {"FRx": -2591}, 0.005),
    Case("Ex 6-4", 6, "example", "jet on stationary plate", "UEE.user-equations",
         lambda: {"FR": solve(["FR = beta*mdot*V1"], {"beta": 1, "mdot": 10, "V1": 20})["FR"]}, {"FR": 200}),
    Case("Ex 6-5", 6, "example", "wind turbine efficiency and mast force", "UEE.wind_turbine",
         lambda: (lambda r: {"eta": r["eta"], "FR_lbf": to(r["FR"], "lbf")})(
             run("wind_turbine", {"rho": "0.076 lbm/ft3", "V1": "7 mph", "D": "30 ft", "Welec": "0.4 kW"},
                 extra=["Welec = mdot*(V1**2 - V2**2)/2"])), {"eta": 0.326, "FR_lbf": 31.5}, 0.01),
    Case("Ex 6-6", 6, "example", "satellite thrust", "UEE.rocket",
         lambda: (lambda r: {"a": r["a"], "dV": r["dV"], "F_kN": r["Fth"] / 1e3})(
             run("rocket", {"mdot_f": 50, "Vf": 3000, "m": 5000, "dt": 2})), {"a": 30, "dV": 60, "F_kN": 150}),
    Case("Ex 6-7", 6, "example", "net force on a flange (3-D CV)", "CVE.solve_cv", _flange,
         {"FRx_lbf": -7.20, "FRz_lbf": 11.8}, 0.01),
    Case("Ex 6-8", 6, "example", "bending moment at pipe base (angular momentum)", "CVE.solve_cv", _bending,
         {"M_A": 82.5, "L": 1.548}, 0.01,
         note="BOOK ERRATUM: book prints L = 2.40 m but its own formula L = sqrt(2*141.4/118) = 1.55 m "
              "(square root omitted). Engine value 1.55 m verified by moment balance."),
    Case("Ex 6-9", 6, "example", "sprinkler turbine power", "UEE.sprinkler",
         lambda: {"W_kW": run("sprinkler", {"Q": "20 L/s", "nn": 4, "Aj": math.pi * 0.01 ** 2 / 4,
                                            "omega": "300 rpm", "r": 0.6, "rho": 1000})["Wsh"] / 1e3},
         {"W_kW": 16.9}),
    Case("Prob 6-39E", 6, "problem", "fan holding force & power", "UEE.user-equations",
         lambda: (lambda r: {"F_lbf": to(r["F"], "lbf"), "W": r["W"]})(
             solve(["V = Q/(pi*D**2/4)", "mdot = rho*Q", "F = mdot*V", "W = mdot*V**2/2"],
                   {"Q": "2000 cfm", "D": "24 in", "rho": "0.075 lbm/ft3"})), {"F_lbf": 0.82, "W": 5.91}),
]
