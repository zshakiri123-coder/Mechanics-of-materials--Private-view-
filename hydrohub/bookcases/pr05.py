"""Chapter 5 end-of-chapter problems (mass, Bernoulli, energy)."""
import math
import sympy as sp
from . import P, RFI
from ..core.units import si, to
from ..core.props import std_atmosphere
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines.tanks import drain

g = 9.81
FIG = "data only in the figure / truncated statement"
CONT = ["Q = V*pi*D**2/4", "mdot = rho*Q"]
BP = ["P1/(rho*g) + V1**2/(2*g) = P2/(rho*g) + V2**2/(2*g)", "Q = V1*pi*D1**2/4", "Q = V2*pi*D2**2/4"]


def _alpha_powerlaw(n=7):
    y = sp.symbols("y", positive=True)          # y = r/R
    u = (1 - y) ** sp.Rational(1, n)
    Vavg = 2 * sp.integrate(u * y, (y, 0, 1))
    return float(2 * sp.integrate((u / Vavg) ** 3 * y, (y, 0, 1)))


CASES = [
    P("5-6E", "hose & nozzle flow rates, fill time", "UEE.user-equations",
      lambda: (lambda r: {"Q": to(r["Q"], "ft3/s"), "mdot": to(r["mdot"], "lbm/s"), "t": r["t"], "Ve": to(r["Ve"], "ft/s")})(
          solve(["Q = V*pi*D**2/4", "mdot = rho*Q", "t = Vol/Q", "Q = Ve*pi*De**2/4"],
                {"V": "8 ft/s", "D": "1 in", "rho": "62.4 lbm/ft3", "Vol": "20 gal", "De": "0.5 in"})),
      ref=lambda: {"Q": 8 * math.pi / 4 / 144, "mdot": 62.4 * 8 * math.pi / 4 / 144,
                   "t": 20 * 0.13368 / (8 * math.pi / 4 / 144), "Ve": 32.0}, tol=0.003),
    P("5-8", "velocity increase in hair dryer", "UEE.user-equations",
      lambda: {"pct": 100 * (solve(["r1*V1 = r2*V2"], {"r1": 1.20, "r2": 1.05, "V1": 1})["V2"] - 1)},
      ref=lambda: {"pct": 100 * (1.20 / 1.05 - 1)}),
    P("5-9E", "duct velocity & mass flow", "UEE.continuity",
      lambda: (lambda r: {"V": to(r["V"], "ft/s"), "mdot": to(r["mdot"], "lbm/s")})(
          solve(CONT, {"Q": "450 cfm", "D": "10 in", "rho": "0.078 lbm/ft3"})),
      ref=lambda: {"V": 7.5 / (math.pi * (5 / 12) ** 2), "mdot": 0.078 * 7.5}),
    P("5-10", "air mass entering a rigid tank", "UEE.user-equations",
      lambda: {"m": solve(["m = (r2 - r1)*V"], {"r1": 1.18, "r2": 7.20, "V": 1})["m"]}, {"m": 6.02}, tol=0.003),
    P("5-11", "air vented in one day", "UEE.fill_time",
      lambda: {"m": solve(["m = rho*Q*t"], {"rho": 1.2, "Q": "30 L/s", "t": "1 day"})["m"]},
      ref=lambda: {"m": 1.2 * 0.03 * 86400}),
    P("5-12", "fan mass flow & casing diameter", "UEE.continuity",
      lambda: (lambda r: {"mdot_kgmin": r["mdot"] * 60, "D": r["D"]})(
          solve(CONT, {"Q": "0.34 m3/min", "V": "110 m/min", "rho": 0.7})), {"mdot_kgmin": 0.238, "D": 0.063}, tol=0.005),
    P("5-13", "smoking-lounge fresh air & duct", "UEE.continuity",
      lambda: (lambda r: {"Q": r["Q"], "D": r["D"]})(solve(["Q = n*q", "Q = V*pi*D**2/4"], {"n": 15, "q": "30 L/s", "V": 8})),
      ref=lambda: {"Q": 0.45, "D": math.sqrt(4 * 0.45 / (math.pi * 8))}),
    P("5-14", "residence ventilation fan & duct", "UEE.continuity",
      lambda: (lambda r: {"Q_Lmin": r["Q"] * 60000, "D": r["D"]})(
          solve(["Q = ach*Vol/3600", "Q = V*pi*D**2/4"], {"ach": 0.35, "Vol": 2.7 * 200, "V": 6})),
      ref=lambda: {"Q_Lmin": 0.35 * 540 / 60 * 1000, "D": math.sqrt(4 * (0.35 * 540 / 3600) / (math.pi * 6))}),
    P("5-20", "turbine & turbine–generator efficiency", "UEE.turbine_gen",
      lambda: (lambda r: {"eta_t": r["eta_turb"], "eta_o": r["eta_overall"]})(
          run("turbine_gen", {"mdot": 1500, "h": 70, "Welec": "750 kW", "Wshaft": "800 kW"})),
      ref=lambda: {"eta_t": 800e3 / (1500 * g * 70), "eta_o": 750e3 / (1500 * g * 70)}),
    P("5-21", "wind energy per unit mass & power", "UEE.wind_turbine",
      lambda: (lambda r: {"e": 12 ** 2 / 2, "Wmax_MW": r["Wmax"] / 1e6, "We_kW": 0.3 * r["Wmax"] / 1e3})(
          run("wind_turbine", {"rho": 1.25, "V1": 12, "D": 50})),
      ref=lambda: {"e": 72.0, "Wmax_MW": 1.25 * 12 * math.pi * 625 * 72 / 1e6, "We_kW": 0.3 * 1.25 * 12 * math.pi * 625 * 72 / 1e3}),
    P("5-22", "wind power vs speed & diameter (parametric)", "UEE.wind_turbine",
      lambda: {f"W{V}_{D}": run("wind_turbine", {"rho": 1.25, "V1": V, "D": D})["Wmax"] / 1e6 for V, D in ((5, 20), (20, 80))},
      ref=lambda: {f"W{V}_{D}": 1.25 * math.pi * D ** 2 / 4 * V ** 3 / 2 / 1e6 for V, D in ((5, 20), (20, 80))}),
    P("5-24", "lake-to-tank pump: overall efficiency & ΔP", "UEE.user-equations",
      lambda: (lambda r: {"eta": r["eta"], "dP_kPa": r["dP"] / 1e3})(
          solve(["eta = rho*g*Q*h/We", "dP = rho*g*h"], {"rho": 1000, "g": g, "Q": "70 L/s", "h": 20, "We": "20.4 kW"})),
      ref=lambda: {"eta": 9810 * 0.07 * 20 / 20400, "dP_kPa": 9.81 * 20}),
    RFI("5-39", "burst pipe jet height", FIG),
    P("5-40", "aircraft speed from Pitot-static at 3000 m", "UEE.pitot + SSOT.std_atmosphere",
      lambda: {"V": run("pitot", {"P0": "3 kPa", "P": 0, "rho": std_atmosphere(3000)["rho"]})["V"]},
      ref=lambda: {"V": math.sqrt(2 * 3000 / 0.909)}, tol=0.003, note="ρ(3000 m) from the ISA model (0.909 kg/m³)"),
    P("5-42E", "time to fill a glass from a bottle (full / almost empty)", "UEE.user-equations",
      lambda: {k: solve(["V = sqrt(2*g*h)", "t = Vol/(V*pi*D**2/4)"],
                        {"g": "32.2 ft/s2", "h": f"{h} ft", "Vol": "0.00835 ft3", "D": "0.25 in"})["t"]
               for k, h in (("t_full", 3.5), ("t_empty", 2.0))},
      ref=lambda: {f"t_{k}": 0.00835 / (math.sqrt(2 * 32.2 * h) * math.pi * (0.125 / 12) ** 2) for k, h in
                   (("full", 3.5), ("empty", 2.0))}),
    P("5-43", "velocity from piezometer + Pitot heights", "UEE.torricelli",
      lambda: {"V": run("torricelli", {"h": 0.15})["V"]}, ref=lambda: {"V": math.sqrt(2 * g * 0.15)}),
    P("5-44", "tank draining time with full-bore orifice (symbolic check)", "TKE.drain",
      lambda: {"t": drain(1.0, 1.0, 2.0, alpha=1.0).t}, ref=lambda: {"t": math.sqrt(2 * 2.0 / g)}, tol=0.003,
      note="D_orifice = D_tank: free fall of the column, t = √(2H/g) (H = 2 m used for the numeric check)"),
    P("5-46", "discharge velocity vs water height (parametric)", "UEE.bernoulli",
      lambda: {f"V{h}": run("bernoulli", {"P1": "200 kPa", "V1": 0, "z1": h, "P2": 0, "z2": 0, "rho": 1000})["V2"] for h in (0, 5)},
      ref=lambda: {f"V{h}": math.sqrt(2 * (200 + 9.81 * h)) for h in (0, 5)}),
    P("5-47E", "siphon-fed tank equilibrium level", "UEE.user-equations",
      lambda: {"h": solve(["sqrt(2*g*(H - h)) = sqrt(2*g*h)"], {"g": 32.2, "H": 15})["h"]}, ref=lambda: {"h": 7.5},
      note="equal diameters: inflow velocity √(2g(15−h)) = outflow √(2gh)"),
    RFI("5-48", "tank with inflow and orifice", "flow data truncated in PDF text"),
    P("5-50", "stagnation gauge pressure at 12 000 m", "UEE.pitot + SSOT.std_atmosphere",
      lambda: {"P": run("pitot", {"V": "200 km/h", "P": 0, "rho": std_atmosphere(12000)["rho"]})["P0"]},
      ref=lambda: {"P": 0.3108 * (200 / 3.6) ** 2 / 2}, tol=0.003),
    P("5-51", "duct velocity from Pitot-static water column", "UEE.user-equations",
      lambda: (lambda r: {"V": r["V"], "dP": r["dP"]})(
          solve(["rho = P/(R*T)", "dP = rw*g*h", "V = sqrt(2*dP/rho)"],
                {"P": "98 kPa", "R": 287, "T": "45 degC", "rw": 1000, "g": g, "h": "2.4 cm"})),
      ref=lambda: (lambda rho: {"V": math.sqrt(2 * 235.44 / rho), "dP": 235.44})(98000 / (287 * 318.15))),
    P("5-52", "max discharge from a pool (frictionless)", "UEE.torricelli",
      lambda: {"Q": run("torricelli", {"h": 2}, extra=["Q = V*pi*0.03**2/4"])["Q"]},
      ref=lambda: {"Q": math.sqrt(2 * g * 2) * math.pi * 0.03 ** 2 / 4}),
    P("5-53", "time to empty the pool (frictionless)", "TKE.drain", lambda: {"t_h": drain(10, 0.03, 2).t / 3600},
      {"t_h": 19.7}, tol=0.003),
    P("5-55", "inclined reducer: water manometer height (air)", "UEE.user-equations",
      lambda: {"h_cm": 100 * solve(["rho = P/(R*T)", "V1 = Q/(pi*D1**2/4)", "V2 = Q/(pi*D2**2/4)",
                                     "dP = rho*(V2**2 - V1**2)/2 + rho*g*dz", "dP = rw*g*h"],
                                    {"P": "110 kPa", "R": 287, "T": "50 degC", "Q": "45 L/s", "D1": 0.06, "D2": 0.04,
                                     "g": g, "dz": 0.2, "rw": 1000})["h"]},
      ref=lambda: (lambda rho, V1, V2: {"h_cm": 100 * (rho * (V2 ** 2 - V1 ** 2) / 2 + rho * g * 0.2) / 9810})(
          110000 / (287 * 323.15), 0.045 / (math.pi * 0.0009), 0.045 / (math.pi * 0.0004))),
    P("5-56E", "Venturi air flow rate (ρ = 0.075 lbm/ft³)", "UEE.user-equations",
      lambda: {"Q": to(solve(BP, {"P1": "12.2 psi", "P2": "11.8 psi", "rho": "0.075 lbm/ft3", "g": 9.81,
                                  "D1": "2.6 in", "D2": "1.8 in"})["Q"], "ft3/s")},
      ref=lambda: (lambda A2, b4: {"Q": A2 * math.sqrt(2 * 0.4 * 144 * 32.174 / (0.075 * (1 - b4)))})(
          math.pi * (0.9 / 12) ** 2, (1.8 / 2.6) ** 4), note="density assumed 0.075 lbm/ft³ (statement truncated)"),
    P("5-57", "can 400 kPa mains serve +50 m?", "UEE.bernoulli",
      lambda: {"zmax": run("bernoulli", {"P1": "400 kPa", "V1": 0, "z1": 0, "P2": 0, "V2": 0, "rho": 1000})["z2"]},
      ref=lambda: {"zmax": 400e3 / 9810}, note="z_max = 40.8 m < 50 m → no"),
    RFI("5-58", "atomizer piston speed", "liquid density not stated in extracted text"),
    P("5-60", "air velocity from Pitot-static water manometer", "UEE.user-equations",
      lambda: {"V": solve(["V = sqrt(2*rw*g*h/ra)"], {"rw": 1000, "g": g, "h": "7.3 cm", "ra": 1.25})["V"]},
      ref=lambda: {"V": math.sqrt(2 * 9810 * 0.073 / 1.25)}),
    P("5-62", "max nozzle jet velocity", "UEE.bernoulli",
      lambda: {"V": run("bernoulli", {"P1": "600 kPa", "V1": 0, "z1": 0, "P2": 0, "z2": 0, "rho": 1000})["V2"]},
      ref=lambda: {"V": math.sqrt(1200)}),
    P("5-69", "submerged pump: max flow & ΔP", "UEE.energy_eq",
      lambda: (lambda r: {"Q": r["Q"], "dP_kPa": 9.81 * r["hpump"]})(
          run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 0, "z1": 0, "z2": 30, "hL": 0, "hturb": 0, "rho": 1000,
                            "Wpump_u": 0.7 * 3000})),
      ref=lambda: {"Q": 2100 / (9810 * 30), "dP_kPa": 9.81 * 30}),
    P("5-70", "same pump with 5 m head loss", "UEE.energy_eq",
      lambda: (lambda r: {"Q": r["Q"], "dP_kPa": 9.81 * r["hpump"]})(
          run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 0, "z1": 0, "z2": 30, "hL": 5, "hturb": 0, "rho": 1000,
                            "Wpump_u": 0.7 * 3000})),
      ref=lambda: {"Q": 2100 / (9810 * 35), "dP_kPa": 9.81 * 35}),
    RFI("5-72E", "reconsidered pumping problem", "base problem 5-71E text mixed with another problem in the PDF"),
    P("5-73", "bathroom fan: power, casing, ΔP", "UEE.user-equations",
      lambda: (lambda r: {"We": r["We"], "D": r["D"], "dP": r["dP"]})(
          solve(["Q = Vol/t", "Q = V*pi*D**2/4", "Wu = rho*Q*V**2/2", "We = Wu/eta", "dP = rho*V**2/2"],
                {"Vol": 18, "t": 600, "V": 8, "rho": 1.25, "eta": 0.5})),
      ref=lambda: {"We": 2.4, "D": math.sqrt(4 * 0.03 / (math.pi * 8)), "dP": 40.0}),
    P("5-75", "pump efficiency vs head loss (parametric)", "UEE.energy_eq",
      lambda: {f"eta{hl}": run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 0, "z1": 0, "z2": 25, "hL": hl, "hturb": 0,
                                             "Q": "25 L/s", "rho": 1000}, extra=["eta = Wpump_u/10000"])["eta"]
               for hl in (0, 15)}, ref=lambda: {f"eta{hl}": 9810 * 0.025 * (25 + hl) / 10000 for hl in (0, 15)}),
    P("5-76", "max flow of a 7-hp pump", "UEE.user-equations",
      lambda: {"Q": solve(["eta*W = rho*g*Q*h"], {"eta": 0.82, "W": "7 hp", "rho": 1000, "g": g, "h": 15})["Q"]},
      ref=lambda: {"Q": 0.82 * 7 * 745.7 / (9810 * 15)}),
    P("5-78", "pump pressure rise for a 27 m jet", "UEE.user-equations",
      lambda: {"dP_kPa": solve(["dP = rho*g*(zj - zt)"], {"rho": 1000, "g": g, "zj": 27, "zt": 20})["dP"] / 1e3},
      ref=lambda: {"dP_kPa": 9.81 * 7}),
    P("5-79", "turbine electric power", "UEE.user-equations",
      lambda: {"W_kW": solve(["W = eta*rho*g*Q*h"], {"eta": 0.78, "rho": 1000, "g": g, "Q": 0.25, "h": 85})["W"] / 1e3},
      ref=lambda: {"W_kW": 0.78 * 9.81 * 0.25 * 85}),
    RFI("5-80", "pumped-storage economics", "reservoir data truncated in PDF text"),
    P("5-82E", "tank air pressure for a 90-ft jet", "UEE.user-equations",
      lambda: {"P_psig": to(solve(["P = rho*g*(zj - zt)"], {"rho": "62.4 lbm/ft3", "g": "32.174 ft/s2", "zj": "90 ft",
                                                          "zt": "66 ft"})["P"], "psi")},
      ref=lambda: {"P_psig": 62.4 * 24 / 144}),
    P("5-83", "initial discharge with loss and α = 1.2", "UEE.energy_eq",
      lambda: {"V": run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "z1": 2, "z2": 0, "hL": 0.3, "hpump": 0, "hturb": 0,
                                      "rho": 1000, "a2": 1.2})["V2"]}, ref=lambda: {"V": math.sqrt(2 * g * 1.7 / 1.2)}),
    P("5-84", "hydraulic turbine with mercury manometer", "UEE.energy_eq",
      lambda: {"We_kW": 0.83 * run("energy_eq", {"P1": (13600 - 1000) * g * 1.2, "P2": 0, "z1": 0, "z2": 0, "hpump": 0, "hL": 0,
                                                 "Q": 0.6, "rho": 1000},
                                   extra=["Q = V1*pi*0.30**2/4", "Q = V2*pi*0.25**2/4"])["Wturb_e"] / 1e3},
      ref=lambda: (lambda V1, V2: {"We_kW": 0.83 * 9810 * 0.6 * ((12600 * g * 1.2) / 9810 + (V1 ** 2 - V2 ** 2) / (2 * g)) / 1e3})(
          0.6 / (math.pi * 0.0225), 0.6 / (math.pi * 0.015625)),
      note="the answer '200 kW, 50.9 m/s' printed beside 5-84 belongs to Prob. 5-88"),
    P("5-85", "kinetic-energy correction factor (1/7 power law)", "SYM.integral", lambda: {"alpha": _alpha_powerlaw(7)},
      {"alpha": 1.06}, tol=0.005),
    P("5-86", "oil pump mechanical efficiency (α = 1.05)", "UEE.user-equations",
      lambda: {"eta": solve(["V1 = Q/(pi*D1**2/4)", "V2 = Q/(pi*D2**2/4)",
                             "eta = (Q*dP + rho*Q*a*(V2**2 - V1**2)/2)/(etam*We)"],
                            {"Q": 0.1, "D1": 0.08, "D2": 0.12, "dP": "400 kPa", "rho": 860, "a": 1.05, "etam": 0.9,
                             "We": "35 kW"})["eta"]},
      ref=lambda: (lambda V1, V2: {"eta": (40000 + 860 * 0.1 * 1.05 * (V2 ** 2 - V1 ** 2) / 2) / 31500})(
          0.1 / (math.pi * 0.0016), 0.1 / (math.pi * 0.0036))),
    P("5-87E", "pump to pool: head loss & lost power", "UEE.energy_eq",
      lambda: (lambda r: {"hL_ft": to(r["hL"], "ft"), "Wloss_hp": to(r["Wloss"], "hp")})(
          run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 0, "z1": 0, "z2": "35 ft", "hturb": 0, "rho": 1000,
                            "Q": "1.2 cfs", "Wpump_u": 0.73 * 12 * 745.7})),
      ref=lambda: (lambda h: {"hL_ft": h / 0.3048 - 35, "Wloss_hp": 9810 * 1.2 * 0.0283168 * (h - 35 * 0.3048) / 745.7})(
          0.73 * 12 * 745.7 / (9810 * 1.2 * 0.0283168)), tol=0.003),
    P("5-88", "fireboat pump power & nozzle velocity", "UEE.energy_eq",
      lambda: (lambda r: {"W_kW": r["Wpump_u"] / 0.7 / 1e3, "V2": r["V2"]})(
          run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "z1": 0, "z2": 4, "hL": 3, "hturb": 0, "rho": 1030, "Q": 0.1},
              extra=["Q = V2*pi*0.05**2/4"])), {"W_kW": 200, "V2": 50.9}, tol=0.01,
      note="answer printed beside Prob. 5-84 in the two-column PDF text"),
    P("5-89", "tank draining through a long pipe", "TKE.drain",
      lambda: (lambda r: {"V0": r.V0, "t_h": r.t / 3600})(drain(10, 0.1, 2, alpha=1.5, fLD=0.015 * 100 / 0.1)),
      ref=lambda: {"V0": math.sqrt(2 * g * 2 / (1.5 + 15)), "t_h": 2 * math.sqrt(2) / (1e-4 * math.sqrt(2 * g / 16.5)) / 3600}),
    P("5-90", "supply rate into a pool", "UEE.user-equations",
      lambda: {"Qin": solve(["Qin = A*dhdt + V*pi*D**2/4"], {"A": 12, "dhdt": 0.015 / 60, "V": 5, "D": 0.05})["Qin"]},
      ref=lambda: {"Qin": 12 * 0.015 / 60 + 5 * math.pi * 0.05 ** 2 / 4}),
    P("5-93", "minimum duct diameter for room air change", "UEE.continuity",
      lambda: {"D": solve(["Q = Vol/t", "Q = V*pi*D**2/4"], {"Vol": 120, "t": 1200, "V": 5})["D"]},
      ref=lambda: {"D": math.sqrt(4 * 0.1 / (math.pi * 5))}),
    P("5-94", "pressurised tank: half-empty time & level after 10 s", "TKE.drain",
      lambda: {"t_half": drain(2, 0.1, 3, 1.5, P_gage="350 kPa").t, "h10": drain(2, 0.1, 3, t_end=10, P_gage="350 kPa").h},
      ref=lambda: {"t_half": 400 * (2 / 19.62) * (math.sqrt(700 + 19.62 * 3) - math.sqrt(700 + 19.62 * 1.5)),
                   "h10": ((math.sqrt(700 + 19.62 * 3) - 10 * 19.62 / 800) ** 2 - 700) / 19.62},
      note="engine: RK45 ODE integration; reference: closed-form integral"),
    P("5-96", "duct velocity from water manometer ± error", "UEE.user-equations",
      lambda: {f"V{h}": solve(["rho = P/(R*T)", "V = sqrt(2*rw*g*h/rho)"],
                              {"P": "100 kPa", "R": 287, "T": "25 degC", "rw": 1000, "g": g, "h": h / 1000})["V"]
               for h in (78, 80, 82)},
      ref=lambda: {f"V{h}": math.sqrt(2 * 9810 * h / 1000 / (100000 / (287 * 298.15))) for h in (78, 80, 82)}),
    P("5-97", "max air flow through a tap from a 102-kPa tank", "UEE.user-equations",
      lambda: {"Q": solve(["rho = P/(R*T)", "V = sqrt(2*dP/rho)", "Q = V*pi*D**2/4"],
                          {"P": "100 kPa", "R": 287, "T": "20 degC", "dP": "2 kPa", "D": "2 cm"})["Q"]},
      ref=lambda: {"Q": math.sqrt(2 * 2000 / (100000 / (287 * 293.15))) * math.pi * 0.0001}),
    P("5-98", "Venturi water flow (book answer differs)", "UEE.user-equations",
      lambda: {"Q": solve(BP, {"P1": "430 kPa", "P2": "120 kPa", "rho": 1000, "g": g, "D1": "7 cm", "D2": "4 cm"})["Q"]},
      {"Q": 0.538}, tol=0.02,
      note="ENGINE ≠ BOOK: frictionless Venturi gives 0.0331 m³/s; the printed 0.538 m³/s is inconsistent with the data"),
    P("5-99E", "jet height with 10-psi pump", "UEE.user-equations",
      lambda: {"h": to(solve(["h = zt + dP/(rho*g)"], {"zt": "80 ft", "dP": "10 psi", "rho": "62.4 lbm/ft3",
                                                     "g": "32.174 ft/s2"})["h"], "ft")},
      ref=lambda: {"h": 80 + 1440 / 62.4}),
    P("5-100", "pressure in a wind tunnel at 80 m/s", "UEE.user-equations",
      lambda: {"P_kPa": solve(["rho = P0/(R*T)", "P = P0 - rho*V**2/2"], {"P0": "101.3 kPa", "R": 287, "T": "20 degC",
                                                                         "V": 80})["P"] / 1e3},
      ref=lambda: {"P_kPa": (101300 - 101300 / (287 * 293.15) * 3200) / 1e3}),
    P("5-101", "enlargement pressure change", "UEE.energy_eq",
      lambda: {"dP_kPa": (lambda r: (r["P2"]) / 1e3)(run("energy_eq", {"P1": 0, "z1": 0, "z2": 0, "a1": 1.05, "a2": 1.05,
                                                                      "hL": 0.45, "hpump": 0, "hturb": 0, "rho": 1000,
                                                                      "Q": 0.025},
                                                     extra=["Q = V1*pi*0.06**2/4", "Q = V2*pi*0.11**2/4"]))},
      ref=lambda: (lambda V1, V2: {"dP_kPa": (1.05 * (V1 ** 2 - V2 ** 2) / 2 - g * 0.45)})(
          0.025 / (math.pi * 0.0009), 0.025 / (math.pi * 0.003025))),
    P("5-103", "initial velocity vs tank height (parametric)", "UEE.energy_eq",
      lambda: {f"V{H}": run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "z1": H, "z2": 0, "hL": 1.5, "hpump": 0, "hturb": 0,
                                          "rho": 1000})["V2"] for H in (2, 15)},
      ref=lambda: {f"V{H}": math.sqrt(2 * g * (H - 1.5)) for H in (2, 15)}),
    P("5-104", "pump head for 6 m/s drain velocity", "UEE.energy_eq",
      lambda: {"hp": run("energy_eq", {"P1": 0, "P2": 0, "V1": 0, "V2": 6, "z1": 2, "z2": 0, "hL": 1.5, "hturb": 0,
                                       "rho": 1000})["hpump"]}, ref=lambda: {"hp": 1.5 + 36 / 19.62 - 2}),
]
