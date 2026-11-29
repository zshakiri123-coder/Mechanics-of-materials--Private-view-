"""Chapter 2 end-of-chapter problems (+ Example 2-1 missed in the first pass)."""
import math
import numpy as np
import sympy as sp
from . import Case, P, RFI
from ..core.units import si, to
from ..core.props import water, water_T_from_Psat, BETA_WATER, SURFACE_TENSION
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines import viscous as vd
from ..engines.turbomachinery import Curve

g = 9.81
CASES = [
    Case("Ex 2-1", 2, "example", "ideal-gas density, SG, mass of room air", "UEE.ideal_gas",
         lambda: (lambda r: {"rho": r["rho"], "SG": r["rho"] / 1000, "m": r["m"]})(
             run("ideal_gas", {"P": "100 kPa", "R": 287, "T": "25 degC", "Vol": 4 * 5 * 6})),
         {"rho": 1.17, "SG": 0.00117, "m": 140}, 0.005),
    P("2-7", "ideal gas: tire pressure rise & air bled", "UEE.user-equations",
      lambda: (lambda r: {"dP_kPa": (r["P2"] - r["P1"]) / 1e3, "dm": r["m1"] - r["m2"]})(
          solve(["P1*V = m1*R*T1", "P2*V = m1*R*T2", "P1*V = m2*R*T2"],
                {"P1": "310 kPa", "V": 0.025, "R": 287, "T1": "25 degC", "T2": "50 degC"})),
      ref=lambda: {"dP_kPa": 310 * (323.15 / 298.15 - 1),
                   "dm": 310e3 * 0.025 / 287 * (1 / 298.15 - 1 / 323.15)},
      note="Patm = 100 kPa assumed (book convention) → P1,abs = 310 kPa"),
    P("2-15", "cavitation limit 40 °C", "SSOT.props", lambda: {"Pmin_kPa": water(40)["Psat"] / 1e3},
      ref=lambda: {"Pmin_kPa": 7.384}),
    P("2-16", "cavitation check propeller 20 °C", "SSOT.props",
      lambda: {"Psat_kPa": water(20)["Psat"] / 1e3, "cavitates": float(2.0 < water(20)["Psat"] / 1e3)},
      ref=lambda: {"Psat_kPa": 2.339, "cavitates": 1.0}),
    P("2-17E", "cavitation check propeller 70 °F", "SSOT.props",
      lambda: {"Psat_psia": to(water("70 degF")["Psat"], "psi"),
               "cavitates": float(0.1 < to(water("70 degF")["Psat"], "psi"))},
      ref=lambda: {"Psat_psia": 0.3633, "cavitates": 1.0}, tol=0.01),
    P("2-18", "lowest pump pressure 25 °C", "SSOT.props", lambda: {"Pmin_kPa": water(25)["Psat"] / 1e3},
      ref=lambda: {"Pmin_kPa": 3.169}),
    P("2-30", "ideal gas isothermal compression", "UEE.user-equations",
      lambda: {"pct": 100 * solve(["r = (P2 - P1)/P2"], {"P1": "100 atm", "P2": "101 atm"})["r"]},
      ref=lambda: {"pct": 100 / 101}, note="for an ideal gas Δρ/ρ = ΔP/P (statement's 10 % is 1 % for 10→11 atm)"),
    P("2-32", "isothermal compression of water to 800 atm", "UEE.compressibility",
      lambda: {"drho": run("compressibility", {"beta": 0, "T1": 0, "T2": 0, "rho1": 1000,
                                               "alpha": 4.80e-5 / 101325, "P1": "1 atm", "P2": "800 atm"})["drho"]},
      ref=lambda: {"drho": 4.8e-5 * 1000 * 799}),
    P("2-33", "density change on heating 15→100 °C (β method)", "UEE.compressibility",
      lambda: {"drho": run("compressibility", {"beta": (BETA_WATER[15] + BETA_WATER[100]) / 2, "rho1": 999.1,
                                               "T1": 15, "T2": 100, "alpha": 0, "P1": 0, "P2": 0})["drho"]},
      {"drho": -38.7}, tol=0.02, note="β taken as the mean of Table A-3 values at 15 and 100 °C"),
    RFI("2-34", "R-134a thermal expansion", "R-134a saturated-liquid property table not in SSOT (data RFI)"),
    P("2-35", "allowable temperature rise (2 % expansion)", "UEE.user-equations",
      lambda: {"dT": solve(["dV_V = beta*dT"], {"dV_V": 0.02, "beta": BETA_WATER[20]})["dT"]},
      ref=lambda: {"dT": 0.02 / 0.207e-3}),
    P("2-36", "allowable temperature rise (1 % expansion)", "UEE.user-equations",
      lambda: {"dT": solve(["dV_V = beta*dT"], {"dV_V": 0.01, "beta": BETA_WATER[20]})["dT"]},
      ref=lambda: {"dT": 0.01 / 0.207e-3}),
    P("2-37", "seawater density & pressure at 2500 m (bulk modulus)", "UEE.user-equations",
      lambda: (lambda r: {"rho": r["rho"], "P_MPa": r["P"] / 1e6})(
          solve(["1/rho0 - 1/rho = g*z/kappa", "P = P0 + kappa*log(rho/rho0)"],
                {"rho0": 1030, "g": g, "z": 2500, "kappa": 2.34e9, "P0": "98 kPa"})),
      ref=lambda: (lambda rho: {"rho": rho, "P_MPa": (98e3 + 2.34e9 * math.log(rho / 1030)) / 1e6})(
          1 / (1 / 1030 - g * 2500 / 2.34e9))),
    RFI("2-43", "block on inclined oil film", "incline angle only in Fig. P2-43"),
    P("2-44", "pipe wall drag for u = umax(1 − rⁿ/Rⁿ) (symbolic)", "FFE/sympy",
      lambda: (lambda r, R, n, mu, um, L: {"match": float(sp.simplify(
          (mu * sp.diff(-um * (1 - r ** n / R ** n), r)).subs(r, R) * 2 * sp.pi * R * L - 2 * sp.pi * n * mu * um * L) == 0)})(
          *sp.symbols("r R n mu u_m L", positive=True)), ref=lambda: {"match": 1.0}),
    RFI("2-45", "plate dragged between two plates", "film thicknesses only in Fig. P2-45"),
    RFI("2-46", "rotating frustum damper", "geometry only in Fig. P2-46"),
    P("2-47", "clutch torque through oil film (Newtonian disk)", "VDE.disk_torque",
      lambda: {"T": vd.disk_torque(0, "15 cm", "3 mm", si("1450 rpm") - si("1398 rpm"), faces=1, mu=0.38).T},
      ref=lambda: {"T": 0.38 * math.pi * (52 * 2 * math.pi / 60) * 0.15 ** 4 / (2 * 0.003)}),
    P("2-48", "clutch torque vs film thickness (parametric)", "VDE.disk_torque",
      lambda: {"ratio": vd.disk_torque(0, 0.15, 0.1e-3, 5.445, faces=1, mu=0.38).T /
               vd.disk_torque(0, 0.15, 10e-3, 5.445, faces=1, mu=0.38).T},
      ref=lambda: {"ratio": 100.0}, note="parametric sweep: T ∝ 1/h; checked at the sweep ends 0.1 mm and 10 mm"),
    P("2-49", "ER clutch (Bingham plastic)", "VDE.disk_torque",
      lambda: {"T": vd.disk_torque("50 mm", "200 mm", "1.2 mm", "2400 rpm", faces=22, model="bingham",
                                   mu=0.1, tau_y="2.5 kPa").T}, {"T": 2060}, tol=0.005,
      note="N = 11 input disks → 22 wetted faces"),
    P("2-50", "MR clutch (Herschel–Bulkley)", "VDE.disk_torque",
      lambda: {"T": vd.disk_torque("50 mm", "200 mm", "1.2 mm", "2400 rpm", faces=22, model="hb",
                                   tau_y=900, K=58, m=0.82).T},
      ref=lambda: (lambda w: {"T": 22 * 2 * math.pi * (900 * (0.2 ** 3 - 0.05 ** 3) / 3 +
                                                    58 * (w / 0.0012) ** 0.82 * (0.2 ** 3.82 - 0.05 ** 3.82) / 3.82)})(
          2400 * 2 * math.pi / 60),
      note="clutch geometry of Prob. 2-49 (part (b) text truncated in PDF)"),
    P("2-51", "concentric-cylinder viscometer", "VDE.cylinder_torque",
      lambda: {"mu": vd.cylinder_torque("7.5 cm", "75 cm", "0.12 cm", "200 rpm", T=0.8).mu},
      ref=lambda: {"mu": 0.8 * 0.0012 / (2 * math.pi * 0.075 ** 3 * (200 * 2 * math.pi / 60) * 0.75)}),
    RFI("2-53", "kerosene pipe wall drag", "pipe radius/length/viscosity only in Fig. P2-53"),
    RFI("2-54", "kerosene pipe wall drag (umax = 5 m/s)", "depends on Fig. P2-53 data (book answer 0.942 N)"),
    P("2-61", "surface tension from capillary rise", "UEE.capillary",
      lambda: {"sigma": run("capillary", {"h": "5 mm", "phi": "15 deg", "rho": 960, "R": "0.95 mm"})["sigma"]},
      ref=lambda: {"sigma": 960 * g * 0.00095 * 0.005 / (2 * math.cos(math.radians(15)))}),
    P("2-62", "soap bubble gauge pressure", "UEE.droplet",
      lambda: {"a": run("droplet", {"sigma": SURFACE_TENSION["soap_solution"], "R": "0.1 cm"})["dP_bubble"],
               "b": run("droplet", {"sigma": SURFACE_TENSION["soap_solution"], "R": "2.5 cm"})["dP_bubble"]},
      ref=lambda: {"a": 4 * 0.025 / 0.001, "b": 4 * 0.025 / 0.025}),
    P("2-64", "surface tension from wire-frame film", "UEE.user-equations",
      lambda: {"sigma": solve(["F = 2*b*sigma"], {"F": 0.012, "b": "8 cm"})["sigma"]}, ref=lambda: {"sigma": 0.075}),
    P("2-65", "largest floating ball by surface tension", "UEE.user-equations",
      lambda: {f"D_{n}": solve(["rho*g*pi*D**3/6 = sigma*pi*D"], {"rho": r, "g": g, "sigma": 0.073})["D"]
               for n, r in (("steel", 7800), ("al", 2700))},
      ref=lambda: {"D_steel": math.sqrt(6 * 0.073 / (7800 * g)), "D_al": math.sqrt(6 * 0.073 / (2700 * g))}),
    P("2-66", "tire temperature rise", "UEE.user-equations",
      lambda: {"pct": 100 * solve(["T2/T1 = P2/P1", "r = T2/T1 - 1"], {"P1": 290, "P2": 310, "T1": 300})["r"]},
      ref=lambda: {"pct": 100 * (310 / 290 - 1)}),
    P("2-68", "viscosity–temperature curve fit (polynomial)", "TME.Curve (least squares)",
      lambda: {"mu50": Curve([273.15, 278.15, 283.15, 293.15, 303.15, 313.15, 333.15, 353.15, 373.15],
                             [1.787e-3, 1.519e-3, 1.307e-3, 1.002e-3, 7.975e-4, 6.529e-4, 4.665e-4, 3.547e-4,
                              2.828e-4], deg=4)(323.15)}, {"mu50": 5.468e-4}, tol=0.02,
      note="book's reported value 5.468e-4 Pa·s at 50 °C"),
    P("2-70E", "max water temperature for 0.95 psia suction", "SSOT.props (inverse)",
      lambda: {"T_F": water_T_from_Psat("0.95 psi") * 9 / 5 + 32}, ref=lambda: {"T_F": 100.0}, tol=0.01,
      note="reference: Psat(100 °F) = 0.9505 psia (Table A-3E)"),
    P("2-71", "pressure in evacuated space above 60 °C water", "SSOT.props", lambda: {"P_kPa": water(60)["Psat"] / 1e3},
      ref=lambda: {"P_kPa": 19.94}),
    P("2-73", "wall shear for u = 4umax[y/h − (y/h)²] (symbolic)", "FFE/sympy",
      lambda: (lambda y, h, mu, um: {"match": float(sp.simplify(
          mu * sp.diff(4 * um * (y / h - (y / h) ** 2), y).subs(y, 0) - 4 * mu * um / h) == 0)})(
          *sp.symbols("y h mu u_m", positive=True)), ref=lambda: {"match": 1.0}, status="TEST", kind="problem"),
    P("2-74", "Bingham pipe flow wall shear (symbolic)", "FFE/sympy",
      lambda: (lambda r, R, dP, L, mu, ty: {"match": float(sp.simplify(
          (ty + mu * sp.diff(dP / (4 * mu * L) * (r ** 2 - R ** 2) + ty / mu * (r - R), r)).subs(r, R)
          - (2 * ty + dP * R / (2 * L))) == 0)})(*sp.symbols("r R dP L mu tau_y", positive=True)),
      ref=lambda: {"match": 1.0}, note="τ_w = τ_y + μ du/dr|_R = 2τ_y + ΔP R/(2L) for the given profile"),
    RFI("2-75", "disk damper", "geometry only in Fig. P2-75"),
    RFI("2-10", "atmospheric density vs elevation fit", "table of ρ(z) not legible in PDF text"),
]
