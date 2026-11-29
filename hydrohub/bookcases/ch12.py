"""Chapter 12 — Compressible flow."""
import math
from . import Case
from ..engines import compressible as c
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..core.units import to

CO2 = {"k": 1.289, "R": 188.9}


def _ex123():
    k, R, cp = 1.289, 188.9, 846.0
    T0, P0, P = 473.0, 1400e3, 1200e3
    T = T0 * (P / P0) ** ((k - 1) / k)
    rho = P / (R * T)
    V = math.sqrt(2 * cp * (T0 - T))
    A = 3.0 / (rho * V)
    return {"T": T, "rho": rho, "V": V, "A_cm2": A * 1e4, "Ma": V / math.sqrt(k * R * T)}


def _ex126():
    k = 1.4
    M1 = 0.3
    A2 = 0.8 * c.A_Astar(M1, k)
    M2 = c.M_from_A(A2, k)
    return {"Ma2": M2, "T2": 400 * c.T_T0(M2, k) / c.T_T0(M1, k), "P2": 100 * c.P_P0(M2, k) / c.P_P0(M1, k)}


def _ex127():
    P0, T0, At = 1.0e6, 800.0, 20e-4
    Ts, Ps = T0 * 2 / 2.4, P0 * c.critical_ratios()["P*/P0"]
    rhos = Ps / (287 * Ts)
    Vs = math.sqrt(1.4 * 287 * Ts)
    Ae = At * c.A_Astar(2.0)
    return {"T*": Ts, "P*_MPa": Ps / 1e6, "rho*": rhos, "V*": Vs, "Ae_cm2": Ae * 1e4,
            "Te": T0 * c.T_T0(2.0), "Pe_MPa": P0 * c.P_P0(2.0) / 1e6,
            "mdot": c.mass_flow(At, P0, T0, 1.0)}


def _ex129():
    ns = c.normal_shock(2.0)
    Pe, Te = 1.0e6 * c.P_P0(2.0), 800 * c.T_T0(2.0)
    T2 = Te * ns.T2_T1
    return {"P02_MPa": ns.P02_P01, "P2_MPa": Pe * ns.P2_P1 / 1e6, "T2": T2,
            "ds": 0.287 * ns.ds_R, "V2": ns.M2 * math.sqrt(1.4 * 287 * T2)}


def _ex1211():
    w, s = c.oblique_shock(2.0, "10 deg"), c.oblique_shock(2.0, "10 deg", strong=True)
    return {"beta_w": w.beta, "beta_s": s.beta, "Ma2_w": w.M2, "Ma2_s": s.M2,
            "P2_w": 75 * w.P2_P1, "P2_s": 75 * s.P2_P1}


CASES = [
    Case("Ex 12-1", 12, "example", "stagnation properties & compressor work", "UEE.stagnation",
         lambda: (lambda r: {"T01": r["T0"], "P01_kPa": r["P0"] / 1e3})(
             run("stagnation", {"T": 255.7, "V": 250, "P": "54.05 kPa"})), {"T01": 286.8, "P01_kPa": 80.77}, 0.002),
    Case("Ex 12-2", 12, "example", "speed of sound & Mach number", "UEE.speed_of_sound",
         lambda: (lambda r: {"c": r["c"], "Ma": r["Ma"]})(
             run("speed_of_sound", {"k": 1.4, "R": 287, "T": "30 degC", "V": 200})), {"c": 349, "Ma": 0.573}, 0.003),
    Case("Ex 12-3", 12, "example", "isentropic CO2 duct (one station)", "CFE.isentropic", _ex123,
         {"T": 457, "rho": 13.9, "V": 164.5, "A_cm2": 13.1, "Ma": 0.493}, 0.005),
    Case("Ex 12-4", 12, "example", "critical temperature & pressure", "CFE.critical_ratios",
         lambda: {"T*": 473 * c.critical_ratios(1.289)["T*/T0"], "P*": 1400 * c.critical_ratios(1.289)["P*/P0"]},
         {"T*": 413, "P*": 767}, 0.003),
    Case("Ex 12-6", 12, "example", "converging duct: Mach from area ratio", "CFE.isentropic", _ex126,
         {"Ma2": 0.391, "T2": 395, "P2": 95.8}, 0.01,
         note="book interpolates Table A-13 (A/A*); exact isentropic inversion gives Ma2 = 0.3887"),
    Case("Ex 12-7", 12, "example", "C-D nozzle: throat & exit states, mass flow", "CFE.isentropic", _ex127,
         {"T*": 666.6, "P*_MPa": 0.5283, "rho*": 2.761, "V*": 517.5, "Ae_cm2": 33.75, "Te": 444.5,
          "Pe_MPa": 0.1278, "mdot": 2.86}, 0.003),
    Case("Ex 12-9", 12, "example", "normal shock at nozzle exit", "CFE.normal_shock", _ex129,
         {"P02_MPa": 0.721, "P2_MPa": 0.575, "T2": 750, "ds": 0.0939, "V2": 317}, 0.003),
    Case("Ex 12-10", 12, "example", "Mach number from Mach angle", "UEE.user-equations",
         lambda: {"Ma": solve(["sin(mu) = 1/Ma"], {"mu": "19 deg"})["Ma"]}, {"Ma": 3.07}, 0.003),
    Case("Ex 12-11", 12, "example", "oblique shock weak & strong", "CFE.oblique_shock", _ex1211,
         {"beta_w": 39.3, "beta_s": 83.7, "Ma2_w": 1.64, "Ma2_s": 0.604, "P2_w": 128, "P2_s": 333}, 0.005),
    Case("Ex 12-12", 12, "example", "Prandtl–Meyer expansion", "CFE.prandtl_meyer",
         lambda: (lambda r: {"Ma2": r.M2, "P2": r.P2 / 1e3})(c.prandtl_meyer(2.0, "10 deg", P1="230 kPa")),
         {"Ma2": 2.385, "P2": 126}, 0.003),
    Case("Ex 12-15", 12, "example", "Rayleigh flow combustor", "CFE.rayleigh_heating",
         lambda: (lambda r: {"T2": r.T2, "P2": r.P2 / 1e3, "V2": r.V2})(
             c.rayleigh_heating(80 / math.sqrt(1.4 * 287 * 550), 550, "480 kPa", q=42000e3 / 40, cp=1005)),
         {"T2": 1566, "P2": 439, "V2": 249}, 0.01),
    Case("Ex 12-16", 12, "example", "choked Fanno flow: duct length & sonic state", "CFE.fanno",
         lambda: (lambda f: {"fLD": f["fLs_D"], "T*": 300 / f["T_Ts"], "P*": 150 / f["P_Ps"],
                             "dP0": 1 - 1 / f["P0_P0s"]})(c.fanno(0.4)),
         {"fLD": 2.3085, "T*": 258, "P*": 55.6, "dP0": 0.371}, 0.003),
    Case("Ex 12-17", 12, "example", "Fanno flow exit Mach & mass flow", "CFE.fanno_duct",
         lambda: (lambda r, M1: {"Ma2": r.M2, "mdot": 220e3 / (287 * 450) * math.pi * 0.05 ** 2 / 4 * 85})(
             c.fanno_duct(85 / math.sqrt(1.4 * 287 * 450), 450, "220 kPa", 0.023, 27, "5 cm"), None),
         {"Ma2": 0.42, "mdot": 0.284}, 0.03,
         note="book reads Ma2 from coarse Table A-16 (fL*/D); exact Fanno inversion gives 0.410"),
    # --------------------------------------------------- answered end-of-chapter problems
    Case("Prob 12-5", 12, "problem", "stagnation properties", "UEE.stagnation",
         lambda: (lambda r: {"T0": r["T0"], "P0_kPa": r["P0"] / 1e3})(
             run("stagnation", {"T": 245.9, "V": 470, "P": "44 kPa"})), {"T0": 355.8, "P0_kPa": 160.3}, 0.003),
    Case("Prob 12-11", 12, "problem", "static from stagnation state", "UEE.stagnation",
         lambda: (lambda r: {"T": r["T"], "P_MPa": r["P"] / 1e6})(
             run("stagnation", {"T0": "400 degC", "V": 570, "P0": "0.6 MPa", "cp": 1051, "k": 1051 / (1051 - 287)})), {"T": 518.6, "P_MPa": 0.23}, 0.01,
         note="book evaluates cp at the elevated mean temperature (≈1.051 kJ/kg·K, Table A-2b), not 1.005"),
    Case("Prob 12-24E", 12, "problem", "Mach number of steam (ideal gas)", "UEE.speed_of_sound",
         lambda: {"Ma": run("speed_of_sound", {"k": 1.3, "R": 461.5, "T": "700 degF", "V": "900 ft/s"})["Ma"]},
         {"Ma": 0.441}, 0.005),
    Case("Prob 12-27", 12, "problem", "speed-of-sound ratio in isentropic expansion", "UEE.user-equations",
         lambda: {"ratio": solve(["T2 = T1*(P2/P1)**((k - 1)/k)", "ratio = sqrt(T1/T2)"],
                                 {"T1": "60 degC", "P1": "1.5 MPa", "P2": "0.4 MPa", "k": 1.4})["ratio"]},
         {"ratio": 1.21}, 0.005),
    Case("Prob 12-29E", 12, "problem", "speed-of-sound ratio (US)", "UEE.user-equations",
         lambda: {"ratio": solve(["T2 = T1*(P2/P1)**((k - 1)/k)", "ratio = sqrt(T1/T2)"],
                                 {"T1": "200 degF", "P1": "170 psi", "P2": "60 psi", "k": 1.4})["ratio"]},
         {"ratio": 1.16}, 0.005),
    Case("Prob 12-37", 12, "problem", "lowest throat pressure", "CFE.critical_ratios",
         lambda: {"P_kPa": 1200 * c.critical_ratios()["P*/P0"]}, {"P_kPa": 634}, 0.003),
    Case("Prob 12-40", 12, "problem", "isentropic acceleration of CO2", "CFE.isentropic",
         lambda: {"T": 400 * c.T_T0(0.6, 1.289), "P_kPa": 800 * c.P_P0(0.6, 1.289)}, {"T": 380, "P_kPa": 636}, 0.005),
    Case("Prob 12-43E", 12, "problem", "velocity & stagnation state (US)", "UEE.isentropic",
         lambda: (lambda r: {"V_fts": to(r["V"], "ft/s"), "T0_R": to(r["T0"], "R"), "P0_psia": to(r["P0"], "psi"),
                             "rho0": to(r["rho0"], "lbm/ft3")})(
             run("isentropic", {"P": "30 psi", "T": "212 degF", "Ma": 0.8}, extra=["P0 = rho0*R*T0"])),
         {"V_fts": 1016, "T0_R": 758, "P0_psia": 45.7, "rho0": 0.163}, 0.005),
    Case("Prob 12-58", 12, "problem", "sonic state from nozzle inlet", "CFE.isentropic",
         lambda: (lambda T0, M1: {"T*": T0 * 2 / 2.4, "P*_MPa": 0.2 * c.critical_ratios()["P*/P0"] / c.P_P0(M1),
                                  "A*/A1": 1 / c.A_Astar(M1)})(350 + 150 ** 2 / 2010, 150 / math.sqrt(1.4 * 287 * 350)),
         {"T*": 301.0, "P*_MPa": 0.118, "A*/A1": 0.629}, 0.005),
    Case("Prob 12-61", 12, "problem", "back pressure for exit Ma = 1.8", "CFE.isentropic",
         lambda: {"Pb_MPa": 0.8 * c.P_P0(1.8)}, {"Pb_MPa": 0.139}, 0.005),
    Case("Prob 12-79", 12, "problem", "normal shock at exit plane (Ma = 2)", "CFE.normal_shock",
         lambda: (lambda ns: {"P2_MPa": c.P_P0(2.0) * ns.P2_P1, "T2": 300 * c.T_T0(2.0) * ns.T2_T1})(c.normal_shock(2.0)),
         {"P2_MPa": 0.575, "T2": 281}, 0.005),
    Case("Prob 12-80", 12, "problem", "back pressure for shock at exit (Ae/At = 3.5)", "CFE.cd_nozzle",
         lambda: {"Pb_MPa": c.cd_nozzle("2 MPa", 373, 1.0, 3.5, "1 MPa").P_shock_exit / 1e6}, {"Pb_MPa": 0.661}, 0.005),
    Case("Prob 12-94", 12, "problem", "Prandtl–Meyer expansion turn", "CFE.prandtl_meyer",
         lambda: (lambda r: {"Ma2": r.M2, "P2": r.P2 / 1e3, "T2": 280 * c.T_T0(r.M2) / c.T_T0(3.6)})(
             c.prandtl_meyer(3.6, "15 deg", P1="40 kPa")), {"Ma2": 4.81, "P2": 8.31, "T2": 179}, 0.005),
    Case("Prob 12-103", 12, "problem", "Rayleigh heating of supersonic flow", "CFE.rayleigh_heating",
         lambda: (lambda r: {"T2": r.T2, "Ma2": r.M2})(c.rayleigh_heating(2.0, 300, "420 kPa", q=55e3, cp=1005)),
         {"T2": 386, "Ma2": 1.64}, 0.005),
]
