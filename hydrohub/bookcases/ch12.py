"""Chapter 12 — Compressible flow."""
import math
from . import Case
from ..engines import compressible as c
from ..engines.relations import run
from ..engines.equation_engine import solve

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
]
