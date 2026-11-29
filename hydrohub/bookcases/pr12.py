"""Chapter 12 end-of-chapter problems (compressible flow)."""
import math
from . import P, RFI
from ..core.units import si, to
from ..engines import compressible as c
from ..engines.relations import run
from ..engines.equation_engine import solve

GAS = {"air": (287.0, 1.4, 1005.0), "He": (2077.0, 1.667, 5193.0), "N2": (296.8, 1.4, 1039.0),
       "steam": (461.5, 1.329, 1872.3), "CO2": (188.9, 1.289, 846.0), "Ar": (208.1, 1.667, 520.3)}
TR = "statement truncated in the PDF text"


def stag(gas, T, P, V):
    R, k, cp = GAS[gas]
    r = run("stagnation", {"T": T, "P": P, "V": V, "k": k, "cp": cp})
    return r["T0"], r["P0"]


def stag_ref(gas, T, P, V):
    R, k, cp = GAS[gas]
    T0 = T + V * V / (2 * cp)
    return T0, P * (T0 / T) ** (k / (k - 1))


def critical(gas, T, P, V):
    R, k, cp = GAS[gas]
    T0, P0 = stag(gas, T, P, V)
    cr = c.critical_ratios(k)
    Ts, Ps = T0 * cr["T*/T0"], P0 * cr["P*/P0"]
    return {"T*": Ts, "P*": Ps, "rho*": Ps / (R * Ts)}


def critical_ref(gas, T, P, V):
    R, k, cp = GAS[gas]
    T0, P0 = stag_ref(gas, T, P, V)
    Ts = 2 * T0 / (k + 1); Ps = P0 * (2 / (k + 1)) ** (k / (k - 1))
    return {"T*": Ts, "P*": Ps, "rho*": Ps / (R * Ts)}


def shock_down(M1, P1, T1, R=287.0, k=1.4):
    ns = c.normal_shock(M1, k)
    T2 = T1 * ns.T2_T1
    return {"M2": ns.M2, "P2": P1 * ns.P2_P1, "T2": T2, "V2": ns.M2 * math.sqrt(k * R * T2),
            "P02": P1 / c.P_P0(M1, k) * ns.P02_P01}


def shock_ref(M1, P1, T1, R=287.0, k=1.4):
    M2 = math.sqrt((M1 ** 2 + 2 / (k - 1)) / (2 * k / (k - 1) * M1 ** 2 - 1))
    P2 = P1 * (1 + k * M1 ** 2) / (1 + k * M2 ** 2)
    T2 = T1 * (1 + (k - 1) / 2 * M1 ** 2) / (1 + (k - 1) / 2 * M2 ** 2)
    P02 = P2 * (1 + (k - 1) / 2 * M2 ** 2) ** (k / (k - 1))
    return {"M2": M2, "P2": P2, "T2": T2, "V2": M2 * math.sqrt(k * R * T2), "P02": P02}


def oblique_state(M1, theta, P1, T1, strong=False):
    o = c.oblique_shock(M1, theta, strong=strong)
    return {"beta": o.beta, "M2": o.M2, "P2": P1 * o.P2_P1, "T2": T1 * o.T2_T1}


def fanno_exit(M1, T1, P1, f, L, D, k=1.4, R=287.0):
    r = c.fanno_duct(M1, T1, P1, f, L, D, k, R)
    return r


def _pb_for_shock_area(P0, T0, At, Ae, As):
    from scipy.optimize import brentq
    lo, hi = c.cd_nozzle(P0, T0, At, Ae, 1.0).P_shock_exit, c.cd_nozzle(P0, T0, At, Ae, 1.0).P_sub
    return brentq(lambda Pb: c.cd_nozzle(P0, T0, At, Ae, Pb).A_shock - As, lo * 1.0000001, hi * 0.9999999)


def _pb_ref(P0, AeAt, AsAt, k=1.4):
    M1 = c.M_from_A(AsAt, k, True)
    M2 = math.sqrt((M1 ** 2 + 2 / (k - 1)) / (2 * k / (k - 1) * M1 ** 2 - 1))
    r02 = (M1 / M2) * ((1 + (k - 1) / 2 * M2 ** 2) / (1 + (k - 1) / 2 * M1 ** 2)) ** ((k + 1) / (2 * (k - 1)))
    Me = c.M_from_A(AeAt * r02, k, False)
    return P0 * r02 * (1 + (k - 1) / 2 * Me ** 2) ** (-k / (k - 1))


def _rayleigh_choke(T1, P1, V1, cp=1005.0, k=1.4, R=287.0):
    M1 = V1 / math.sqrt(k * R * T1)
    T01 = T1 + V1 * V1 / (2 * cp)
    T0s = T01 / c.rayleigh(M1, k)["T0_T0s"]
    return cp * (T0s - T01), M1


def _fanno_shock_12_125():
    D, f = 0.05, 0.007
    a = c.fanno_duct(2.8, 380, 80e3, f, 3, D)
    ns = c.normal_shock(a.M2)
    T3, P3 = a.T2 * ns.T2_T1, a.P2 * ns.P2_P1
    b = c.fanno_duct(ns.M2, T3, P3, f, 1, D)
    if b.choked:  # remaining 1 m exceeds L*: the exit is sonic
        b = c.fanno_duct(ns.M2, T3, P3, f, b.Lstar * (1 - 1e-9), D)
    return {"V": b.V2, "T": b.T2, "P_kPa": b.P2 / 1e3}


CASES = [
    P("12-6", "probe (stagnation) temperature vs air speed", "UEE.stagnation",
      lambda: {f"T0_{V}": stag("air", 300, 1e5, V)[0] for V in (1, 10, 100, 1000)},
      ref=lambda: {f"T0_{V}": 300 + V * V / 2010 for V in (1, 10, 100, 1000)}),
    P("12-7", "stagnation T & P of He, N2 and steam", "UEE.stagnation",
      lambda: {f"{g}_{q}": v for g, T, Pp, V in (("He", 323.15, 0.25e6, 240), ("N2", 323.15, 0.15e6, 300), ("steam", 623.15, 0.1e6, 480))
               for q, v in zip(("T0", "P0"), stag(g, T, Pp, V))},
      ref=lambda: {f"{g}_{q}": v for g, T, Pp, V in (("He", 323.15, 0.25e6, 240), ("N2", 323.15, 0.15e6, 300), ("steam", 623.15, 0.1e6, 480))
                   for q, v in zip(("T0", "P0"), stag_ref(g, T, Pp, V))}),
    P("12-8", "isentropic compressor exit temperature & specific work", "CFE.isentropic",
      lambda: (lambda T02: {"T02": T02, "w_kJ": 1.005 * (T02 - 300.15)})(300.15 / c.T_T0(c.M_from_P(1 / 9))),
      ref=lambda: (lambda T02: {"T02": T02, "w_kJ": 1.005 * (T02 - 300.15)})(300.15 * 9 ** (0.4 / 1.4)),
      note="mass flow truncated in PDF text: specific work reported"),
    P("12-9E", "static state of steam from stagnation state (US)", "UEE.stagnation",
      lambda: (lambda r: {"T_R": to(r["T"], "R"), "P_psia": to(r["P"], "psi")})(
          run("stagnation", {"T0": "700 degF", "P0": "120 psi", "V": "900 ft/s", "k": 1.329, "cp": 1872.3})),
      ref=lambda: (lambda T0: (lambda T: {"T_R": T, "P_psia": 120 * (T / T0) ** (1.329 / 0.329)})(
          T0 - 900 ** 2 / (2 * 0.4475 * 25037)))(1159.67), tol=0.003),
    P("12-10", "turbine exit stagnation temperature & work (k = 1.33)", "CFE.isentropic",
      lambda: (lambda T02: {"T02": T02, "w_kJ": 1.33 * 0.287 / 0.33 * (1023.15 - T02)})(
          1023.15 * c.T_T0(c.M_from_P(0.1, 1.33), 1.33)),
      ref=lambda: (lambda T02: {"T02": T02, "w_kJ": 1.1567 * (1023.15 - T02)})(1023.15 * 0.1 ** (0.33 / 1.33)), tol=0.002),
    P("12-19", "speed of sound & Mach number at 300 K and 1000 K", "UEE.speed_of_sound",
      lambda: {f"Ma{T}": run("speed_of_sound", {"k": 1.4, "R": 287, "T": T, "V": 240})["Ma"] for T in (300, 1000)},
      ref=lambda: {f"Ma{T}": 240 / math.sqrt(1.4 * 287 * T) for T in (300, 1000)}),
    P("12-20", "CO2 nozzle inlet & exit Mach numbers", "UEE.user-equations",
      lambda: (lambda r: {"Ma1": r["Ma1"], "Ma2": r["Ma2"]})(solve(
          ["Ma1 = V1/sqrt(k*R*T1)", "V2**2 = V1**2 + 2*cp*(T1 - T2)", "Ma2 = V2/sqrt(k*R*T2)"],
          {"V1": 50, "T1": 1200, "T2": 400, "k": 1.289, "R": 188.9, "cp": 846})), {"Ma1": 0.0925, "Ma2": 3.73}, tol=0.005),
    P("12-21", "nitrogen heat-exchanger inlet & exit Mach numbers", "UEE.user-equations",
      lambda: (lambda r: {"Ma1": r["Ma1"], "Ma2": r["Ma2"]})(solve(
          ["q = cp*(T2 - T1) + (V2**2 - V1**2)/2", "Ma1 = V1/sqrt(k*R*T1)", "Ma2 = V2/sqrt(k*R*T2)"],
          {"q": 120e3, "cp": 1039, "T1": 283.15, "V1": 100, "V2": 200, "k": 1.4, "R": 296.8})),
      ref=lambda: (lambda T2: {"Ma1": 100 / math.sqrt(1.4 * 296.8 * 283.15), "Ma2": 200 / math.sqrt(1.4 * 296.8 * T2)})(
          283.15 + (120e3 - 15000) / 1039)),
    P("12-22", "speed of sound in R-134a (ideal gas)", "UEE.speed_of_sound",
      lambda: {"c": run("speed_of_sound", {"k": 1.108, "R": 81.49, "T": "60 degC", "V": 1})["c"]},
      ref=lambda: {"c": math.sqrt(1.108 * 81.49 * 333.15)}, note="the printed '5.27 kW' belongs to another problem"),
    P("12-28", "speed-of-sound ratio, helium expansion", "UEE.user-equations",
      lambda: {"ratio": solve(["T2 = T1*(P2/P1)**((k - 1)/k)", "ratio = sqrt(T1/T2)"],
                              {"T1": 333.15, "P1": 1.5e6, "P2": 0.4e6, "k": 1.667})["ratio"]},
      ref=lambda: {"ratio": 3.75 ** (0.667 / (2 * 1.667))}),
    P("12-38", "lowest throat T and P for helium", "CFE.critical_ratios", lambda: (lambda r: {"T*": r["T*"], "P*": r["P*"]})(
        critical("He", 800, 0.7e6, 100)), ref=lambda: (lambda r: {"T*": r["T*"], "P*": r["P*"]})(critical_ref("He", 800, 0.7e6, 100))),
    P("12-39", "critical T, P, ρ of air and helium", "CFE.critical_ratios",
      lambda: {f"{g}_{k}": v for g, T, Pp, V in (("air", 373.15, 2e5, 250), ("He", 313.15, 2e5, 300)) for k, v in critical(g, T, Pp, V).items()},
      ref=lambda: {f"{g}_{k}": v for g, T, Pp, V in (("air", 373.15, 2e5, 250), ("He", 313.15, 2e5, 300))
                   for k, v in critical_ref(g, T, Pp, V).items()}),
    P("12-41", "velocity & stagnation state at Ma = 0.8", "UEE.isentropic",
      lambda: (lambda r: {"V": r["V"], "T0": r["T0"], "P0": r["P0"], "rho0": r["rho0"]})(
          run("isentropic", {"P": 2e5, "T": 373.15, "Ma": 0.8}, extra=["P0 = rho0*R*T0"])),
      ref=lambda: (lambda T0: {"V": 0.8 * math.sqrt(1.4 * 287 * 373.15), "T0": T0, "P0": 2e5 * (T0 / 373.15) ** 3.5,
                               "rho0": 2e5 * (T0 / 373.15) ** 3.5 / (287 * T0)})(373.15 * 1.128)),
    P("12-44", "wing leading-edge stagnation temperature", "UEE.isentropic",
      lambda: {"T0": run("isentropic", {"T": 236.15, "Ma": 1.4, "P": 1})["T0"]}, ref=lambda: {"T0": 236.15 * (1 + 0.2 * 1.96)}),
    P("12-54", "max mass flux constant a (k = 1.4, R = 287)", "CFE.mass_flow",
      lambda: {"a": c.mass_flow(1.0, 1.0, 1.0, 1.0)}, ref=lambda: {"a": math.sqrt(1.4 / 287) * (2 / 2.4) ** 3}),
    P("12-55", "c*/c0", "CFE.critical_ratios", lambda: {"r": math.sqrt(c.critical_ratios()["T*/T0"])},
      ref=lambda: {"r": math.sqrt(2 / 2.4)}),
    P("12-59", "sonic state from rest (air 0.2 MPa, 350 K)", "CFE.critical_ratios",
      lambda: (lambda r: {"T*": r["T*"], "P*": r["P*"]})(critical("air", 350, 0.2e6, 0)),
      ref=lambda: {"T*": 350 / 1.2, "P*": 0.2e6 * (1 / 1.2) ** 3.5}),
    P("12-60E", "sonic state from nozzle inlet (US)", "CFE.isentropic",
      lambda: (lambda T0, M1: {"T*_R": T0 * 2 / 2.4, "P*_psia": 30 / c.P_P0(M1) * c.critical_ratios()["P*/P0"],
                               "A*/A1": 1 / c.A_Astar(M1)})(630 + 450 ** 2 / (2 * 0.240 * 25037), 450 / math.sqrt(1.4 * 1716 * 630)),
      {"T*_R": 539, "P*_psia": 17.4, "A*/A1": 0.574}, tol=0.005, note="ENGINE ≠ BOOK: A*/A1 = ρ1V1/(ρ*V*) = 0.584 even from the book's own rounded T*, P*; book prints 0.574 (and '539 K' for 539 R)"),
    P("12-62", "critical state of nitrogen from rest", "CFE.critical_ratios",
      lambda: (lambda r: dict(r, **{"V*": math.sqrt(1.4 * 296.8 * r["T*"])}))(critical("N2", 400, 700e3, 0)),
      ref=lambda: (lambda r: dict(r, **{"V*": math.sqrt(1.4 * 296.8 * r["T*"])}))(critical_ref("N2", 400, 700e3, 0))),
    P("12-63", "area at Ma = 1.2 given 25 cm² at Ma = 2.4 (k = 1.4)", "CFE.isentropic",
      lambda: {"A": 25 * c.A_Astar(1.2) / c.A_Astar(2.4)},
      ref=lambda: {"A": 25 * (1 / 1.2 * (2 / 2.4 * 1.288) ** 3) / (1 / 2.4 * (2 / 2.4 * 2.152) ** 3)}),
    P("12-64", "same for k = 1.33", "CFE.isentropic", lambda: {"A": 25 * c.A_Astar(1.2, 1.33) / c.A_Astar(2.4, 1.33)},
      ref=lambda: (lambda f: {"A": 25 * f(1.2) / f(2.4)})(
          lambda M: 1 / M * (2 / 2.33 * (1 + 0.165 * M * M)) ** (2.33 / 0.66))),
    P("12-65", "converging nozzle vs back pressure (parametric)", "CFE.converging_nozzle",
      lambda: {f"m{p}": c.converging_nozzle("900 kPa", 400, f"{p} kPa", "10 cm2").mdot for p in (700, 100)},
      ref=lambda: {"m700": (lambda M: 0.001 * 900e3 * M * math.sqrt(1.4 / (287 * 400)) * (1 + 0.2 * M * M) ** -3)(
          math.sqrt(5 * ((700 / 900) ** (-1 / 3.5) - 1))), "m100": 0.001 * 900e3 * math.sqrt(1.4 / (287 * 400)) * 1.2 ** -3}),
    P("12-66", "same nozzle at 1 MPa, 1000 K (choked flow)", "CFE.converging_nozzle",
      lambda: {"m": c.converging_nozzle("1 MPa", 1000, "100 kPa", "10 cm2").mdot},
      ref=lambda: {"m": 0.001 * 1e6 * math.sqrt(1.4 / (287 * 1000)) * 1.2 ** -3}),
    P("12-67E", "supersonic wind-tunnel test section at Ma 2 (US)", "CFE.isentropic",
      lambda: (lambda T, Pp: {"P": Pp, "T": T, "V": 2 * math.sqrt(1.4 * 1716 * T), "m": Pp * 144 / (53.34 * T) * 2 * math.sqrt(1.4 * 1716 * T) * 5})(
          559.67 * c.T_T0(2.0), 150 * c.P_P0(2.0)), {"P": 19.1, "T": 311, "V": 1729, "m": 1435}, tol=0.005),
    P("12-81", "back pressure for a shock at A = 2A_t", "CFE.cd_nozzle (inverse)",
      lambda: {"Pb": _pb_for_shock_area(2e6, 373, 1.0, 3.5, 2.0)}, ref=lambda: {"Pb": _pb_ref(2e6, 3.5, 2.0)}),
    P("12-82", "normal shock at Ma 2.5 (SI)", "CFE.normal_shock", lambda: shock_down(2.5, 61.64e3, 262.15),
      ref=lambda: shock_ref(2.5, 61.64e3, 262.15)),
    P("12-83", "entropy change across that shock", "CFE.normal_shock", lambda: {"ds": 0.287 * c.normal_shock(2.5).ds_R},
      ref=lambda: {"ds": -0.287 * math.log(shock_ref(2.5, 1, 1)["P02"] * c.P_P0(2.5))}),
    P("12-84E", "normal shock at Ma 2.5 (US)", "CFE.normal_shock",
      lambda: (lambda r: {"P2": r["P2"], "T2": r["T2"], "P02": r["P02"]})(shock_down(2.5, 10.0, 440.5)),
      ref=lambda: (lambda r: {"P2": r["P2"], "T2": r["T2"], "P02": r["P02"]})(shock_ref(2.5, 10.0, 440.5))),
    P("12-85E", "shock strength vs Ma for air and helium (parametric)", "CFE.normal_shock",
      lambda: {f"{g}{M}": c.normal_shock(M, k).P2_P1 for g, k in (("air", 1.4), ("He", 1.667)) for M in (2, 3.5)},
      ref=lambda: {f"{g}{M}": (2 * k * M * M - (k - 1)) / (k + 1) for g, k in (("air", 1.4), ("He", 1.667)) for M in (2, 3.5)}),
    P("12-86", "normal shock from measured upstream state", "CFE.normal_shock",
      lambda: (lambda M1: dict(shock_down(M1, 22.6e3, 217), M1=M1, P01=22.6e3 / c.P_P0(M1)))(680 / math.sqrt(1.4 * 287 * 217)),
      ref=lambda: (lambda M1: dict(shock_ref(M1, 22.6e3, 217), M1=M1, P01=22.6e3 * (1 + 0.2 * M1 * M1) ** 3.5))(
          680 / math.sqrt(1.4 * 287 * 217))),
    P("12-87", "entropy change across the shock of 12-86", "CFE.normal_shock",
      lambda: {"ds": 0.287 * c.normal_shock(680 / math.sqrt(1.4 * 287 * 217)).ds_R}, {"ds": 0.155}, tol=0.01),
    P("12-89", "Ma 5: minimum shock angle and maximum deflection", "CFE.oblique_shock",
      lambda: {"mu": math.degrees(math.asin(0.2)), "theta_max": c.oblique_shock(5, "10 deg").theta_max},
      ref=lambda: {"mu": 11.537, "theta_max": 41.12}, tol=0.003, note="θ_max from the θ–β–Ma relation (Fig. 12-41 reads ≈41°)"),
    P("12-90", "Ma 3.4 wedge 12°: weak and strong oblique shocks", "CFE.oblique_shock",
      lambda: {f"{n}_{k}": v for n, s in (("weak", False), ("strong", True)) for k, v in oblique_state(3.4, "12 deg", 60e3, 240, s).items()},
      ref=lambda: {f"{n}_{k}": v for n, s in (("weak", False), ("strong", True)) for k, v in _oblique_ref(3.4, 12, 60e3, 240, s).items()}),
    P("12-91", "tilted wedge: expansion above (Prandtl–Meyer)", "CFE.prandtl_meyer",
      lambda: (lambda r: {"Ma2": r.M2, "P2": r.P2 / 1e3, "T2": 260 * c.T_T0(r.M2) / c.T_T0(2.4)})(c.prandtl_meyer(2.4, "15 deg", P1=70e3)),
      {"Ma2": 3.105, "P2": 23.8, "T2": 191}, tol=0.005),
    P("12-92", "Ma 5, 35° deflection below the wedge (strong shock)", "CFE.oblique_shock",
      lambda: oblique_state(5, "35 deg", 70e3, 260, strong=True), ref=lambda: _oblique_ref(5, 35, 70e3, 260, True)),
    P("12-93E", "8° ramp at Ma 2 (US): weak oblique shock", "CFE.oblique_shock",
      lambda: oblique_state(2.0, "8 deg", 8.0, 479.67), ref=lambda: _oblique_ref(2.0, 8, 8.0, 479.67, False)),
    P("12-95E", "15° compression turn at Ma 2 (US)", "CFE.oblique_shock",
      lambda: oblique_state(2.0, "15 deg", 6.0, 480), ref=lambda: _oblique_ref(2.0, 15, 6.0, 480, False)),
    P("12-102", "tubular combustor: fuel rate & exit temperature", "CFE.rayleigh",
      lambda: (lambda M1, T01: (lambda T02: {"T2": T02 * c.T_T0(0.8), "mf": 400e3 / (287 * 500) * 70 * math.pi * 0.0036 *
                                             1005 * (T02 - T01) / 39000e3})(
          T01 * c.rayleigh(0.8)["T0_T0s"] / c.rayleigh(M1)["T0_T0s"]))(70 / math.sqrt(1.4 * 287 * 500), 500 + 70 ** 2 / 2010),
      ref=lambda: (lambda M1, T01: (lambda T0r: (lambda T02: {"T2": T02 / 1.128, "mf": 400e3 / (287 * 500) * 70 * math.pi * 0.0036 *
                                                              1005 * (T02 - T01) / 39000e3})(T01 * T0r(0.8) / T0r(M1)))(
          lambda M: 2.4 * M * M * (2 + 0.4 * M * M) / (1 + 1.4 * M * M) ** 2))(70 / math.sqrt(1.4 * 287 * 500), 500 + 70 ** 2 / 2010)),
    P("12-104", "supersonic Rayleigh flow with cooling (−55 kJ/kg)", "CFE.rayleigh_heating",
      lambda: (lambda r: {"T2": r.T2, "Ma2": r.M2})(c.rayleigh_heating(2.0, 300, "420 kPa", q=-55e3, cp=1005)),
      ref=lambda: _ray_ref(2.0, 300, -55e3)),
    P("12-105", "choked subsonic heating: inlet state", "CFE.rayleigh",
      lambda: (lambda T2: (lambda T02: (lambda T01: (lambda M1: {"M1": M1, "T1": T01 * c.T_T0(M1), "P1": 270 * c.rayleigh(M1)["P_Ps"]})(
          c.rayleigh_M_from_T0(T01 / T02)))(T02 - 60e3 / 1005))(T2 * 1.2))(620 ** 2 / (1.4 * 287)),
      ref=lambda: _ray105_ref()),
    P("12-106E", "heat to choke a duct and pressure drop (US)", "CFE.rayleigh",
      lambda: (lambda V1: (lambda q, M1: {"q_Btu": q / 2326, "dP": 30 - 30 / c.rayleigh(M1)["P_Ps"]})(
          *_rayleigh_choke(800 * 5 / 9, 30 * 6894.76, V1 * 0.3048)))(5 / (30 * 144 / (53.34 * 800) * math.pi / 36)),
      ref=lambda: (lambda V1: (lambda M1: {"q_Btu": 1005 * (800 * 5 / 9 + (V1 * 0.3048) ** 2 / 2010) *
                                           (1 / (2.4 * M1 * M1 * (2 + 0.4 * M1 * M1) / (1 + 1.4 * M1 * M1) ** 2) - 1) / 2326,
                                           "dP": 30 - 30 * (1 + 1.4 * M1 * M1) / 2.4})(V1 / math.sqrt(1.4 * 1716 * 800)))(
          5 / (30 * 144 / (53.34 * 800) * math.pi / 36)), tol=0.005, note="q per unit mass (Btu/lbm); ΔP in psi"),
    P("12-108E", "heat needed to choke a square duct (US)", "CFE.rayleigh",
      lambda: {"q_Btu": _rayleigh_choke(700 * 5 / 9, 80 * 6894.76, 260 * 0.3048)[0] / 2326},
      ref=lambda: (lambda M1: {"q_Btu": 1005 * (700 * 5 / 9 + (260 * 0.3048) ** 2 / 2010) *
                               (1 / (2.4 * M1 * M1 * (2 + 0.4 * M1 * M1) / (1 + 1.4 * M1 * M1) ** 2) - 1) / 2326})(
          260 / math.sqrt(1.4 * 1716 * 700)), tol=0.005),
    P("12-109", "combustor: exit Mach and stagnation-pressure drop", "CFE.rayleigh_heating",
      lambda: (lambda r: {"Ma2": r.M2, "dP0": (r.P01 - r.P02) / 1e3})(c.rayleigh_heating(0.2, 550, "600 kPa", q=200e3 / 0.3, cp=1005)),
      {"Ma2": 0.319, "dP0": 21.8}, tol=0.01),
    P("12-110", "combustor with 300 kJ/s", "CFE.rayleigh_heating",
      lambda: (lambda r: {"Ma2": r.M2})(c.rayleigh_heating(0.2, 550, "600 kPa", q=300e3 / 0.3, cp=1005)),
      ref=lambda: _ray_ref(0.2, 550, 1e6, out=("Ma2",))),
    P("12-111", "maximum heat to argon before choking", "CFE.rayleigh",
      lambda: {"Q_kW": 0.8 * _rayleigh_choke(400, 320e3, 0.2 * math.sqrt(1.667 * 208.1 * 400), cp=520.3, k=1.667, R=208.1)[0] / 1e3},
      ref=lambda: (lambda k: (lambda T01: {"Q_kW": 0.8 * 520.3 * T01 * (1 / ((k + 1) * 0.04 * (2 + (k - 1) * 0.04) / (1 + k * 0.04) ** 2) - 1) / 1e3})(
          400 * (1 + (k - 1) / 2 * 0.04)))(1.667)),
    P("12-121", "Fanno duct length Ma 0.2 → 0.8", "CFE.fanno",
      lambda: {"L": (c.fanno(0.2)["fLs_D"] - c.fanno(0.8)["fLs_D"]) * 0.05 / 0.016},
      ref=lambda: (lambda F: {"L": (F(0.2) - F(0.8)) * 0.05 / 0.016})(
          lambda M: (1 - M * M) / (1.4 * M * M) + 2.4 / 2.8 * math.log(2.4 * M * M / (2 + 0.4 * M * M)))),
    P("12-122", "Fanno: exit Mach, velocity and mass flow", "CFE.fanno_duct",
      lambda: (lambda r: {"Ma2": r.M2, "V2": r.V2, "m": 300e3 / (287 * 500) * 70 * math.pi * 0.0004})(
          c.fanno_duct(70 / math.sqrt(1.4 * 287 * 500), 500, 300e3, 0.023, 15, 0.04)),
      ref=lambda: _fanno_ref(70 / math.sqrt(1.4 * 287 * 500), 0.023 * 15 / 0.04, 70)),
    P("12-123", "vacuum-pump tube: choked mass flow & inlet Mach", "CFE.fanno + isentropic",
      lambda: (lambda M1: {"m": c.mass_flow(math.pi * 0.0025 / 100, 95e3, 290, M1), "Ma1": M1})(c.fanno_M_from_fLD(0.018 * 0.5 / 0.01)),
      {"m": 0.0136, "Ma1": 0.523}, tol=0.01,
      note="friction factor 0.018 (truncated in the text; reproduces both printed answers). Book prints 'kPa' after 0.523 — it is Ma1"),
    P("12-124", "same tube with f = 0.025, L = 1 m", "CFE.fanno + isentropic",
      lambda: {"m": c.mass_flow(math.pi * 0.0025 / 100, 95e3, 290, c.fanno_M_from_fLD(2.5))},
      ref=lambda: (lambda M: {"m": math.pi * 0.25e-4 * 95e3 * M * math.sqrt(1.4 / (287 * 290)) * (1 + 0.2 * M * M) ** -3})(
          _bisect(lambda M: (1 - M * M) / (1.4 * M * M) + 6 / 7 * math.log(2.4 * M * M / (2 + 0.4 * M * M)) - 2.5, 0.05, 0.99))),
    P("12-125", "supersonic Fanno flow with a normal shock", "CFE.fanno_duct + normal_shock", _fanno_shock_12_125,
      {"V": 572, "T": 813, "P_kPa": 328}, tol=0.01,
      note="after the shock L* = 0.52 m < 1 m remaining, so the exit is sonic (book answer = sonic exit state)"),
    P("12-126E", "maximum helium duct length", "CFE.fanno", lambda: {"L_ft": c.fanno(0.2, 1.667)["fLs_D"] * 0.5 / 0.025},
      {"L_ft": 291}, tol=0.005,
      note="ENGINE ≠ BOOK: for helium (k = 1.667) fL*/D = 12.04 → 241 ft; the book's 291 ft is the air (k = 1.4) value fL*/D = 14.53"),
    P("12-128E", "Fanno exit state (US)", "CFE.fanno_duct",
      lambda: (lambda T1: (lambda r: {"V2": to(r.V2, "ft/s"), "T2": r.T2 * 1.8, "P2": to(r.P2, "psi")})(
          c.fanno_duct(si("500 ft/s") / math.sqrt(1.4 * 287 * T1), T1, "50 psi", 0.02, "50 ft", "6 in")))(
          (650 - 500 ** 2 / (2 * 0.240 * 25037)) / 1.8),
      ref=lambda: (lambda T1: (lambda M1: (lambda r: {"V2": r["V2"] / 0.3048, "T2": r["T2"] * 1.8, "P2": 50 * r["Pr"]})(
          _fanno_ref_state(M1, 0.02 * 100, T1)))(si("500 ft/s") / math.sqrt(1.4 * 287 * T1)))(
          (650 - 500 ** 2 / (2 * 0.240 * 25037)) / 1.8), tol=0.003),
    P("12-129", "sonic length for Ma1 = 0.1", "CFE.fanno", lambda: {"L": c.fanno(0.1)["fLs_D"] * 0.1 / 0.02},
      ref=lambda: {"L": ((1 - 0.01) / 0.014 + 6 / 7 * math.log(0.024 / 2.004)) * 5}),
    P("12-131", "air leak from a tire (choked)", "CFE.converging_nozzle",
      lambda: {"m_kgmin": 60 * c.converging_nozzle("314 kPa", 298.15, "94 kPa", math.pi * 0.002 ** 2).mdot}, {"m_kgmin": 0.554},
      tol=0.005),
    P("12-133", "actual air temperature from probe reading", "UEE.stagnation",
      lambda: {"T_C": run("stagnation", {"T0": "85 degC", "V": 250, "P": 1})["T"] - 273.15}, {"T_C": 53.9}, tol=0.003),
    P("12-134", "nitrogen heat exchanger stagnation states", "UEE.stagnation",
      lambda: (lambda T2: (lambda a, b: {"T01": a[0], "P01": a[1], "T02": b[0], "P02": b[1]})(
          stag("N2", 283.15, 150e3, 100), stag("N2", T2, 100e3, 200)))(283.15 + (150e3 - 15000) / 1039),
      ref=lambda: (lambda T2: (lambda a, b: {"T01": a[0], "P01": a[1], "T02": b[0], "P02": b[1]})(
          stag_ref("N2", 283.15, 150e3, 100), stag_ref("N2", T2, 100e3, 200)))(283.15 + (150e3 - 15000) / 1039)),
    P("12-137", "P/P*, T/T*, ρ/ρ* as functions of Ma (numeric check at Ma 0.5)", "CFE.isentropic",
      lambda: {"P": c.P_P0(0.5) / c.critical_ratios()["P*/P0"], "T": c.T_T0(0.5) / c.critical_ratios()["T*/T0"]},
      ref=lambda: {"P": (2.4 / (2 + 0.4 * 0.25)) ** 3.5, "T": 2.4 / (2 + 0.4 * 0.25)}),
    *[RFI(i, "qualitative / truncated", TR) for i in ("12-23", "12-25E", "12-26", "12-56", "12-57", "12-112", "12-127",
                                                      "12-130", "12-135", "12-136")],
]


def _bisect(f, a, b):
    for _ in range(200):
        m = 0.5 * (a + b)
        if f(a) * f(m) <= 0:
            b = m
        else:
            a = m
    return 0.5 * (a + b)


def _oblique_ref(M1, th_deg, P1, T1, strong, k=1.4):
    th = math.radians(th_deg)
    f = lambda b: math.atan(2 / math.tan(b) * (M1 ** 2 * math.sin(b) ** 2 - 1) / (M1 ** 2 * (k + math.cos(2 * b)) + 2)) - th
    mu = math.asin(1 / M1)
    grid = [mu + i * (math.pi / 2 - mu) / 4000 for i in range(1, 4000)]
    roots = [_bisect(f, a, b) for a, b in zip(grid[:-1], grid[1:]) if f(a) * f(b) < 0]
    beta = roots[-1] if strong else roots[0]
    Mn = M1 * math.sin(beta)
    r = shock_ref(Mn, P1, T1, k=k)
    return {"beta": math.degrees(beta), "M2": r["M2"] / math.sin(beta - th), "P2": r["P2"], "T2": r["T2"]}


def _ray_ref(M1, T1, q, cp=1005.0, k=1.4, out=("T2", "Ma2")):
    T0r = lambda M: (k + 1) * M * M * (2 + (k - 1) * M * M) / (1 + k * M * M) ** 2
    Tr = lambda M: (M * (1 + k) / (1 + k * M * M)) ** 2
    T01 = T1 * (1 + (k - 1) / 2 * M1 * M1)
    target = (T01 + q / cp) / (T01 / T0r(M1))
    M2 = _bisect(lambda M: T0r(M) - target, 1.0, 50) if M1 > 1 else _bisect(lambda M: T0r(M) - target, 1e-6, 1.0)
    d = {"T2": T1 * Tr(M2) / Tr(M1), "Ma2": M2}
    return {k_: d[k_] for k_ in out}


def _ray105_ref(k=1.4):
    T2 = 620 ** 2 / (k * 287); T02 = T2 * 1.2; T01 = T02 - 60e3 / 1005
    T0r = lambda M: (k + 1) * M * M * (2 + (k - 1) * M * M) / (1 + k * M * M) ** 2
    M1 = _bisect(lambda M: T0r(M) - T01 / T02, 1e-6, 1.0)
    return {"M1": M1, "T1": T01 / (1 + 0.2 * M1 * M1), "P1": 270 * (1 + k) / (1 + k * M1 * M1)}


def _fanno_ref_state(M1, fLD, T1, k=1.4):
    F = lambda M: (1 - M * M) / (k * M * M) + (k + 1) / (2 * k) * math.log((k + 1) * M * M / (2 + (k - 1) * M * M))
    M2 = _bisect(lambda M: F(M) - (F(M1) - fLD), 1e-4, 1.0)
    t = lambda M: (k + 1) / (2 + (k - 1) * M * M)
    return {"M2": M2, "T2": T1 * t(M2) / t(M1), "V2": M1 * math.sqrt(k * 287 * T1) * M2 * math.sqrt(t(M2)) / (M1 * math.sqrt(t(M1))),
            "Pr": (math.sqrt(t(M2)) / M2) / (math.sqrt(t(M1)) / M1)}


def _fanno_ref(M1, fLD, V1):
    r = _fanno_ref_state(M1, fLD, 500)
    return {"Ma2": r["M2"], "V2": r["V2"], "m": 300e3 / (287 * 500) * V1 * math.pi * 0.0004}
