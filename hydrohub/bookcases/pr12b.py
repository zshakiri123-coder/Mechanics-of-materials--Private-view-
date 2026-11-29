"""Chapter 12 review problems 12-139…12-168, remaining examples, table-generation checks."""
import math
from scipy import optimize
from . import P, RFI, Case
from ..engines import compressible as c
from .pr12 import critical, critical_ref, shock_down, shock_ref, _bisect

HE = dict(R=2077.0, k=1.667, cp=5193.0)


def T0r(M, k=1.4):
    return (k + 1) * M * M * (2 + (k - 1) * M * M) / (1 + k * M * M) ** 2


def fLD(M, k=1.4):
    return (1 - M * M) / (k * M * M) + (k + 1) / (2 * k) * math.log((k + 1) * M * M / (2 + (k - 1) * M * M))


def pitot_ratio(M, k=1.4):   # Rayleigh supersonic Pitot formula P02/P1
    return ((k + 1) ** 2 * M * M / (4 * k * M * M - 2 * (k - 1))) ** (k / (k - 1)) * (1 - k + 2 * k * M * M) / (k + 1)


def AAs(M, k=1.4):
    return 1 / M * (2 / (k + 1) * (1 + (k - 1) / 2 * M * M)) ** ((k + 1) / (2 * (k - 1)))


def _crit_area_ratio(gas_k, gas_R, gas_cp, T, P, V):
    k, R, cp = gas_k, gas_R, gas_cp
    T0 = T + V * V / (2 * cp)
    M1 = V / math.sqrt(k * R * T)
    return {"T*": T0 * 2 / (k + 1), "P*": P * (T0 / T) ** (k / (k - 1)) * (2 / (k + 1)) ** (k / (k - 1)),
            "A*/A1": 1 / AAs(M1, k) if V > 0 else 0.0}


def _eng_crit(k, R, cp, T, P, V):
    T0 = T + V * V / (2 * cp); P0 = P / c.P_P0(V / math.sqrt(k * R * T), k)
    cr = c.critical_ratios(k)
    return {"T*": T0 * cr["T*/T0"], "P*": P0 * cr["P*/P0"],
            "A*/A1": 1 / c.A_Astar(V / math.sqrt(k * R * T), k) if V > 0 else 0.0}


def _nozzle_areas(m, P0, T0, Pe, k, R):
    Me = c.M_from_P(Pe / P0, k)
    At = m / c.mass_flow(1.0, P0, T0, 1.0, R, k)
    return {"At_cm2": At * 1e4, "Ae_cm2": At * c.A_Astar(Me, k) * 1e4}


def _nozzle_areas_ref(m, P0, T0, Pe, k, R):
    Me = math.sqrt(2 / (k - 1) * ((P0 / Pe) ** ((k - 1) / k) - 1))
    At = m / (P0 * math.sqrt(k / (R * T0)) * (2 / (k + 1)) ** ((k + 1) / (2 * (k - 1))))
    return {"At_cm2": At * 1e4, "Ae_cm2": At * AAs(Me, k) * 1e4}


def _p12_158():
    A = math.pi * 0.03 ** 2 / 4
    M1 = c.M_from_P(0.97); T1 = 300 * c.T_T0(M1); V1 = M1 * math.sqrt(1.4 * 287 * T1)
    m = c.mass_flow(A, 100e3, 300, M1)
    Pr2 = c.fanno(M1)["P_Ps"] * 55 / 97
    M2 = optimize.brentq(lambda M: c.fanno(M)["P_Ps"] - Pr2, 0.05, 1.0)
    V2 = V1 * c.fanno(M2)["V_Vs"] / c.fanno(M1)["V_Vs"]
    f = (c.fanno(M1)["fLs_D"] - c.fanno(M2)["fLs_D"]) * 0.03 / 2
    return {"m": m, "V2": V2, "f": f}


def _p12_158_ref():
    k = 1.4; A = math.pi * 0.03 ** 2 / 4
    M1 = math.sqrt(5 * (0.97 ** (-1 / 3.5) - 1)); T1 = 300 / (1 + 0.2 * M1 * M1)
    m = 97e3 / (287 * T1) * M1 * math.sqrt(k * 287 * T1) * A
    PPs = lambda M: 1 / M * math.sqrt((k + 1) / (2 + (k - 1) * M * M))
    M2 = _bisect(lambda M: PPs(M) - PPs(M1) * 55 / 97, 0.05, 1.0)
    VVs = lambda M: M * math.sqrt((k + 1) / (2 + (k - 1) * M * M))
    return {"m": m, "V2": M1 * math.sqrt(k * 287 * T1) * VVs(M2) / VVs(M1), "f": (fLD(M1) - fLD(M2)) * 0.03 / 2}


def _p12_159():
    a, b = c.fanno(2.2), c.fanno(1.8)
    T2 = 250 * b["T_Ts"] / a["T_Ts"]
    return {"V2": 1.8 * math.sqrt(1.4 * 287 * T2), "T2": T2, "P2": 80 * b["P_Ps"] / a["P_Ps"],
            "L": (a["fLs_D"] - b["fLs_D"]) * 0.04 / 0.03}


def _p12_159_ref():
    t = lambda M: 2.4 / (2 + 0.4 * M * M)
    T2 = 250 * t(1.8) / t(2.2)
    return {"V2": 1.8 * math.sqrt(1.4 * 287 * T2), "T2": T2, "P2": 80 * (math.sqrt(t(1.8)) / 1.8) / (math.sqrt(t(2.2)) / 2.2),
            "L": (fLD(2.2) - fLD(1.8)) * 0.04 / 0.03}


def _rayleigh_cool_160(eng=True):
    T01, P01, M1, A = 350, 240e3, 1.2, math.pi * 0.01
    if eng:
        T1, P1 = T01 * c.T_T0(M1), P01 * c.P_P0(M1)
        T02 = T01 * c.rayleigh(2.0)["T0_T0s"] / c.rayleigh(M1)["T0_T0s"]
    else:
        T1, P1 = T01 / (1 + 0.2 * 1.44), P01 / (1 + 0.2 * 1.44) ** 3.5
        T02 = T01 * T0r(2.0) / T0r(M1)
    m = P1 / (287 * T1) * M1 * math.sqrt(1.4 * 287 * T1) * A
    return {"m": m, "Q_kW": m * 1.005 * (T02 - T01)}


def _qmax_square(M1, P1, T1, k, R, cp, eng=True):
    m = P1 / (R * T1) * M1 * math.sqrt(k * R * T1) * 0.01
    T01 = T1 * (1 + (k - 1) / 2 * M1 * M1)
    r = c.rayleigh(M1, k)["T0_T0s"] if eng else T0r(M1, k)
    return {"Q_kW": m * cp * T01 * (1 / r - 1) / 1e3}


def _p12_163(eng=True):
    M1 = 100 / math.sqrt(1.4 * 287 * 400); T01 = 400 + 100 ** 2 / 2010
    f = (lambda M: c.rayleigh(M)["T0_T0s"]) if eng else T0r
    return {"q": 1.005 * T01 * (f(0.8) / f(M1) - 1), "qmax": 1.005 * T01 * (1 / f(M1) - 1)}


def _p12_167(eng=True):
    A = math.pi * 0.03 ** 2; rho1 = 100e3 / (287 * 400); c1 = math.sqrt(1.4 * 287 * 400)
    M1 = 120 / c1
    F = (lambda M: c.fanno(M)["fLs_D"]) if eng else fLD
    L = F(M1) * 0.06 / 0.02
    if eng:
        M1b = c.fanno_M_from_fLD(2 * F(M1))
    else:
        M1b = _bisect(lambda M: fLD(M) - 2 * fLD(M1), 0.01, 0.999)
    return {"L": L, "m": rho1 * 120 * A, "V1_doubled": M1b * c1, "m_doubled": rho1 * M1b * c1 * A}


def _p12_168():
    M1 = optimize.brentq(lambda M: shock_down(M, 110e3, 300)["P02"] - 620e3, 1.01, 10)
    T1 = 340 * c.T_T0(M1)
    return {"Ma1": M1, "V1": M1 * math.sqrt(1.4 * 287 * T1)}


def _p12_168_ref():
    M1 = _bisect(lambda M: pitot_ratio(M) - 620 / 110, 1.01, 10)
    T1 = 340 / (1 + 0.2 * M1 * M1)
    return {"Ma1": M1, "V1": M1 * math.sqrt(1.4 * 287 * T1)}


def _ex12_5(Pb):
    T0 = 873 + 150 ** 2 / 2010; P0 = 1e6 * (T0 / 873) ** 3.5
    return c.converging_nozzle(P0, T0, Pb, 50e-4).mdot


def _s_fanno(M, k=1.4):
    r = c.fanno(M, k)
    return math.log(r["T_Ts"]) - (k - 1) / k * math.log(r["P_Ps"])


def _s_ray(M, k=1.4):
    r = c.rayleigh(M, k)
    return math.log(r["T_Ts"]) - (k - 1) / k * math.log(r["P_Ps"])


def _argmax(f, a, b):
    return optimize.minimize_scalar(lambda M: -f(M), bounds=(a, b), method="bounded", options={"xatol": 1e-10}).x


def _ray_V(M1, q):
    r = c.rayleigh_heating(M1, 300, 100e3, q=q)
    return "increases" if r.V2 > r.V1 else "decreases"


def _p12_138():
    import sympy as sp
    k, R, T, V, rho, dA_A, dV, dT0 = sp.symbols("k R T V rho dA_A dV dT0", positive=True)
    cp = k * R / (k - 1); Pp = rho * R * T
    dT = dT0 - V * dV / cp                      # energy
    dP = -rho * V * dV                          # momentum (frictionless)
    drho_rho = dP / Pp - dT / T                 # ideal gas
    cont = sp.Eq(drho_rho + dA_A + dV / V, 0)   # continuity
    sol = sp.solve(cont, dT0)[0] / T
    Ma2 = V ** 2 / (k * R * T)
    return {"ok": float(sp.simplify(sol - (dA_A + (1 - Ma2) * dV / V)) == 0)}


CASES = [
    P("12-138", "dT0/T = dA/A + (1 − Ma²) dV/V (symbolic derivation)", "SYM (continuity + momentum + energy + ideal gas)",
      _p12_138, {"ok": 1.0}, note="heating or area change accelerates subsonic flow and decelerates supersonic flow"),
    Case("Ex 12-5", 12, "example", "converging nozzle: unchoked and choked mass flow", "CFE.converging_nozzle",
         lambda: {"m_a": _ex12_5(0.7e6), "m_b": _ex12_5(0.4e6)}, {"m_a": 6.77}, 0.005,
         ref=lambda: {"m_b": 50e-4 * 1.045e6 * math.sqrt(1.4 / (287 * 884)) * 1.2 ** -3}),
    Case("Ex 12-8", 12, "example", "maximum-entropy point on the Fanno line", "CFE.fanno + optimiser",
         lambda: {"Ma_smax": _argmax(_s_fanno, 0.2, 3.0)}, {"Ma_smax": 1.0}, 1e-4),
    Case("Ex 12-13", 12, "example", "Rayleigh line: max entropy and max temperature points", "CFE.rayleigh + optimiser",
         lambda: {"Ma_smax": _argmax(_s_ray, 0.2, 3.0), "Ma_Tmax": _argmax(lambda M: c.rayleigh(M)["T_Ts"], 0.2, 3.0)},
         {"Ma_smax": 1.0, "Ma_Tmax": 1 / math.sqrt(1.4)}, 1e-4),
    Case("Ex 12-14", 12, "example", "effect of heating on velocity in Rayleigh flow", "CFE.rayleigh_heating",
         lambda: {"subsonic": _ray_V(0.5, 50e3), "supersonic": _ray_V(2.0, 50e3)},
         {"subsonic": "increases", "supersonic": "decreases"}, 0),
    P("12-78", "V2/V1 across a normal shock (numeric check of the relation)", "CFE.normal_shock",
      lambda: (lambda ns: {"V2/V1": ns.M2 / 2.0 * math.sqrt(ns.T2_T1)})(c.normal_shock(2.0)),
      ref=lambda: {"V2/V1": (2 + 0.4 * 4) / (2.4 * 4)}, note="V2/V1 = (Ma2/Ma1)√(T2/T1) = ρ1/ρ2"),
    P("12-107", "Rayleigh line: entropy change at sample T2 (subsonic branch)", "CFE.rayleigh",
      lambda: (lambda M1: (lambda M2: {"M2": M2, "ds": 1005 * math.log(c.rayleigh(M2)["T_Ts"] / c.rayleigh(M1)["T_Ts"]) -
                                       287 * math.log(c.rayleigh(M2)["P_Ps"] / c.rayleigh(M1)["P_Ps"])})(
          optimize.brentq(lambda M: c.rayleigh(M)["T_Ts"] - c.rayleigh(M1)["T_Ts"] * 1000 / 600, M1, 1 / math.sqrt(1.4))))(
          70 / math.sqrt(1.4 * 287 * 600)),
      ref=lambda: (lambda M1: (lambda Tr: (lambda M2: {"M2": M2, "ds": 1005 * math.log(1000 / 600) -
                                                       287 * math.log((1 + 1.4 * M1 * M1) / (1 + 1.4 * M2 * M2))})(
          _bisect(lambda M: Tr(M) - Tr(M1) * 1000 / 600, M1, 1 / math.sqrt(1.4))))(lambda M: (2.4 * M / (1 + 1.4 * M * M)) ** 2))(
          70 / math.sqrt(1.4 * 287 * 600)), note="parametric plot: T2 = 1000 K sample"),
    P("12-139", "airplane speed from Pitot-static ΔP", "CFE.isentropic",
      lambda: (lambda M: {"V": M * math.sqrt(1.4 * 287 * 268.65), "Ma": M})(c.M_from_P(70.109 / 92.109)),
      {"V": 209, "Ma": 0.637}, tol=0.003),
    P("12-140", "mass-flow parameter at Ma = 1 for k = 1.2, 1.4, 1.6", "CFE.mass_flow",
      lambda: {f"k{k}": c.mass_flow(1, 1, 1, 1.0, R=1.0, k=k) for k in (1.2, 1.4, 1.6)},
      ref=lambda: {f"k{k}": math.sqrt(k) * (2 / (k + 1)) ** ((k + 1) / (2 * (k - 1))) for k in (1.2, 1.4, 1.6)}),
    P("12-141", "helium sonic state and A*/A1", "CFE.critical_ratios + isentropic",
      lambda: _eng_crit(1.667, 2077, 5193, 500, 0.8e6, 120), ref=lambda: _crit_area_ratio(1.667, 2077, 5193, 500, 0.8e6, 120)),
    P("12-142", "same with negligible entrance velocity", "CFE.critical_ratios",
      lambda: (lambda r: {"T*": r["T*"], "P*": r["P*"]})(_eng_crit(1.667, 2077, 5193, 500, 0.8e6, 0)),
      ref=lambda: {"T*": 1000 / 2.667, "P*": 0.8e6 * (2 / 2.667) ** (1.667 / 0.667)}),
    P("12-143", "converging nozzle sample points (Pb = 0.9 and 0.1 MPa)", "CFE.converging_nozzle",
      lambda: (lambda T0: (lambda P0: {f"m_{p}": c.converging_nozzle(P0, T0, p * 1e6, 10e-4).mdot for p in (0.9, 0.1)})(
          0.9e6 * (T0 / 400) ** 3.5))(400 + 180 ** 2 / 2010),
      ref=lambda: (lambda T0: (lambda P0: {"m_0.9": (lambda M: 1e-3 * P0 * M * math.sqrt(1.4 / (287 * T0)) * (1 + 0.2 * M * M) ** -3)(
          math.sqrt(5 * ((0.9e6 / P0) ** (-1 / 3.5) - 1))), "m_0.1": 1e-3 * P0 * math.sqrt(1.4 / (287 * T0)) * 1.2 ** -3})(
          0.9e6 * (T0 / 400) ** 3.5))(400 + 180 ** 2 / 2010), note="parametric: two end points of the sweep"),
    P("12-144", "steam converging nozzle at Pb = 3 MPa (choked)", "CFE.converging_nozzle",
      lambda: (lambda r: {"m": r.mdot, "Pe": r.Pe})(c.converging_nozzle(6e6, 700, 3e6, 8e-4, R=462, k=1.3)),
      ref=lambda: {"m": 8e-4 * 6e6 * math.sqrt(1.3 / (462 * 700)) * (2 / 2.3) ** (2.3 / 0.6), "Pe": 6e6 * (2 / 2.3) ** (1.3 / 0.3)}),
    P("12-145", "P02/P1 across a normal shock (numeric check at Ma 2 and 3)", "CFE.normal_shock",
      lambda: {f"M{M}": shock_down(M, 1.0, 300)["P02"] for M in (2, 3)}, ref=lambda: {f"M{M}": pitot_ratio(M) for M in (2, 3)}),
    P("12-146", "normal shock in nitrogen at Ma 3", "CFE.normal_shock",
      lambda: shock_down(3.0, 700e3 * c.P_P0(3.0), 300 * c.T_T0(3.0), R=296.8),
      ref=lambda: shock_ref(3.0, 700e3 / 36.7327, 300 / 2.8, R=296.8), tol=0.003),
    P("12-147", "engine-inlet diffuser: pressure rise and exit area", "CFE.isentropic",
      lambda: (lambda P0, T0: (lambda P2, T2: {"dP_kPa": P2 - 41.1, "A2": 65 / (P2 * 1e3 / (287 * T2) * 0.3 * math.sqrt(1.4 * 287 * T2))})(
          P0 * c.P_P0(0.3), T0 * c.T_T0(0.3)))(41.1 / c.P_P0(0.8), 242.7 / c.T_T0(0.8)),
      ref=lambda: (lambda T0: (lambda T2, P2: {"dP_kPa": P2 - 41.1, "A2": 65 / (P2 * 1e3 / (287 * T2) * 0.3 * math.sqrt(1.4 * 287 * T2))})(
          T0 / 1.018, 41.1 * (1.128 / 1.018) ** 3.5))(242.7 * 1.128)),
    P("12-148", "helium nozzle throat and exit areas", "CFE.mass_flow + isentropic",
      lambda: _nozzle_areas(0.25, 1e6, 500, 0.1e6, 1.667, 2077), {"At_cm2": 3.51, "Ae_cm2": 5.84}, tol=0.005),
    P("12-149E", "helium nozzle areas (US)", "CFE.mass_flow + isentropic",
      lambda: (lambda r: {k: v / 6.4516 for k, v in r.items()})(_nozzle_areas(0.2 * 0.45359237, 150 * 6894.757, 500, 15 * 6894.757, 1.667, 2077)),
      ref=lambda: (lambda r: {k: v / 6.4516 for k, v in r.items()})(_nozzle_areas_ref(0.2 * 0.45359237, 150 * 6894.757, 500, 15 * 6894.757,
                                                                                    1.667, 2077)), note="areas in in²"),
    P("12-150", "isentropic table entries for k = 1.667 (Ma = 2)", "CFE.isentropic",
      lambda: {"T/T0": c.T_T0(2, 1.667), "P/P0": c.P_P0(2, 1.667), "A/A*": c.A_Astar(2, 1.667)},
      ref=lambda: {"T/T0": 1 / (1 + 0.3335 * 4), "P/P0": (1 + 0.3335 * 4) ** (-1.667 / 0.667), "A/A*": AAs(2, 1.667)}),
    P("12-151", "normal-shock table entries for k = 1.667 (Ma1 = 2)", "CFE.normal_shock",
      lambda: (lambda ns: {"M2": ns.M2, "P2/P1": ns.P2_P1, "T2/T1": ns.T2_T1})(c.normal_shock(2, 1.667)),
      ref=lambda: (lambda r: {"M2": r["M2"], "P2/P1": r["P2"], "T2/T1": r["T2"]})(shock_ref(2, 1.0, 1.0, k=1.667))),
    P("12-152", "critical state of an equimolar O2/N2 mixture", "CFE.critical_ratios",
      lambda: (lambda R: (lambda cr: {"T*": 800 * cr["T*/T0"], "P*": 500 * cr["P*/P0"],
                                      "rho*": 500e3 * cr["P*/P0"] / (R * 800 * cr["T*/T0"])})(c.critical_ratios(1.4)))(8314.47 / 30),
      ref=lambda: {"T*": 800 / 1.2, "P*": 500 * 1.2 ** -3.5, "rho*": 500e3 * 1.2 ** -3.5 / (8314.47 / 30 * 800 / 1.2)}),
    P("12-153", "C-D nozzle design: throat and exit areas for 3 kg/s", "CFE.mass_flow + isentropic",
      lambda: _nozzle_areas(3, 1400e3, 473.15, 100e3, 1.4, 287), ref=lambda: _nozzle_areas_ref(3, 1400e3, 473.15, 100e3, 1.4, 287),
      note="shape plot reduced to its end areas"),
    P("12-154", "isentropic table, air, Ma = 1…10 (samples 3 and 10)", "CFE.isentropic",
      lambda: {f"A{M}": c.A_Astar(M) for M in (3, 10)}, ref=lambda: {f"A{M}": AAs(M) for M in (3, 10)}),
    P("12-156", "normal-shock table, air (samples Ma1 = 3 and 10)", "CFE.normal_shock",
      lambda: {f"P02P01_{M}": c.normal_shock(M).P02_P01 for M in (3, 10)},
      ref=lambda: {f"P02P01_{M}": shock_ref(M, 1, 1)["P02"] * c.P_P0(M) for M in (3, 10)}),
    P("12-157", "normal-shock table, methane k = 1.3 (Ma1 = 3)", "CFE.normal_shock",
      lambda: (lambda ns: {"M2": ns.M2, "P2/P1": ns.P2_P1})(c.normal_shock(3, 1.3)),
      ref=lambda: (lambda r: {"M2": r["M2"], "P2/P1": r["P2"]})(shock_ref(3, 1.0, 1.0, k=1.3))),
    P("12-158", "vacuum-pump tube: mass flow, exit velocity, friction factor", "CFE.isentropic + fanno", _p12_158, ref=_p12_158_ref),
    P("12-159", "supersonic Fanno flow Ma 2.2 → 1.8", "CFE.fanno", _p12_159, ref=_p12_159_ref),
    P("12-160", "Rayleigh cooling Ma 1.2 → 2.0: cooling rate", "CFE.rayleigh", lambda: _rayleigh_cool_160(True),
      ref=lambda: _rayleigh_cool_160(False)),
    P("12-161", "max heat to a square duct before choking (air)", "CFE.rayleigh",
      lambda: _qmax_square(0.4, 400e3, 360, 1.4, 287, 1005), {"Q_kW": 1958}, tol=0.003),
    P("12-162", "same for helium", "CFE.rayleigh", lambda: _qmax_square(0.4, 400e3, 360, 1.667, 2077, 5193),
      ref=lambda: _qmax_square(0.4, 400e3, 360, 1.667, 2077, 5193, eng=False)),
    P("12-163", "heating to Ma 0.8 and maximum heat", "CFE.rayleigh", lambda: _p12_163(True), ref=lambda: _p12_163(False)),
    P("12-164", "cooling from sonic to Ma 1.6", "CFE.rayleigh",
      lambda: {"q": -1.005 * 600 * (1 - c.rayleigh(1.6)["T0_T0s"])}, {"q": -69.8}, tol=0.003,
      note="book prints the magnitude 69.8 kJ/kg (heat removed)"),
    P("12-166", "Fanno length to decelerate Ma 3 → 1", "CFE.fanno", lambda: {"L": c.fanno(3)["fLs_D"] * 0.18 / 0.03},
      ref=lambda: {"L": fLD(3) * 6}),
    P("12-167", "choked duct: mass flow and inlet velocity when length doubles", "CFE.fanno", lambda: _p12_167(True),
      ref=lambda: _p12_167(False)),
    P("12-168", "supersonic Pitot probe: Mach number and velocity", "CFE.normal_shock (inverse)", _p12_168, ref=_p12_168_ref,
      note="P1 = 110 kPa from Fig. P12-168"),
    RFI("12-165", "truncated", "statement truncated in the PDF text (combustion-gas shock problem)"),
]
