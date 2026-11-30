"""Chapter 12 items completed from the PDF pages (statements read from the rendered pages 696-703)."""
import math
from scipy import optimize
from . import P
from ..engines import compressible as c
from ..engines.relations import run


def _bis(f, a, b):
    for _ in range(200):
        m = 0.5 * (a + b)
        if f(a) * f(m) <= 0:
            b = m
        else:
            a = m
    return 0.5 * (a + b)


# 12-25E  steam, P = 120 psia, V = 900 ft/s, k = 1.3, Ma over 350..700 °F
_TF = (350, 400, 450, 500, 550, 600, 650, 700)


def _p12_25E(eng=True):
    out = {}
    for tf in _TF:
        T = (tf + 459.67) / 1.8
        if eng:
            out[f"Ma_{tf}"] = run("speed_of_sound", {"k": 1.3, "R": 461.5, "T": T, "V": 900 * 0.3048})["Ma"]
        else:
            out[f"Ma_{tf}"] = 900 / math.sqrt(1.3 * 0.1102 * 25037 * (tf + 459.67))
    return out


# 12-26  P v^k = const  ->  c^2 = (dP/drho)_s = kP/rho = kRT
def _p12_26(eng=True):
    import sympy as sp
    out = {}
    for (k, R, T, rho) in ((1.4, 287, 300, 1.2), (1.667, 2077, 500, 0.3), (1.3, 461.5, 800, 2.0)):
        if eng:
            r, C = sp.symbols("rho C", positive=True)
            Pexpr = C * r ** k                                  # P = C ρ^k  (P v^k = const)
            C0 = rho * R * T / rho ** k
            out[f"c_{k}"] = math.sqrt(float(sp.diff(Pexpr, r).subs({r: rho, C: C0})))
        else:
            out[f"c_{k}"] = math.sqrt(k * R * T)
    return out


# 12-56 / 12-57  illustrative C-D nozzle A/A* = 1 + 2.5(x − 0.5)², Ma = 1 at the throat
def _nozzle(inlet_supersonic, eng=True):
    out = {}
    for x in (0.0, 0.25, 0.5, 0.75, 1.0):
        AA = 1 + 2.5 * (x - 0.5) ** 2
        sup = (x > 0.5) != (not inlet_supersonic) if x != 0.5 else False
        sup = (x > 0.5) if not inlet_supersonic else (x < 0.5)
        if eng:
            M = 1.0 if x == 0.5 else c.M_from_A(AA, supersonic=sup)
            PP0 = c.P_P0(M)
        else:
            M = 1.0 if x == 0.5 else _bis(lambda m: (1 / m) * ((2 + 0.4 * m * m) / 2.4) ** 3 - AA,
                                          *((1.0, 10.0) if sup else (1e-4, 1.0)))
            PP0 = (1 + 0.2 * M * M) ** -3.5
        out[f"Ma_{x}"] = M; out[f"PP0_{x}"] = PP0; out[f"Vc0_{x}"] = M * math.sqrt(1 / (1 + 0.2 * M * M))
    return out


# 12-112  Rayleigh: Ma1 = 1.8, T01 = 600 K, P01 = 210 kPa, heated to choking
def _p12_112(eng=True):
    if eng:
        T0s = 600 / c.rayleigh(1.8)["T0_T0s"]
        return {"T0max": T0s, "Tmax": T0s * c.T_T0(1.0)}
    M2, k = 1.8 ** 2, 1.4
    T0r = (k + 1) * M2 * (2 + (k - 1) * M2) / (1 + k * M2) ** 2
    return {"T0max": 600 / T0r, "Tmax": 600 / T0r * 2 / (k + 1)}


# 12-127  Fanno: D = 0.2 m, V1 = 150 m/s, T1 = 500 K, P1 = 200 kPa, f = 0.014, length where V doubles
def _p12_127(eng=True):
    D, f, T1, P1, V1 = 0.2, 0.014, 500.0, 200e3, 150.0
    if eng:
        M1 = V1 / math.sqrt(1.4 * 287 * T1)
        r1 = c.fanno(M1)
        M2 = optimize.brentq(lambda M: c.fanno(M)["V_Vs"] / r1["V_Vs"] - 2, M1, 1.0)
        L = (r1["fLs_D"] - c.fanno(M2)["fLs_D"]) * D / f
        d = c.fanno_duct(M1, T1, P1, f, L, D)
        return {"L": L, "dP_kPa": (P1 - d.P2) / 1e3, "Ma2": d.M2}
    a1 = math.sqrt(1.4 * 287 * T1); M1 = V1 / a1
    fl = lambda M: (1 - M * M) / (1.4 * M * M) + 1.2 / 1.4 * math.log(2.4 * M * M / (2 + 0.4 * M * M))
    vr = lambda M: M * math.sqrt(2.4 / (2 + 0.4 * M * M))
    M2 = _bis(lambda M: vr(M) / vr(M1) - 2, M1, 1.0)
    pr = lambda M: math.sqrt(2.4 / (2 + 0.4 * M * M)) / M
    return {"L": (fl(M1) - fl(M2)) * D / f, "dP_kPa": (P1 - P1 * pr(M2) / pr(M1)) / 1e3, "Ma2": M2}


# 12-130  argon Fanno line, D = 8 cm, V1 = 70 m/s, T1 = 520 K, P1 = 350 kPa
_T130 = (400, 420, 440, 460, 480, 500, 510, 520)


def _p12_130(eng=True):
    k, cp, R, T1, P1, V1 = 1.667, 520.3, 208.1, 520.0, 350e3, 70.0
    T01 = T1 + V1 * V1 / (2 * cp)
    out = {"T01": T01}
    if eng:
        M1 = V1 / math.sqrt(k * R * T1); r1 = c.fanno(M1, k)
        for T2 in _T130:
            M2 = M1 if T2 == T1 else optimize.brentq(lambda M: c.fanno(M, k)["T_Ts"] / r1["T_Ts"] - T2 / T1, 1e-4, 1.0)
            P2 = P1 * c.fanno(M2, k)["P_Ps"] / r1["P_Ps"]
            out[f"ds_{T2}"] = cp * math.log(T2 / T1) - R * math.log(P2 / P1)
    else:
        for T2 in _T130:
            V2 = math.sqrt(2 * cp * (T01 - T2))
            P2 = P1 * (V1 / V2) * (T2 / T1)
            out[f"ds_{T2}"] = cp * math.log(T2 / T1) - R * math.log(P2 / P1)
    return out


# 12-135 / 12-136  van der Waals CO2
_M = 44.01
_VDW = {"R": 8314.47 / _M, "a": 364.3e3 / _M ** 2, "b": 0.0427 / _M}
_EOS = "R*T/(v - b) - a/v**2"


def _p12_135(eng=True):
    T, P, k, R = 323.15, 200e3, 1.288, _VDW["R"]
    if eng:
        r = c.speed_of_sound_eos(_EOS, T, P, _VDW, k=k)
        return {"c_vdW": r.c, "c_ideal": run("speed_of_sound", {"k": k, "R": R, "T": T, "V": 1})["c"]}
    a, b = _VDW["a"], _VDW["b"]
    v = _bis(lambda v: R * T / (v - b) - a / v ** 2 - P, 0.05, 1.0)
    dPdv = -R * T / (v - b) ** 2 + 2 * a / v ** 3
    return {"c_vdW": math.sqrt(-k * v * v * dPdv), "c_ideal": math.sqrt(k * R * T)}


def _p12_136(eng=True):
    """Eq. 12-10 check: the exact isentropic slope (via s(T, v) and cv) equals k(∂P/∂ρ)_T with k = cp/cv."""
    cv = 0.657e3
    out = {}
    for T, P in ((323.15, 200e3), (400.0, 5e6), (300.0, 2e6)):
        if eng:
            out[f"c_{int(T)}_{int(P / 1e3)}"] = c.speed_of_sound_eos(_EOS, T, P, _VDW, cv=cv).c
        else:
            R, a, b = _VDW["R"], _VDW["a"], _VDW["b"]
            v0 = R * T / P                                    # bracket around the ideal-gas volume (v > b)
            v = _bis(lambda v: R * T / (v - b) - a / v ** 2 - P, 0.2 * v0, 5 * v0)
            PvT = -R * T / (v - b) ** 2 + 2 * a / v ** 3; PTv = R / (v - b)
            k = (cv - T * PTv ** 2 / PvT) / cv               # cp − cv = −T(∂P/∂T)²/(∂P/∂v)
            out[f"c_{int(T)}_{int(P / 1e3)}"] = math.sqrt(k * (-v * v * PvT))   # Eq. 12-10: c² = k(∂P/∂ρ)_T
    return out


# 12-165  combustion gases k = 1.33, R = 280: Ma1 = 2, T1 = 510 K, P1 = 180 kPa, D = 10 cm, f = 0.010, shock at 2 m
def _p12_165(eng=True):
    k, R, D, f, L1 = 1.33, 280.0, 0.10, 0.010, 2.0
    if eng:
        a = c.fanno_duct(2.0, 510, 180e3, f, L1, D, k=k, R=R)
        ns = c.normal_shock(a.M2, k)
        T3, P3 = a.T2 * ns.T2_T1, a.P2 * ns.P2_P1
        b = c.fanno_duct(ns.M2, T3, P3, f, 1e3, D, k=k, R=R)
        b = c.fanno_duct(ns.M2, T3, P3, f, b.Lstar * (1 - 1e-9), D, k=k, R=R)
        return {"Ma_shock": a.M2, "Lstar_after": b.Lstar, "V2": b.V2, "T2": b.T2, "P2_kPa": b.P2 / 1e3}
    fl = lambda M: (1 - M * M) / (k * M * M) + (k + 1) / (2 * k) * math.log((k + 1) * M * M / (2 + (k - 1) * M * M))
    tt = lambda M: (k + 1) / (2 + (k - 1) * M * M)
    Mx = _bis(lambda M: fl(M) - (fl(2.0) - f * L1 / D), 1.0001, 2.0)
    Tx = 510 * tt(Mx) / tt(2.0); Px = 180e3 * (math.sqrt(tt(Mx)) / Mx) / (math.sqrt(tt(2.0)) / 2.0)
    My = math.sqrt((Mx * Mx + 2 / (k - 1)) / (2 * k / (k - 1) * Mx * Mx - 1))
    Ty = Tx * (1 + (k - 1) / 2 * Mx * Mx) / (1 + (k - 1) / 2 * My * My)
    Py = Px * (1 + k * Mx * Mx) / (1 + k * My * My)
    Ts = Ty / tt(My); Ps = Py / (math.sqrt(tt(My)) / My)
    return {"Ma_shock": Mx, "Lstar_after": fl(My) * D / f, "V2": math.sqrt(k * R * Ts), "T2": Ts, "P2_kPa": Ps / 1e3}


CASES = [
    P("12-23", "Mach number of an Airbus A-340 at cruise", "UEE.speed_of_sound",
      lambda: {"Ma": run("speed_of_sound", {"k": 1.4, "R": 287, "T": 213.15, "V": 945 / 3.6})["Ma"]},
      ref=lambda: {"Ma": 945 / 3.6 / math.sqrt(1.4 * 287 * 213.15)},
      note="cruise 945 km/h at −60 °C (statement read from p. 670)"),
    P("12-25E", "steam Mach number vs temperature, 350–700 °F (parametric)", "UEE.speed_of_sound",
      _p12_25E, {"Ma_700": 0.441}, ref=lambda: _p12_25E(False), tol=0.01,
      note="book value 0.441 is the 700 °F end point (Prob. 12-24E answer); other points checked against hand calculation"),
    P("12-26", "speed of sound from P v^k = const", "UEE.symbolic derivative", _p12_26, ref=lambda: _p12_26(False),
      note="c² = d(Cρ^k)/dρ = kP/ρ = kRT, verified at three states"),
    P("12-56", "C-D nozzle, subsonic inlet, Ma = 1 at throat (variation table for the sketch)", "CFE.isentropic",
      lambda: _nozzle(False), ref=lambda: _nozzle(False, False),
      note="illustrative nozzle A/A* = 1 + 2.5(x − 0.5)²: P falls, V and Ma rise all along (supersonic after the throat)"),
    P("12-57", "C-D nozzle, supersonic inlet, Ma = 1 at throat (variation table for the sketch)", "CFE.isentropic",
      lambda: _nozzle(True), ref=lambda: _nozzle(True, False),
      note="supersonic inlet decelerates to Ma = 1 at the throat: P rises, V and Ma fall all along (subsonic after the throat)"),
    P("12-112", "highest temperature by heating a supersonic Rayleigh flow", "CFE.rayleigh", _p12_112,
      ref=lambda: _p12_112(False), note="Ma1 = 1.8, T01 = 600 K: heating to choking gives T0* (and static T* at Ma = 1)"),
    P("12-127", "Fanno length where the velocity doubles and pressure drop", "CFE.fanno_duct", _p12_127,
      ref=lambda: _p12_127(False)),
    P("12-130", "argon Fanno line (Δs vs T2, parametric)", "CFE.fanno", _p12_130, ref=lambda: _p12_130(False),
      note="T01 = 524.7 K, so the stated upper limit T2 = 540 K is unreachable on the Fanno line; evaluated for 400–520 K"),
    P("12-135", "speed of sound in CO2 from van der Waals EOS vs ideal gas", "CFE.speed_of_sound_eos", _p12_135,
      ref=lambda: _p12_135(False), note="k = 1.288 (CO2, Table A-1); c² = −k v² (∂P/∂v)_T"),
    P("12-136", "Eq. 12-10 from Eq. 12-9 (cyclic rule) — numerical identity check", "CFE.speed_of_sound_eos", _p12_136,
      ref=lambda: _p12_136(False), tol=1e-6,
      note="engine: exact isentropic slope via s(T, v) and cv; reference: k(∂P/∂ρ)_T with k = cp/cv (van der Waals CO2)"),
    P("12-165", "combustion-gas Fanno flow with a normal shock at 2 m", "CFE.fanno_duct + normal_shock", _p12_165,
      ref=lambda: _p12_165(False),
      note="statement read from p. 677; duct length not stated → exit taken as the choking (sonic) point, as in the book's Prob. 12-125"),
]
