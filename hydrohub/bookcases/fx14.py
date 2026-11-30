"""Chapter 14 items completed from the PDF pages (statements, tables and figure data read from the rendered
pages 741-814 of the book: Figs. P14-23, P14-37E, P14-49E, P14-56E, P14-58, P14-68, 14-89…14-91, Tables 14-1, 14-2,
P14-40E, P14-44)."""
import math
import numpy as np
from scipy import optimize
from . import P
from ..core.units import si
from ..core.props import water, air
from ..engines import turbomachinery as tm
from ..engines.equation_engine import solve, _fD

g = 9.81
GPM = 3.785411784e-3 / 60
LPM = 1 / 60000
CFM = si("1 ft3/min")
HP = 745.7
FT = 0.3048
W20 = water(20)
W77 = water("77 degF")


def _bis(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b); fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def _colebrook(Re, rr):
    if Re < 2300:
        return 64 / Re
    f = 0.02
    for _ in range(60):
        f = (-2 * math.log10(rr / 3.7 + 2.51 / (Re * math.sqrt(f)))) ** -2
    return f


def _req_ref(Q, dz, D, L, eps, K, nu, aexit=0.0):
    """Hand calculation of the required head of a single pipe (Colebrook iterated directly)."""
    if Q <= 0:
        return dz
    V = Q / (math.pi * D * D / 4)
    return dz + (_colebrook(V * D / nu, eps / D) * L / D + K + aexit) * V * V / (2 * g)


def _lsq(V, H):
    n = len(V); x = [v * v for v in V]
    Sx, Sy, Sxx, Sxy = sum(x), sum(H), sum(t * t for t in x), sum(t * h for t, h in zip(x, H))
    s = (n * Sxy - Sx * Sy) / (n * Sxx - Sx * Sx)
    return (Sy - s * Sx) / n, -s


# ------------------------------------------------------------------ Ex 14-1 fan in a ventilation duct
T141 = ([0, 250, 500, 750, 1000, 1200], [0.90, 0.95, 0.90, 0.75, 0.40, 0.0])
RA, RW = 1.184, 998.0
INW = lambda h_air: h_air * RA / RW / 0.0254          # m of air -> inches of water


def _ex14_1(eng=True):
    D, L, eps, K, nu = 0.230, 13.4, 0.15e-3, 1.3 + 5 * 0.21 + 1.8, 1.562e-5
    if eng:
        sysH = tm.pipe_system(0, D, L, eps, K, nu, alpha_exit=1.05)
        fan = tm.Curve(T141[0], T141[1], deg=3)
        op = tm.operating_point(lambda q: fan(q / CFM) * 0.0254 * RW / RA, sysH, Qmax=1200 * CFM)
        return {"H600_inH2O": INW(sysH(0.283)), "V_cfm": op.Q / CFM, "H_inH2O": INW(op.H)}
    c = np.polyfit(T141[0], T141[1], 3)
    req = lambda v: INW(_req_ref(v * CFM, 0, D, L, eps, K, nu, 1.05))
    v = _bis(lambda v: np.polyval(c, v) - req(v), 300, 1200)
    return {"H600_inH2O": INW(_req_ref(0.283, 0, D, L, eps, K, nu, 1.05)), "V_cfm": v, "H_inH2O": req(v)}


# ------------------------------------------------------------------ Ex 14-3 / 14-56E… cavitation
def _npsh_ref(Q, dz, D, L, eps, K, Patm, Pv, rho, nu, a2=1.05):
    V = Q / (math.pi * D * D / 4)
    f = _colebrook(V * D / nu, eps / D)
    return (Patm - Pv) / (rho * g) + dz - (f * L / D + K + a2 - 1) * V * V / (2 * g)


def _ex14_3(eng=True):
    out = {}
    for lab, rho, mu, Pv in (("25C", 997.0, 8.91e-4, 3169.0), ("60C", 983.3, 4.67e-4, 19940.0)):
        args = (si("4.0 ft"), si("4.0 in"), si("10.5 ft"), si("0.02 in"), 0.5 + 3 * 0.3 + 6.0, 101300.0, Pv, rho, mu / rho)
        if eng:
            out[f"NPSH400_ft_{lab}"] = tm.npsh_line(*args)(400 * GPM) / FT
        else:
            out[f"NPSH400_ft_{lab}"] = _npsh_ref(400 * GPM, *args) / FT
    return out


def _cav(eng, T, dz, D, L, K, req, qmax, unit):
    w = water(T)
    args = (dz, D, L, 0.0, K, 101325.0, w["Psat"], w["rho"], w["nu"])
    if eng:
        r = tm.cavitation_limit(tm.npsh_line(*args), req, qmax)
        return r.Q / unit
    return _bis(lambda q: _npsh_ref(q, *args) - req(q), 1e-9, qmax) / unit


def _p14_56E(eng=True, T="77 degF"):
    req = lambda q: (1.0 + 0.0054 * (q / GPM) ** 2) * FT
    return {"V_gpm": _cav(eng, T, 20 * FT, si("1.2 in"), 12 * FT, 0.5 + 0.3 + 6.0, req, 300 * GPM, GPM)}


def _p14_58(eng=True, T=25.0, D=0.024):
    req = lambda q: 2.2 + 0.0013 * (q / LPM) ** 2
    return {"V_Lpm": _cav(eng, T, 2.2, D, 2.8, 0.85 + 0.3, req, 200 * LPM, LPM)}


# ------------------------------------------------------------------ Ex 14-11 (Table 14-2) and 14-90
T142 = ([100, 200, 300, 400, 500, 600, 700], [180, 185, 175, 170, 150, 95, 54], [32, 54, 70, 79, 81, 66, 38])
WA = 1725 * 2 * math.pi / 60
DA = 0.060


def _bep(eng=True):
    """BEP as in the book: 2nd-order least-squares fits of H(V) and of bhp(V) = ρgVH/η (Eq. 14-5), then
    η(V) = ρgV·H_fit/bhp_fit is maximised."""
    V, H, E = (np.array(x, float) for x in T142)
    B = RW * g * V * 1e-6 * H / 100 / (E / 100)
    if eng:
        cH, cB = tm.Curve(V, H, deg=2), tm.Curve(V, B, deg=2)
        eta = lambda q: RW * g * q * 1e-6 * cH(q) / 100 / cB(q)
        v = optimize.minimize_scalar(lambda q: -eta(q), bounds=(100, 700), method="bounded", options={"xatol": 1e-9}).x
        return v, cH(v), eta(v)
    M = np.vstack([V ** 2, V, np.ones_like(V)]).T
    a, b = np.linalg.lstsq(M, H, rcond=None)[0], np.linalg.lstsq(M, B, rcond=None)[0]
    h = lambda q: a[0] * q * q + a[1] * q + a[2]
    eta = lambda q: RW * g * q * 1e-6 * h(q) / 100 / (b[0] * q * q + b[1] * q + b[2])
    lo, hi = 100.0, 700.0
    for _ in range(200):                       # golden-section search by hand
        m1, m2 = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
        if eta(m1) < eta(m2):
            lo = m1
        else:
            hi = m2
    v = 0.5 * (lo + hi)
    return v, h(v), eta(v)


def _ex14_11(eng=True):
    v, h, e = _bep(eng)
    Q, H = v * 1e-6, h / 100
    bhp = RW * g * Q * H / e
    CQ, CH, CP = Q / (WA * DA ** 3), g * H / (WA * DA) ** 2, bhp / (RW * WA ** 3 * DA ** 5)
    QB, HB, rB = 2400e-6, 4.50, 1226.0
    if eng:
        sol = solve(["QB = CQ*wB*DB**3", "g*HB = CH*wB**2*DB**2", "bhpB = CP*rB*wB**3*DB**5"],
                    {"QB": QB, "HB": HB, "CQ": CQ, "CH": CH, "CP": CP, "g": g, "rB": rB})
        DB, wB, bhpB = sol["DB"], sol["wB"], sol["bhpB"]
    else:
        DB = (QB ** 2 * CH / (CQ ** 2 * g * HB)) ** 0.25
        wB = QB / (CQ * DB ** 3); bhpB = CP * rB * wB ** 3 * DB ** 5
    s500 = RW * g * 500e-6 * 1.50 / 0.81
    return {"bhp500_W": s500, "CQ500": 500e-6 / (WA * DA ** 3), "CH500": g * 1.5 / (WA * DA) ** 2,
            "CP500": s500 / (RW * WA ** 3 * DA ** 5), "CQ*": CQ, "CH*": CH, "CP*": CP, "eta*": e,
            "DB": DB, "nB_rpm": wB * 30 / math.pi, "bhpB_W": bhpB}


def _p14_90(eng=True):
    v, h, e = _bep(eng)
    if eng:
        r = tm.specific_speed_pump("1725 rpm", v * 1e-6, h / 100)
        return {"NSp": r.NSp, "NSp_US": r.NSp_US, "kind": r.kind}
    nsp = WA * math.sqrt(v * 1e-6) / (g * h / 100) ** 0.75
    return {"NSp": nsp, "NSp_US": 1725 * math.sqrt(v * 1e-6 / GPM) / (h / 100 / FT) ** 0.75, "kind": "centrifugal"}


# ------------------------------------------------------------------ Ex 14-12 / 14-100 Francis runner
F12 = dict(n="120 rpm", Q=599, r1=1.77, b1=2.62, r2=2.50, b2=0.914)


def _ex14_12(eng=True):
    out = {}
    for a1 in (10, 0, -10):
        if eng:
            r = tm.francis(**F12, alpha2="33 deg", alpha1=f"{a1} deg")
            b2, b1, P, H = r.beta2, r.beta1, r.bhp, r.H
        else:
            w = 120 * math.pi / 30
            V2n = 599 / (2 * math.pi * 2.50 * 0.914); V1n = 599 / (2 * math.pi * 1.77 * 2.62)
            V2t = V2n * math.tan(math.radians(33)); V1t = V1n * math.tan(math.radians(a1))
            b2 = math.degrees(math.atan2(V2n, w * 2.50 - V2t)); b1 = math.degrees(math.atan2(V1n, w * 1.77 - V1t))
            P = 998 * 599 * w * (2.50 * V2t - 1.77 * V1t); H = P / (998 * g * 599)
        out.update({f"beta1_{a1}": b1, f"bhp_MW_{a1}": P / 1e6, f"H_{a1}": H})
        if a1 == 10:
            out["beta2"] = b2
    return out


def _p14_100(eng=True):
    if eng:
        r = tm.francis(**F12, alpha2="33 deg", alpha1="10 deg")
        s = tm.specific_speed_turbine("120 rpm", r.bhp, r.H)
        return {"NSt": s.NSt, "NSt_US": s.NSt_US}
    e = _ex14_12(False)
    n = 120 * math.pi / 30 * math.sqrt(e["bhp_MW_10"] * 1e6 / 998) / (g * e["H_10"]) ** 1.25
    return {"NSt": n, "NSt_US": 43.46 * n}


# ------------------------------------------------------------------ 14-24/25/26 free delivery and pump in Fig. P14-23
AEX24 = (0.15 + 1.05) / 0.6 ** 4        # contraction loss + exit KE, both on the exit velocity (d = 0.6 D)


def _p14_24(eps=0.0, pump=None, eng=True):
    D, L, K, dz = 0.020, 6.7, 0.5 + 2 * 2.4 + 3 * 0.9, -4.6
    H = pump or (lambda q: 0.0)        # free delivery: the pump adds no head
    if eng:
        sysH = tm.pipe_system(dz, D, L, eps, K, W20["nu"], alpha_exit=AEX24)
        return {"V_Lpm": tm.operating_point(H, sysH, Qmax=200 * LPM).Q / LPM}
    return {"V_Lpm": _bis(lambda v: H(v * LPM) - _req_ref(v * LPM, dz, D, L, eps, K, W20["nu"], AEX24), 0.01, 200)}


P26 = lambda q: 17.6 - 0.00426 * (q / LPM) ** 2


# ------------------------------------------------------------------ 14-37E family (Fig. P14-37E)
K37 = 0.5 + 2.0 + 6.8 + 3 * 0.34
P37 = lambda q: (125 - 2.5 * (q / GPM) ** 2) * FT
T40 = ([0, 4, 8, 12, 16, 20, 24], [38, 37, 34, 29, 21, 12, 0])


def _p14_37(L=124, pump=P37, eng=True):
    args = (22 * FT, si("1.20 in"), L * FT, si("0.0011 in"), K37, W77["nu"])
    if eng:
        return {"V_gpm": tm.operating_point(pump, tm.pipe_system(*args, alpha_exit=1.05), Qmax=30 * GPM).Q / GPM}
    return {"V_gpm": _bis(lambda v: pump(v * GPM) - _req_ref(v * GPM, *args, 1.05), 0.01, 30)}


def _p14_38(eng=True):
    out = _p14_37(eng=eng)
    args = (22 * FT, si("1.20 in"), 124 * FT, si("0.0011 in"), K37, W77["nu"])
    for v in (2, 4, 6, 8):
        out[f"Hreq_ft_{v}"] = (tm.pipe_system(*args, alpha_exit=1.05)(v * GPM) if eng else _req_ref(v * GPM, *args, 1.05)) / FT
    return out


def _p14_40(eng=True):
    if eng:
        c = tm.Curve(T40[0], T40[1], deg=2)
        H0, a = np.linalg.lstsq(np.vstack([np.ones(7), -np.array(T40[0], float) ** 2]).T, np.array(T40[1], float), rcond=None)[0]
    else:
        H0, a = _lsq(*T40)
    out = {"H0_ft": H0, "a_ft_gpm2": a}
    out.update(_p14_37(pump=lambda q: (H0 - a * (q / GPM) ** 2) * FT, eng=eng))
    return out


# ------------------------------------------------------------------ 14-44 replacement pump in the 14-41 system
T44 = ([0, 5, 10, 15, 20, 25, 30], [46.5, 46, 42, 37, 29, 16.5, 0])
K41 = 0.5 + 17.5 + 5 * 0.92 + 1.05


def _p14_44(eng=True):
    if eng:
        H0, a = np.linalg.lstsq(np.vstack([np.ones(7), -np.array(T44[0], float) ** 2]).T, np.array(T44[1], float), rcond=None)[0]
        op = tm.operating_point(lambda q: H0 - a * (q / LPM) ** 2,
                                tm.pipe_system(7.85, 0.0203, 176.5, 0.25e-3, K41, W20["nu"]), Qmax=40 * LPM)
        V = op.Q / LPM
    else:
        H0, a = _lsq(*T44)
        V = _bis(lambda v: H0 - a * v * v - _req_ref(v * LPM, 7.85, 0.0203, 176.5, 0.25e-3, K41, W20["nu"]), 0.01, 40)
    return {"H0_m": H0, "a_m_Lpm2": a, "V_Lpm": V, "ratio_to_14_41": V / 11.6}


# ------------------------------------------------------------------ 14-49E family (Fig. P14-49E)
A25 = air(25)


def _p14_49(K=4.6 + 3 * 0.21 + 1.8, eng=True):
    fan = lambda q: (2.30 - 8.5e-6 * (q / CFM) ** 2) * 0.0254 * 998 / A25["rho"]
    args = (0, si("9.06 in"), 34 * FT, si("0.0059 in"), K, A25["nu"])
    if eng:
        return {"V_scfm": tm.operating_point(fan, tm.pipe_system(*args, alpha_exit=1.05), Qmax=600 * CFM).Q / CFM}
    return {"V_scfm": _bis(lambda v: fan(v * CFM) - _req_ref(v * CFM, *args, 1.05), 1, 600)}


def _p14_50(eng=True):
    target = _p14_49(eng=eng)["V_scfm"] / 2
    if eng:
        Kd = optimize.brentq(lambda kd: _p14_49(K=4.6 + 3 * 0.21 + kd)["V_scfm"] - target, 1.8, 500)
    else:
        q = target * CFM; V = q / (math.pi * si("9.06 in") ** 2 / 4)
        fanH = (2.30 - 8.5e-6 * target ** 2) * 0.0254 * 998 / A25["rho"]
        f = _colebrook(V * si("9.06 in") / A25["nu"], si("0.0059 in") / si("9.06 in"))
        Kd = fanH / (V * V / (2 * g)) - f * 34 * FT / si("9.06 in") - 1.05 - 4.6 - 3 * 0.21
    return {"K_damper": Kd}


# ------------------------------------------------------------------ 14-68 vane-axial fan, stator upstream (Fig. P14-68)
def _p14_68(eng=True):
    Va, wr, bst = 31.4, 1800 * math.pi / 30 * 0.50, 26.6
    if eng:
        Vt_in = -Va * math.tan(math.radians(bst))          # stator swirl is opposite to the rotor rotation
        lead = tm.propeller_pitch(Va, "1800 rpm", 0.50, 0.0)
        rel_in = math.degrees(math.atan((wr - Vt_in) / Va))
        rel_out = math.degrees(math.atan(wr / Va))          # axial (swirl-free) outflow
        return {"beta_rl": rel_in, "beta_rt": rel_out, "check_pitch": lead}
    return {"beta_rl": math.degrees(math.atan((wr + Va * math.tan(math.radians(bst))) / Va)),
            "beta_rt": math.degrees(math.atan(wr / Va)), "check_pitch": math.degrees(math.atan(Va / wr))}


# ------------------------------------------------------------------ 14-77E hydroelectric plant
def _p14_77(eng=True):
    w = water("70 degF"); Q = 203000 * GPM; H = 1065 * FT
    if eng:
        s = solve(["Wfluid = n*rho*g*Q*H", "Welec = Wfluid*eta_t*(1 - loss)*eta_g"],
                  {"n": 12, "rho": w["rho"], "g": g, "Q": Q, "H": H, "eta_t": 0.952, "loss": 0.035, "eta_g": 0.945})
        return {"P_MW": s["Welec"] / 1e6}
    return {"P_MW": 12 * w["rho"] * g * Q * H * 0.952 * 0.965 * 0.945 / 1e6}


# ------------------------------------------------------------------ 14-97…99 turbines of Figs. 14-89…91
FIGT = {"14-97": ("Round Butte (Francis radial)", 180, 119e6, 105),
        "14-98": ("Smith Mountain (Francis mixed)", 100, 194e6, 54.9),
        "14-99": ("Warwick (Kaplan)", 100, 5.37e6, 9.75)}


def _nst(pid, eng=True):
    name, n, P_, H = FIGT[pid]
    if eng:
        r = tm.specific_speed_turbine(f"{n} rpm", P_, H)
        return {"NSt": r.NSt, "NSt_US": r.NSt_US}
    v = n * math.pi / 30 * math.sqrt(P_ / 998) / (g * H) ** 1.25
    return {"NSt": v, "NSt_US": 43.46 * v}


def _bhp(Q, H, eta, eng=True):
    if eng:
        return solve(["bhp = rho*g*Q*H/eta"], {"rho": 998.0, "g": g, "Q": Q, "H": H, "eta": eta})["bhp"] / HP
    return 62.30 * (Q / GPM * 0.13368 / 60) * H / FT / eta / 550


CASES = [
    P("Ex 14-1", "fan operating point in a ventilation duct (Table 14-1)", "TME.Curve + pipe_system + operating_point",
      _ex14_1, {"H600_inH2O": 0.709, "V_cfm": 650, "H_inH2O": 0.83}, ref=lambda: _ex14_1(False), tol=0.03,
      note="book operating point (≈ 650 cfm, 0.83 in) is read from Fig. 14-13; fan curve = cubic fit of Table 14-1"),
    P("Ex 14-2", "brake power of two impeller options", "UEE (bhp = ρgQH/η)",
      lambda: {"bhp_825": _bhp(370 * GPM, 24 * FT, 0.70), "bhp_1275": _bhp(370 * GPM, 72 * FT, 0.765)},
      {"bhp_825": 3.20, "bhp_1275": 8.78}, tol=0.005, note="operating points (24 ft/70 %, 72 ft/76.5 %) as stated in the text"),
    P("Ex 14-3", "available NPSH at 400 gpm (25 °C and 60 °C)", "TME.npsh_line", _ex14_3,
      {"NPSH400_ft_25C": 23.5}, ref=lambda: _ex14_3(False), tol=0.015,
      note="maximum flow (≈ 600 / 555 gpm) needs the NPSH_required curve of Fig. 14-21 (chart only)"),
    P("Ex 14-4", "two-lobe pump flow rate", "TME (positive displacement)", lambda: {"V_cm3min": 900 * 2 * 0.45 / 0.5},
      {"V_cm3min": 1620}, tol=1e-6),
    P("Ex 14-11", "geometrically similar pump: BEP, D_B, n_B, bhp_B (Table 14-2)", "TME.Curve + scaling laws",
      _ex14_11, {"bhp500_W": 9.07, "CQ500": 0.0128, "CH500": 0.125, "CP500": 0.00198, "CQ*": 0.0112, "CH*": 0.133,
                 "CP*": 0.00184, "eta*": 0.812, "DB": 0.108, "nB_rpm": 1610, "bhpB_W": 160},
      ref=lambda: _ex14_11(False), tol=0.02,
      note="BEP from 2nd-order fits of H and bhp (V* ≈ 438 cm³/s, as in Fig. 14-78); book values rounded from its plot"),
    P("Ex 14-12", "Francis runner: blade angles, power and head for α1 = 10°, 0°, −10°", "TME.francis", _ex14_12,
      {"beta2": 84.1, "beta1_10": 47.9, "bhp_MW_10": 461, "H_10": 78.6, "beta1_0": 42.8, "bhp_MW_0": 509, "H_0": 86.8,
       "beta1_-10": 38.5, "bhp_MW_-10": 557, "H_-10": 95.0}, ref=lambda: _ex14_12(False), tol=0.005),
    P("14-24", "free-delivery flow through the system of Fig. P14-23", "TME.pipe_system + operating_point",
      lambda: _p14_24(), {"V_Lpm": 36.0}, ref=lambda: _p14_24(eng=False), tol=0.005,
      note="Fig. P14-23: two valves (2.4), three elbows (0.9), inlet 0.5; exit contraction 0.15 and α = 1.05 on V_exit"),
    P("14-25", "same with rough pipe ε = 0.50 mm", "TME.pipe_system + operating_point", lambda: _p14_24(0.5e-3),
      ref=lambda: _p14_24(0.5e-3, eng=False)),
    P("14-26", "operating point with H = 17.6 − 0.00426 V² (Lpm)", "TME.pipe_system + operating_point",
      lambda: _p14_24(pump=P26), ref=lambda: _p14_24(pump=P26, eng=False)),
    P("14-37E", "pump capacity, reservoir-to-reservoir (Fig. P14-37E)", "TME.pipe_system + operating_point",
      lambda: _p14_37(), {"V_gpm": 6.34}, ref=lambda: _p14_37(eng=False), tol=0.005,
      note="Fig. P14-37E: Δz = 22 ft, D = 1.20 in, L = 124 ft, ε = 0.0011 in, ΣK = 11.37 (+ exit 1.05); water 25 °C"),
    P("14-38E", "required vs available head and operating point (plot data)", "TME.pipe_system + operating_point",
      _p14_38, ref=lambda: _p14_38(False)),
    P("14-39E", "same with total pipe length 1124 ft", "TME.pipe_system + operating_point", lambda: _p14_37(L=1124),
      ref=lambda: _p14_37(L=1124, eng=False)),
    P("14-40E", "least-squares fit of Table P14-40E and new operating point", "TME (least squares) + operating_point",
      _p14_40, ref=lambda: _p14_40(False), note="Paul is wrong: the low-head pump delivers less than 6.34 gpm"),
    P("14-44", "replacement pump from Table P14-44 in the 14-41 system", "TME (least squares) + operating_point",
      _p14_44, ref=lambda: _p14_44(False), note="ratio < 2: April has not achieved her goal"),
    P("14-49E", "fan–hood–duct operating point (Fig. P14-49E)", "TME.pipe_system + operating_point", lambda: _p14_49(),
      {"V_scfm": 452}, ref=lambda: _p14_49(eng=False), tol=0.005, note="air at 77 °F, exit α = 1.05"),
    P("14-50E", "damper loss coefficient that halves the flow", "TME.pipe_system + Brent", _p14_50, ref=lambda: _p14_50(False)),
    P("14-51E", "same ignoring all minor losses", "TME.pipe_system + operating_point", lambda: _p14_49(K=0.0),
      ref=lambda: _p14_49(K=0.0, eng=False)),
    P("14-56E", "maximum flow without cavitation, water 77 °F (Fig. P14-56E)", "TME.npsh_line + cavitation_limit",
      lambda: _p14_56E(), ref=lambda: _p14_56E(False),
      note="suction side: inlet 0.5 + one elbow 0.3 + one globe valve 6.0, 12 ft of 1.2-in smooth pipe, surface 20 ft above inlet"),
    P("14-57E", "same at 150 °F", "TME.npsh_line + cavitation_limit", lambda: _p14_56E(T="150 degF"),
      ref=lambda: _p14_56E(False, T="150 degF")),
    P("14-58", "maximum flow without cavitation, water 25 °C (Fig. P14-58)", "TME.npsh_line + cavitation_limit",
      lambda: _p14_58(), ref=lambda: _p14_58(False)),
    P("14-59", "same at 80 °C and 90 °C", "TME.npsh_line + cavitation_limit",
      lambda: {"V80": _p14_58(T=80)["V_Lpm"], "V90": _p14_58(T=90)["V_Lpm"]},
      ref=lambda: {"V80": _p14_58(False, T=80)["V_Lpm"], "V90": _p14_58(False, T=90)["V_Lpm"]}),
    P("14-60", "same with the pipe diameter doubled", "TME.npsh_line + cavitation_limit", lambda: _p14_58(D=0.048),
      ref=lambda: _p14_58(False, D=0.048)),
    P("14-68", "vane-axial fan rotor blade angles at r = 0.50 m (stator upstream)", "TME (velocity triangles)", _p14_68,
      ref=lambda: _p14_68(False),
      note="stator swirl opposes rotation (Fig. P14-68); rotor blade count should share no factor with the 18 stator blades (e.g. 13, 17, 19)"),
    P("14-77E", "electric output of a 12-turbine hydro plant", "UEE (energy chain)", _p14_77, ref=lambda: _p14_77(False)),
    P("14-90", "specific speed of the Example 14-11 pump at its BEP", "TME.Curve + specific_speed_pump", _p14_90,
      ref=lambda: _p14_90(False)),
    *[P(pid, f"turbine specific speed — {FIGT[pid][0]}", "TME.specific_speed_turbine", (lambda p=pid: _nst(p)),
        ref=(lambda p=pid: _nst(p, False)), note="data from the figure caption")
      for pid in ("14-97", "14-98", "14-99")],
    P("14-100", "turbine specific speed of Example 14-12 (α1 = 10°)", "TME.francis + specific_speed_turbine", _p14_100,
      ref=lambda: _p14_100(False)),
]
