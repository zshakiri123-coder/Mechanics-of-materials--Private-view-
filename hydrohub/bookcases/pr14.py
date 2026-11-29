"""Chapter 14 end-of-chapter problems (turbomachinery)."""
import math
import numpy as np
from . import P, RFI
from ..core.units import si, to
from ..core.props import water, air
from ..engines import turbomachinery as tm

g = 9.81
LPM = 1 / 60000            # m³/s per Lpm
GPM = 3.785411784e-3 / 60  # m³/s per gpm
HP = 745.7


def _swamee(Re, rr):
    return 0.25 / math.log10(rr / 3.7 + 5.74 / Re ** 0.9) ** 2


def _bis(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b); fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def _lsq_parabola(V, H):
    """H = H0 − a V² by least squares (normal equations written out)."""
    n = len(V); x = [v * v for v in V]
    Sx, Sy, Sxx, Sxy = sum(x), sum(H), sum(t * t for t in x), sum(t * h for t, h in zip(x, H))
    slope = (n * Sxy - Sx * Sy) / (n * Sxx - Sx * Sx)
    return (Sy - slope * Sx) / n, -slope


# ---- 14-41 family: pump H = 24.4 − 0.0678 V² (Lpm) in a reservoir-to-reservoir pipe ----
NU20 = water(20)["nu"]


def _p1441(dz=7.85, D=0.0203, K=0.5 + 17.5 + 5 * 0.92 + 1.05):
    pump = lambda q: 24.4 - 0.0678 * (q / LPM) ** 2
    sysH = tm.pipe_system(dz, D, 176.5, 0.25e-3, K, NU20)
    return {"V_Lpm": tm.operating_point(pump, sysH, Qmax=0.01).Q / LPM}


def _p1441_ref(dz=7.85, D=0.0203, K=0.5 + 17.5 + 5 * 0.92 + 1.05):
    def resid(V):
        q = V * LPM; U = q / (math.pi * D * D / 4)
        f = _swamee(U * D / 1.004e-6, 0.25e-3 / D)
        return 24.4 - 0.0678 * V * V - dz - (f * 176.5 / D + K) * U * U / (2 * g)
    return {"V_Lpm": _bis(resid, 0.01, math.sqrt(24.4 / 0.0678))}


# ---- 14-52 family: fan H0 = 60 mm H2O, a = 2.5e-7 mm/(Lpm)² on a 150-mm duct ----
AIR25 = air(25)
K52 = 3.3 + 3 * 0.21 + 1.8 + 0.36 + 6.6


def _p1452(K=K52, aexit=1.05):
    rho = AIR25["rho"]
    fan = lambda q: (60 - 2.5e-7 * (q / LPM) ** 2) * 1e-3 * 998 / rho
    sysH = tm.pipe_system(0, 0.15, 24.5, 0.15e-3, K, AIR25["nu"], alpha_exit=aexit)
    return {"V_Lpm": tm.operating_point(fan, sysH, Qmax=0.5).Q / LPM}


def _p1452_ref(K=K52, aexit=1.05):
    rho, nu = AIR25["rho"], AIR25["nu"]
    def resid(V):
        U = V * LPM / (math.pi * 0.15 ** 2 / 4)
        f = _swamee(U * 0.15 / nu, 0.001)
        return (60 - 2.5e-7 * V * V) * 1e-3 * 998 / rho - (f * 24.5 / 0.15 + K + aexit) * U * U / (2 * g)
    return {"V_Lpm": _bis(resid, 1, math.sqrt(60 / 2.5e-7))}


# ---- pump tables ----
T27 = ([0, 4, 8, 12, 16, 20, 24], [19, 18.5, 17, 14.5, 10.5, 6, 0], [0.06, 0.064, 0.069, 0.074, 0.079, 0.08, 0.078])
T31 = ([0, 6, 12, 18, 24, 30, 36], [47.5, 46.2, 42.5, 36.2, 26.2, 15.0, 0], [133, 142, 153, 164, 172, 174, 174])


def _eff_rows(Qs, Hs, bhps):
    return {f"eta_{i}": 998 * g * q * h / p for i, (q, h, p) in enumerate(zip(Qs, Hs, bhps)) if 0 < i < len(Qs) - 1}


def _p1427E():
    V, H, B = T27
    return _eff_rows([v * GPM for v in V], [si(f"{h} ft") for h in H], [b * HP for b in B])


def _p1427E_ref():
    V, H, B = T27     # US units: 62.3 lbm/ft³ → ft·lbf/s ÷ 550
    return {f"eta_{i}": 62.3 * (v / 448.83) * h / 550 / b for i, (v, h, b) in enumerate(zip(V, H, B)) if 0 < i < len(V) - 1}


def _fit_op(table, dz, b):
    V, H, _ = table
    c = tm.Curve(V, H, deg=2)          # engine: least squares in V (full quadratic) …
    H0, a = np.linalg.lstsq(np.vstack([np.ones(len(V)), -np.array(V, float) ** 2]).T, np.array(H, float), rcond=None)[0]
    pump = lambda v: H0 - a * v * v    # … book form H0 − aV² used for the operating point
    r = tm.operating_point(pump, lambda v: dz + b * v * v, Qmax=max(V) * 2)
    return {"V": r.Q, "H": r.H}


def _fit_op_ref(table, dz, b):
    V, H, _ = table
    H0, a = _lsq_parabola(V, H)
    v = math.sqrt((H0 - dz) / (a + b))
    return {"V": v, "H": dz + b * v * v}


def _clip(H0, a):
    return lambda v: max(H0 - a * v * v, 0.0)      # bypassed pump adds no head (and no loss)


def _p1461():
    s = tm.series(_clip(5.3, 0.0438), _clip(7.8, 0.0347))
    return {"H0": s(0), "V_free": _bis(lambda v: s(v) - 1e-12, 0, 50), "V_bypass": math.sqrt(5.3 / 0.0438)}


def _francis_out(r, Q):
    return {"alpha2": r.alpha2, "alpha1": r.alpha1, "beta2": r.beta2, "beta1": r.beta1, "bhp_MW": r.bhp / 1e6, "H": r.H}


def _francis_ref(n_rpm, Q, r1, b1, r2, b2, a2=None, a1=None, B2=None, B1=None, rho=998.0):
    w = n_rpm * 2 * math.pi / 60
    V2n = Q / (2 * math.pi * r2 * b2); V1n = Q / (2 * math.pi * r1 * b1)
    V2t = V2n * math.tan(math.radians(a2)) if a2 is not None else w * r2 - V2n / math.tan(math.radians(B2))
    V1t = V1n * math.tan(math.radians(a1)) if a1 is not None else w * r1 - V1n / math.tan(math.radians(B1))
    bhp = rho * Q * w * (r2 * V2t - r1 * V1t)
    return {"alpha2": math.degrees(math.atan(V2t / V2n)), "alpha1": math.degrees(math.atan(V1t / V1n)),
            "beta2": math.degrees(math.atan2(V2n, w * r2 - V2t)), "beta1": math.degrees(math.atan2(V1n, w * r1 - V1t)),
            "bhp_MW": bhp / 1e6, "H": bhp / (rho * g * Q)}


F78 = dict(n="180 rpm", Q=340, r1=1.42, b1=2.20, r2=2.00, b2=0.731)
F80 = dict(n="100 rpm", Q=80, r1=1.30, b1=2.10, r2=2.00, b2=0.85)
F81 = dict(n="120 rpm", Q=4.70e6 * GPM, r1=si("4.40 ft"), b1=si("7.20 ft"), r2=si("6.60 ft"), b2=si("2.60 ft"))


def _nst_ref(n_rpm, bhp, H, rho=998.0):
    return n_rpm * 2 * math.pi / 60 * math.sqrt(bhp / rho) / (g * H) ** 1.25


def _nsp_ref(n_rpm, Q, H):
    return n_rpm * 2 * math.pi / 60 * math.sqrt(Q) / (g * H) ** 0.75


def _turbine_sp(fr, **kw):
    r = tm.francis(**fr, **kw)
    s = tm.specific_speed_turbine(fr["n"], r.bhp, r.H)
    return {"NSt": s.NSt, "NSt_US": s.NSt_US}


def _turbine_sp_ref(n_rpm, fr, **kw):
    r = _francis_ref(n_rpm, fr["Q"], fr["r1"], fr["b1"], fr["r2"], fr["b2"], **kw)
    nst = _nst_ref(n_rpm, r["bhp_MW"] * 1e6, r["H"])
    return {"NSt": nst, "NSt_US": nst * 43.46}


ETA104 = 450 / (998 * g * 17 / 3600 * 15)


CASES = [
    P("14-27E", "pump efficiency per table row (US)", "TME (ρ g Q H / bhp)", _p1427E, ref=_p1427E_ref, tol=0.005,
      note="Table P14-27E data printed beside Prob. 14-24 in the PDF text"),
    P("14-28", "same efficiencies from metric conversion", "TME (ρ g Q H / bhp)",
      lambda: _p1427E(), ref=lambda: _eff_rows([v * 3.785411784 for v in T27[0]], [h * 0.3048 for h in T27[1]],
                                               [b * 745.7 for b in T27[2]]) and
      {k: 998 * g * (T27[0][int(k[4:])] * 3.785411784 / 60000) * (T27[1][int(k[4:])] * 0.3048) / (T27[2][int(k[4:])] * 745.7)
       for k in _p1427E()}),
    P("14-30E", "operating point with fitted pump curve (US)", "TME.Curve + operating_point",
      lambda: (lambda r: {"V_gpm": r["V"], "H_ft": r["H"]})(_fit_op(T27, 15.5, 0.00986)), {"V_gpm": 9.14, "H_ft": 16.3}, tol=0.005),
    P("14-31", "pump efficiency per table row (metric)", "TME (ρ g Q H / bhp)",
      lambda: _eff_rows([v * LPM for v in T31[0]], T31[1], T31[2]),
      ref=lambda: {f"eta_{i}": 998 * 9.81 * v / 60000 * h / b for i, (v, h, b) in enumerate(zip(*T31)) if 0 < i < 6}),
    P("14-33", "operating point with fitted pump curve (metric)", "TME.Curve + operating_point",
      lambda: _fit_op(T31, 10.0, 0.0185), ref=lambda: _fit_op_ref(T31, 10.0, 0.0185)),
    P("14-34", "shutoff head and free delivery from table fit", "TME (least squares)",
      lambda: (lambda c: {"H0": c[0], "a": c[1], "Vmax": math.sqrt(c[0] / c[1])})(
          np.linalg.lstsq(np.vstack([np.ones(4), -np.array([20, 30, 40, 50.]) ** 2]).T, np.array([21, 18.4, 14, 7.6]), rcond=None)[0]),
      ref=lambda: (lambda H0, a: {"H0": H0, "a": a, "Vmax": math.sqrt(H0 / a)})(*_lsq_parabola([20, 30, 40, 50], [21, 18.4, 14, 7.6]))),
    P("14-36", "operating point, parabolic pump & system curves", "TME.operating_point",
      lambda: (lambda r: {"V": r.Q, "H": r.H})(tm.operating_point(lambda v: 5.30 - 0.0453 * v * v, lambda v: 3.52 + 0.0261 * v * v, Qmax=20)),
      {"V": 4.99, "H": 4.17}, tol=0.003),
    P("14-41", "pump capacity in a reservoir-to-reservoir pipe", "TME.pipe_system + operating_point", _p1441, {"V_Lpm": 11.6},
      tol=0.005),
    P("14-43", "same with Δz = 2.85 m", "TME.pipe_system + operating_point", lambda: _p1441(dz=2.85),
      ref=lambda: _p1441_ref(dz=2.85), tol=0.01, note="reference uses Swamee–Jain friction factor"),
    P("14-45", "same with the pipe diameter doubled", "TME.pipe_system + operating_point", lambda: _p1441(D=0.0406),
      ref=lambda: _p1441_ref(D=0.0406), tol=0.01, note="the '452 SCFM' printed here is the answer of 14-49E"),
    P("14-47", "same neglecting minor losses", "TME.pipe_system + operating_point", lambda: _p1441(K=0.0),
      ref=lambda: _p1441_ref(K=0.0), tol=0.01),
    P("14-52", "fan-duct ventilation operating point", "TME.pipe_system + operating_point", _p1452, {"V_Lpm": 7090}, tol=0.005,
      note="ΣK = 12.69 plus exit kinetic-energy factor 1.05; air at 25 °C"),
    P("14-54", "same ignoring minor losses", "TME.pipe_system + operating_point", lambda: _p1452(K=0, aexit=1.05),
      ref=lambda: _p1452_ref(K=0, aexit=1.05), tol=0.01, note="exit kinetic energy kept (it is not a minor loss)"),
    P("14-55", "fan at shutoff (valve stuck closed): gage pressure", "TME (shutoff head)",
      lambda: {"P_Pa": 998 * g * 60e-3, "H_mm": 60.0}, ref=lambda: {"P_Pa": 9.81 * 998 * 0.06, "H_mm": 60.0},
      note="no flow → same gage pressure downstream of the fan and upstream of the valve"),
    P("14-61", "two pumps in series: shutoff, free delivery, bypass point", "TME.series", _p1461,
      {"H0": 13.1, "V_free": 15.0, "V_bypass": 11.0}, tol=0.005, note="pump 1 is bypassed beyond its own free delivery"),
    P("14-62", "two pumps in parallel: shutoff, free delivery", "TME.parallel",
      lambda: (lambda h: {"H0": h(0), "V_free": _bis(lambda v: h(v), 0.01, 40)})(
          tm.parallel(lambda v: 5.3 - 0.0438 * v * v, lambda v: 7.8 - 0.0347 * v * v, Qmax=100)),
      ref=lambda: {"H0": 7.8, "V_free": math.sqrt(5.3 / 0.0438) + math.sqrt(7.8 / 0.0347)}, tol=0.005),
    P("14-63E", "two-lobe rotary pump flow", "TME (positive displacement)", lambda: {"V_gpm": 2 * 2 * 0.145 * 300}, {"V_gpm": 174}),
    P("14-64E", "three-lobe rotary pump flow", "TME (positive displacement)", lambda: {"V_gpm": 2 * 3 * 0.087 * 300},
      ref=lambda: {"V_gpm": 156.6}),
    P("14-65", "rotary pump, tomato paste", "TME (positive displacement)", lambda: {"V_Lpm": 4 * 3.64 * 400 / 1000},
      ref=lambda: {"V_Lpm": 5.824}),
    P("14-66", "gear pump volume per rotation", "TME (positive displacement)", lambda: {"V_cm3": 28 * 0.350}, {"V_cm3": 9.80},
      note="28 tooth spaces (two 14-tooth gears) from Fig. 14-26c"),
    P("14-67", "centrifugal pump: head (cm) and brake power", "TME.euler_centrifugal",
      lambda: (lambda r: {"H_cm": 100 * r.H, "bhp": r.bhp})(
          tm.euler_centrifugal("750 rpm", 0.573, 0.12, 0.18, 0.24, 0.14, alpha1=0, alpha2="35 deg", rho=998)),
      ref=lambda: (lambda w, V2t: {"H_cm": 100 * w * 0.24 * V2t / g, "bhp": 998 * 0.573 * w * 0.24 * V2t})(
          750 * math.pi / 30, 0.573 / (2 * math.pi * 0.24 * 0.14) * math.tan(math.radians(35)))),
    P("14-75", "Pelton wheel: flow, optimum rpm, power", "TME.pelton",
      lambda: (lambda r: {"Q": r.Q, "n": r.n_rpm, "P_MW": r.bhp / 1e6})(tm.pelton(1.83, 102, 0.10, "165 deg", eta=0.82)),
      {"Q": 0.801, "n": 266, "P_MW": 3.35}, tol=0.005, note="answers printed beside 14-74 in the PDF text"),
    P("14-76", "ideal hydro power per turbine", "TME (ρ g Q H)", lambda: {"P_MW": water(20)["rho"] * g * 1.5 * 650 / 1e6},
      ref=lambda: {"P_MW": 998 * 9.81 * 1.5 * 650 / 1e6}),
    P("14-78", "Francis runner design: blade angles, power, head", "TME.francis",
      lambda: _francis_out(tm.francis(**F78, alpha2="30 deg", alpha1="10 deg"), 340),
      ref=lambda: _francis_ref(180, 340, 1.42, 2.20, 2.00, 0.731, a2=30, a1=10), note="H < H_gross = 90 m → feasible"),
    P("14-80", "Francis runner analysis: gate angle, swirl, power, head", "TME.francis",
      lambda: (lambda r: dict(_francis_out(r, 80), swirl=r.swirl))(tm.francis(**F80, beta2="66 deg", beta1="18.5 deg")),
      ref=lambda: dict(_francis_ref(100, 80, 1.30, 2.10, 2.00, 0.85, B2=66, B1=18.5), swirl="reverse")),
    P("14-81E", "Francis runner analysis (US)", "TME.francis",
      lambda: (lambda r: {"alpha2": r.alpha2, "alpha1": r.alpha1, "bhp_hp": r.bhp / HP, "H_ft": r.H / 0.3048, "swirl": r.swirl})(
          tm.francis(**F81, beta2="82 deg", beta1="46 deg")),
      ref=lambda: (lambda r: {"alpha2": r["alpha2"], "alpha1": r["alpha1"], "bhp_hp": r["bhp_MW"] * 1e6 / HP, "H_ft": r["H"] / 0.3048,
                              "swirl": "reverse" if r["alpha1"] < 0 else "forward"})(
          _francis_ref(120, 4.70e6 * GPM, 4.40 * 0.3048, 7.20 * 0.3048, 6.60 * 0.3048, 2.60 * 0.3048, B2=82, B1=46))),
    P("14-87", "pump specific speed at BEP (14.0 Lpm)", "TME.specific_speed_pump",
      lambda: (lambda r: {"NSp": r.NSp, "NSp_US": r.NSp_US, "kind": r.kind})(
          tm.specific_speed_pump("4200 rpm", 14 * LPM, 24.4 - 0.0678 * 14 ** 2)),
      {"NSp": 0.199, "NSp_US": 545, "kind": "centrifugal"}, tol=0.005),
    P("14-89", "fan specific speed at BEP (13 600 Lpm)", "TME.specific_speed_pump",
      lambda: (lambda r: {"NSp": r.NSp, "kind": r.kind})(
          tm.specific_speed_pump("600 rpm", 13600 * LPM, (60 - 2.5e-7 * 13600 ** 2) * 1e-3 * 998 / AIR25["rho"])),
      ref=lambda: {"NSp": _nsp_ref(600, 13600 / 60000, (60 - 2.5e-7 * 13600 ** 2) * 1e-3 * 998 / AIR25["rho"]), "kind": "centrifugal"},
      note="head converted to metres of air (ρ_air at 25 °C)"),
    P("14-91", "aquarium pump type from specific speed", "TME.specific_speed_pump",
      lambda: (lambda r: {"NSp": r.NSp, "kind": r.kind})(tm.specific_speed_pump("1200 rpm", 18 * LPM, 1.6)),
      ref=lambda: {"NSp": _nsp_ref(1200, 18 / 60000, 1.6), "kind": "centrifugal"},
      note="book: centrifugal, ~75 % max efficiency (efficiency read from Fig. 14-73)"),
    P("14-92E", "reactor pump type from specific speed (US)", "TME.specific_speed_pump",
      lambda: (lambda r: {"NSp_US": r.NSp_US, "kind": r.kind})(tm.specific_speed_pump("300 rpm", "2500 gpm", "45 ft")),
      ref=lambda: {"NSp_US": 300 * 2500 ** 0.5 / 45 ** 0.75, "kind": "centrifugal"}),
    P("14-93", "14-91 pump at half speed (homologous)", "TME.affinity + specific_speed_pump",
      lambda: (lambda a: {"V_Lpm": a["QB"] / LPM, "H": a["HB"],
                          "NSp": tm.specific_speed_pump("600 rpm", a["QB"], a["HB"]).NSp})(tm.affinity(QA=18 * LPM, HA=1.6, nA=1200, nB=600)),
      ref=lambda: {"V_Lpm": 9.0, "H": 0.4, "NSp": _nsp_ref(1200, 18 / 60000, 1.6)}),
    *[P(pid, f"turbine specific speed of Prob. {src}", "TME.francis + specific_speed_turbine", run, ref=ref)
      for pid, src, run, ref in (
          ("14-101", "14-80", lambda: _turbine_sp(F80, beta2="66 deg", beta1="18.5 deg"),
           lambda: _turbine_sp_ref(100, F80, B2=66, B1=18.5)),
          ("14-102E", "14-81E", lambda: _turbine_sp(F81, beta2="82 deg", beta1="46 deg"),
           lambda: _turbine_sp_ref(120, F81, B2=82, B1=46)),
          ("14-103", "14-78", lambda: _turbine_sp(F78, alpha2="30 deg", alpha1="10 deg"),
           lambda: _turbine_sp_ref(180, F78, a2=30, a1=10)))],
    P("14-104", "model turbine efficiency", "TME (bhp / ρgQH) + specific_speed_turbine",
      lambda: {"eta": 450 / (998 * g * 17 / 3600 * 15), "NSt": tm.specific_speed_turbine("1500 rpm", 450, 15).NSt},
      {"eta": 0.649}, ref=lambda: {"NSt": _nst_ref(1500, 450, 15)}, tol=0.003, note="N_St ≈ 0.21 → impulse turbine (book)"),
    P("14-105", "prototype rpm, flow and power (H = 50 m, D = 0.40 m)", "TME.turbine_scaling",
      lambda: (lambda r: {"n_rpm": r.nB * 30 / math.pi, "Q_m3h": r.QB * 3600, "bhp_kW": r.bhpB / 1e3})(
          tm.turbine_scaling(0.08, "1500 rpm", 17 / 3600, 15, 450, ETA104, 50, DB=0.40)),
      ref=lambda: (lambda nB: {"n_rpm": nB, "Q_m3h": 17 * (nB / 1500) * 125, "bhp_kW": 0.45 * (nB / 1500) ** 3 * 5 ** 5})(
          1500 * 0.2 * math.sqrt(50 / 15))),
    P("14-107", "Moody step-up of prototype efficiency", "TME.turbine_scaling",
      lambda: {"etaB": tm.turbine_scaling(0.08, "1500 rpm", 17 / 3600, 15, 450, ETA104, 50, DB=0.40).etaB},
      ref=lambda: {"etaB": 1 - (1 - ETA104) * 0.2 ** 0.2}),
    P("14-108", "scaled-up hydroturbine: D, Q, bhp", "TME.turbine_scaling",
      lambda: (lambda r: {"DB": r.DB, "QB": r.QB, "bhp_MW": r.bhpB / 1e6})(
          tm.turbine_scaling(1.50, "150 rpm", 162, 90.0, "132 MW", 0.92, 110, nB="120 rpm")),
      {"DB": 2.07, "QB": 342, "bhp_MW": 341}, tol=0.005),
    P("14-109", "efficiencies of turbines A and B (Moody)", "TME.turbine_scaling",
      lambda: (lambda eA: {"etaA": eA, "etaB": tm.turbine_scaling(1.50, "150 rpm", 162, 90.0, "132 MW", eA, 110, nB="120 rpm").etaB})(
          132e6 / (998 * g * 162 * 90)),
      ref=lambda: (lambda eA: {"etaA": eA, "etaB": 1 - (1 - eA) * (1.5 / (1.5 * 1.25 * math.sqrt(110 / 90))) ** 0.2})(
          132e6 / (998 * 9.81 * 162 * 90))),
    P("14-110", "turbine specific speeds of A and B", "TME.specific_speed_turbine",
      lambda: {"NSt_A": tm.specific_speed_turbine("150 rpm", "132 MW", 90).NSt,
               "NSt_B": tm.specific_speed_turbine("120 rpm", 132e6 * 0.8 ** 3 * (1.25 * math.sqrt(110 / 90)) ** 5, 110).NSt},
      ref=lambda: (lambda n: {"NSt_A": n, "NSt_B": n})(_nst_ref(150, 132e6, 90)), note="homologous → equal N_St (Francis range)"),
    *[RFI(i, "figure/table data not in PDF text", "needs dimensions, tables or curves shown only in a figure or truncated")
      for i in ("14-24", "14-25", "14-26", "14-37E", "14-39E", "14-40E", "14-49E", "14-50E", "14-51E", "14-56E", "14-57E",
                "14-58", "14-59", "14-60", "14-68", "14-77E", "14-90", "14-97", "14-98", "14-99", "14-100")],
]
