"""HYE — Hydrology & Routing Engine (Modules 08, 11, 12).

Rational method, SCS-CN runoff, unit-hydrograph convolution, SCS triangular
synthetic UH, Muskingum channel routing, level-pool (modified Puls) reservoir
routing, Gumbel EV-I flood frequency.  Mass conservation is reported for all
routing procedures.  Results depend on local design criteria (IDF, CN tables)
that the user must supply — no regional criteria are embedded.
"""
from __future__ import annotations
import math
import numpy as np
from scipy import optimize

from ..core.report import Report, Result, fmt


def rational(C, i_mm_h, A_km2):
    Q = C * i_mm_h * A_km2 / 3.6
    rep = Report(problem="Rational method")
    rep.step("Peak discharge", "Q = C i A / 3.6 (SI)", f"{C}·{i_mm_h}·{A_km2}/3.6", f"Q = {fmt(Q)} m³/s")
    rep.results = {"Q": Q}
    return Result(Q=Q, report=rep)


def scs_runoff(P_mm, CN, lam=0.2):
    S = 25400 / CN - 254
    Ia = lam * S
    Qr = (P_mm - Ia) ** 2 / (P_mm - Ia + S) if P_mm > Ia else 0.0
    rep = Report(problem="SCS Curve Number runoff")
    rep.step("Retention", "S = 25400/CN − 254", "", f"S = {fmt(S)} mm, Ia = {fmt(Ia)} mm")
    rep.step("Runoff depth", "Q = (P − Ia)²/(P − Ia + S)", "", f"Q = {fmt(Qr)} mm")
    rep.results = {"Q_mm": Qr, "S": S}
    return Result(Q_mm=Qr, S=S, Ia=Ia, report=rep)


def convolve_uh(excess, uh):
    """Direct-runoff hydrograph by discrete convolution of excess depths with UH ordinates."""
    out = np.convolve(np.asarray(excess, float), np.asarray(uh, float))
    rep = Report(problem="Unit hydrograph convolution")
    rep.step("Convolution", "Q_n = Σ P_m U_{n−m+1}", "", f"peak = {fmt(out.max())}")
    rep.results = {"Qpeak": float(out.max())}
    return Result(Q=out, Qpeak=float(out.max()), report=rep)


def scs_triangular_uh(A_km2, tc_h, dt_h):
    tp = dt_h / 2 + 0.6 * tc_h
    qp = 2.08 * A_km2 / tp  # m³/s per cm of excess
    tb = 2.67 * tp
    rep = Report(problem="SCS triangular unit hydrograph")
    rep.step("Peak", "t_p = Δt/2 + 0.6 t_c ; q_p = 2.08 A / t_p", "", f"t_p = {fmt(tp)} h, q_p = {fmt(qp)} m³/s/cm")
    rep.results = {"tp": tp, "qp": qp, "tb": tb}
    return Result(tp=tp, qp=qp, tb=tb, report=rep)


def muskingum(inflow, K, X, dt, O0=None):
    D = 2 * K * (1 - X) + dt
    C0 = (dt - 2 * K * X) / D; C1 = (dt + 2 * K * X) / D; C2 = (2 * K * (1 - X) - dt) / D
    I = np.asarray(inflow, float)
    O = np.zeros_like(I); O[0] = I[0] if O0 is None else O0
    for n in range(len(I) - 1):
        O[n + 1] = C0 * I[n + 1] + C1 * I[n] + C2 * O[n]
    rep = Report(problem="Muskingum routing")
    rep.step("Coefficients", "C0, C1, C2 (ΣC = 1)", f"K = {K}, X = {X}, Δt = {dt}",
             f"C0 = {fmt(C0)}, C1 = {fmt(C1)}, C2 = {fmt(C2)}")
    rep.check("ΣC = 1", abs(C0 + C1 + C2 - 1) < 1e-12)
    if C0 < 0 or C2 < 0:
        rep.warnings.append("Negative coefficient: choose Δt between 2KX and 2K(1−X).")
    rep.results = {"Opeak": float(O.max()), "attenuation": float(I.max() - O.max())}
    return Result(O=O, Opeak=float(O.max()), C=(C0, C1, C2), report=rep)


def level_pool(inflow, dt, storage_of_h, outflow_of_h, h0=0.0):
    """Modified Puls: (2S/Δt + O)_{n+1} = I_n + I_{n+1} + (2S/Δt − O)_n."""
    I = np.asarray(inflow, float)
    h = h0
    H = [h]; O = [outflow_of_h(h)]
    for n in range(len(I) - 1):
        lhs = I[n] + I[n + 1] + 2 * storage_of_h(h) / dt - outflow_of_h(h)
        h = optimize.brentq(lambda hh: 2 * storage_of_h(hh) / dt + outflow_of_h(hh) - lhs, 0.0, 1e4)
        H.append(h); O.append(outflow_of_h(h))
    O = np.array(O)
    vin = np.trapezoid(I, dx=dt); vout = np.trapezoid(O, dx=dt)
    dS = storage_of_h(H[-1]) - storage_of_h(H[0])
    rep = Report(problem="Level-pool reservoir routing (modified Puls)")
    rep.step("Routing", "(2S/Δt + O)_{n+1} = I_n + I_{n+1} + (2S/Δt − O)_n", "",
             f"O_peak = {fmt(O.max())} m³/s, h_max = {fmt(max(H))} m")
    err = abs(vin - vout - dS) / max(vin, 1e-12)
    rep.check("volume balance V_in − V_out = ΔS (trapezoidal)", err < 1e-2, f"rel. error {err:.2e}")
    rep.results = {"Opeak": float(O.max()), "hmax": float(max(H))}
    return Result(O=O, h=np.array(H), Opeak=float(O.max()), hmax=float(max(H)), report=rep)


def gumbel(annual_max, T):
    x = np.asarray(annual_max, float)
    m, s = x.mean(), x.std(ddof=1)
    KT = -math.sqrt(6) / math.pi * (0.5772 + math.log(math.log(T / (T - 1))))
    xT = m + KT * s
    rep = Report(problem="Gumbel EV-I flood frequency")
    rep.step("Frequency factor", "K_T = −(√6/π)[0.5772 + ln ln(T/(T−1))]", f"T = {T}", f"K_T = {fmt(KT)}")
    rep.step("Design value", "x_T = x̄ + K_T s", f"{fmt(m)} + {fmt(KT)}·{fmt(s)}", f"x_T = {fmt(xT)}")
    rep.results = {"xT": xT, "KT": KT}
    return Result(xT=xT, KT=KT, mean=m, std=s, report=rep)
