"""WHE — Water-Hammer / Transient Engine (Module 09).

Method of Characteristics for a reservoir – pipe – downstream valve system
(Wylie & Streeter, Chaudhry).  Valve closure law τ(t) (linear, or user list),
quasi-steady orifice valve equation, Darcy friction (steady f).  Outputs head
and flow histories, pressure envelopes (max/min along the pipe), cavitation
flag (head below vapour head).  Joukowsky is reported only as a *bound* check,
not as the general solution.

Verification hooks: frictionless instantaneous closure must reproduce exactly
ΔH = a V0 / g, the wave period 4L/a, and mass/energy consistency.
"""
from __future__ import annotations
import math
import numpy as np

from ..core.units import si
from ..core.report import Report, Result, fmt


def wave_speed(K=2.19e9, rho=998.0, D=None, e=None, E=None, c1=1.0):
    K, rho = si(K), si(rho)
    if D is None:
        return math.sqrt(K / rho)
    return math.sqrt((K / rho) / (1 + c1 * K * si(D) / (si(E) * si(e))))


def moc_valve_closure(L, D, a, f, H_res, Q0=None, V0=None, t_close=0.0, t_end=None, N=20,
                      closure="linear", m=1.0, g=9.81, H_vapor=None, tau_table=None):
    L, D, a, H0 = si(L), si(D), si(a), si(H_res)
    A = math.pi * D * D / 4
    Q0 = si(Q0) if Q0 is not None else si(V0) * A
    dx = L / N; dt = dx / a
    B = a / (g * A); R = f * dx / (2 * g * D * A * A)
    tc = si(t_close)
    t_end = si(t_end) if t_end is not None else max(4 * L / a * 3, tc + 4 * L / a)
    nt = int(math.ceil(t_end / dt))
    # steady state: H decreases linearly with friction
    hf_total = f * L / D * (Q0 / A) ** 2 / (2 * g)
    H = np.array([H0 - hf_total * i / N for i in range(N + 1)])
    Q = np.full(N + 1, Q0)
    Hv0 = H[-1]  # head at valve at steady state; valve: Q = Cv τ √H
    CvTau0 = Q0 / math.sqrt(max(Hv0, 1e-12))

    def tau(tt):
        if tau_table:
            ts, ys = zip(*tau_table)
            return float(np.interp(tt, ts, ys))
        if tc <= 0:
            return 0.0
        return max(0.0, 1 - tt / tc) ** m
    Hmax, Hmin = H.copy(), H.copy()
    hist = {"t": [0.0], "H_valve": [H[-1]], "Q_valve": [Q[-1]], "H_mid": [H[N // 2]]}
    for k in range(1, nt + 1):
        tt = k * dt
        Hn, Qn = H.copy(), Q.copy()
        for i in range(1, N):
            Cp = H[i - 1] + B * Q[i - 1] - R * Q[i - 1] * abs(Q[i - 1])
            Cm = H[i + 1] - B * Q[i + 1] + R * Q[i + 1] * abs(Q[i + 1])
            Hn[i] = 0.5 * (Cp + Cm)
            Qn[i] = (Cp - Hn[i]) / B
        # upstream reservoir
        Cm = H[1] - B * Q[1] + R * Q[1] * abs(Q[1])
        Hn[0] = H0
        Qn[0] = (H0 - Cm) / B
        # downstream valve
        Cp = H[N - 1] + B * Q[N - 1] - R * Q[N - 1] * abs(Q[N - 1])
        Cv = CvTau0 * tau(tt)
        if Cv == 0:
            Qn[N] = 0.0
            Hn[N] = Cp
        else:
            # Q = Cv sqrt(H), H = Cp − B Q  -> B Q² ... solve quadratic
            cvb = Cv * Cv * B
            Qn[N] = 0.5 * (-cvb + math.sqrt(cvb * cvb + 4 * Cv * Cv * max(Cp, 0)))
            Hn[N] = Cp - B * Qn[N]
        H, Q = Hn, Qn
        Hmax = np.maximum(Hmax, H); Hmin = np.minimum(Hmin, H)
        hist["t"].append(tt); hist["H_valve"].append(H[-1]); hist["Q_valve"].append(Q[-1])
        hist["H_mid"].append(H[N // 2])
    V0v = Q0 / A
    dHj = a * V0v / g
    rep = Report(problem="Water hammer — Method of Characteristics")
    rep.assumptions = ["1-D elastic pipe", "constant wave speed", "quasi-steady friction", "no column separation"]
    rep.step("Grid", "Δt = Δx/a (Courant = 1)", f"N = {N}, Δx = {fmt(dx)} m", f"Δt = {fmt(dt)} s")
    rep.step("Characteristic period", "T = 4L/a; 2L/a", "", f"2L/a = {fmt(2 * L / a)} s")
    rep.step("Joukowsky bound", "ΔH = a ΔV / g", f"a = {fmt(a)}, V0 = {fmt(V0v)}", f"ΔH_J = {fmt(dHj)} m")
    rep.step("MOC maximum head at valve", "C⁺/C⁻ compatibility equations", "", f"H_max = {fmt(Hmax[-1])} m")
    closure_type = "rapid (t_c ≤ 2L/a)" if tc <= 2 * L / a else "slow (t_c > 2L/a)"
    rep.step("Closure classification", "t_c vs 2L/a", "", closure_type)
    if H_vapor is not None and Hmin.min() < si(H_vapor):
        rep.warnings.append("Head falls below vapour head: column separation possible (not modelled).")
    rep.results = {"Hmax_valve": float(Hmax[-1]), "Hmin_valve": float(Hmin[-1]), "dH_joukowsky": dHj}
    rep.drawing = {"type": "water_hammer", "t": hist["t"], "H": hist["H_valve"],
                   "envelope_max": Hmax.tolist(), "envelope_min": Hmin.tolist()}
    return Result(Hmax=Hmax, Hmin=Hmin, history=hist, dH_joukowsky=dHj, Hmax_valve=float(Hmax[-1]),
                  dt=dt, closure=closure_type, report=rep)


def surge_tank(L, A_pipe, A_tank, Q0, f, D, t_end=600.0, dt=0.05, g=9.81, z0=None):
    """Simple surge tank (rigid column) after instantaneous load rejection.
    dV/dt = (g/L)(−z − c V|V|),  dz/dt = (A_p/A_s) V  (z = tank level rel. reservoir)."""
    L, Ap, As, Q0, D = map(si, (L, A_pipe, A_tank, Q0, D))
    V = Q0 / Ap
    c = f * L / (2 * g * D)
    z = -c * V * V if z0 is None else si(z0)
    zs, ts = [z], [0.0]
    for k in range(int(t_end / dt)):
        def rhs(V, z):
            return (g / L) * (-z - c * V * abs(V)), (Ap / As) * V
        a1, b1 = rhs(V, z); a2, b2 = rhs(V + dt / 2 * a1, z + dt / 2 * b1)
        a3, b3 = rhs(V + dt / 2 * a2, z + dt / 2 * b2); a4, b4 = rhs(V + dt * a3, z + dt * b3)
        V += dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4); z += dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
        zs.append(z); ts.append((k + 1) * dt)
    zmax_frictionless = Q0 / Ap * math.sqrt(L * Ap / (g * As))
    period = 2 * math.pi * math.sqrt(L * As / (g * Ap))
    rep = Report(problem="Surge tank oscillation (rigid column)")
    rep.step("Frictionless amplitude", "Z = V0 √(L A_p /(g A_s))", "", f"Z = {fmt(zmax_frictionless)} m")
    rep.step("Period", "T = 2π √(L A_s /(g A_p))", "", f"T = {fmt(period)} s")
    rep.step("Max upsurge (with friction, RK4)", "", "", f"z_max = {fmt(max(zs))} m")
    rep.results = {"z_max": max(zs), "Z_frictionless": zmax_frictionless, "period": period}
    return Result(z_max=max(zs), z=zs, t=ts, Z0=zmax_frictionless, period=period, report=rep)
