"""TKE — Tank filling / draining engine (Chapter 5 & 8 extension).

Quasi-steady draining of a tank of any plan area A(h) through an outlet of area a:
    V_out = sqrt( 2 (P_gage/ρ + g h) / (α + ΣK + fL/D) )      (energy eq. with losses)
    A(h) dh/dt = Q_in − Cd a V_out
Integrated with an adaptive RK45 + event detection.  Gives drain time between two
levels, level after a given time, or equilibrium level with a constant inflow.
"""
from __future__ import annotations
import math
from scipy import integrate, optimize

from ..core.units import si
from ..core.report import Report, Result, fmt


def _vout(h, Pg, rho, g, Kt):
    arg = 2 * (Pg / rho + g * h) / Kt
    return math.sqrt(arg) if arg > 0 else 0.0


def drain(D_tank, d_out, h0, h_end=0.0, t_end=None, P_gage=0.0, rho=1000.0, g=9.81, alpha=1.0, K=0.0,
          fLD=0.0, Cd=1.0, Q_in=0.0, A_tank=None):
    A = si(A_tank) if A_tank is not None else math.pi * si(D_tank) ** 2 / 4
    a = math.pi * si(d_out) ** 2 / 4
    h0, h_end, Pg, rho, Qin = si(h0), si(h_end), si(P_gage), si(rho), si(Q_in)
    Kt = alpha + K + fLD
    rhs = lambda t, y: [(Qin - Cd * a * _vout(y[0], Pg, rho, g, Kt)) / A]
    ev = lambda t, y: y[0] - h_end - 1e-12
    ev.terminal, ev.direction = True, -1
    T = si(t_end) if t_end is not None else 1e9
    sol = integrate.solve_ivp(rhs, (0, T), [h0], events=None if t_end is not None else ev, rtol=1e-10,
                              atol=1e-12, max_step=max(T / 2000, 1e-3) if t_end is not None else math.inf)
    rep = Report(problem="Tank draining (quasi-steady energy equation + RK45)")
    V0 = _vout(h0, Pg, rho, g, Kt)
    rep.step("Initial outlet velocity", "V = √(2(P_g/ρ + g h)/(α + ΣK + fL/D))", f"h = {fmt(h0)} m",
             f"V0 = {fmt(V0)} m/s")
    out = Result(V0=V0, Q0=Cd * a * V0, report=rep)
    if t_end is not None:
        out["h"] = float(sol.y[0, -1])
        rep.step("Level after t", "A dh/dt = Q_in − C_d a V(h)", f"t = {fmt(T)} s", f"h = {fmt(out['h'])} m")
    else:
        out["t"] = float(sol.t_events[0][0]) if len(sol.t_events[0]) else float("inf")
        rep.step("Drain time", "∫ A dh /(C_d a V(h) − Q_in)", f"{fmt(h0)} → {fmt(h_end)} m", f"t = {fmt(out['t'])} s")
    if Qin > 0:
        heq = optimize.brentq(lambda h: Cd * a * _vout(h, Pg, rho, g, Kt) - Qin, 0, 1e6)
        out["h_eq"] = heq
    rep.results = {k: v for k, v in out.items() if isinstance(v, float)}
    return out
