"""TME — Turbomachinery Engine (Chapter 14, Module 05/12).

Pumps & turbines: curve fitting from manufacturer tables (idealised fits are
flagged as such), system curves, operating point, series/parallel
combinations, affinity laws, specific speed (dimensionless and US customary),
NPSH available / cavitation-limited flow, Euler turbomachine equation with
velocity triangles (centrifugal & axial), blade angles, turbine scaling with
Moody efficiency step-up.
"""
from __future__ import annotations
import math
import numpy as np
from scipy import optimize

from ..core.units import si
from ..core.report import Report, Result, fmt

G = 9.81
NSP_US_TO_RAD = 3.658e-4      # Çengel Fig. 14-72 (N_Sp = 3.658e-4 N_Sp,US)
NST_RAD_TO_US = 43.46         # Çengel Fig. 14-107


class Curve:
    """Polynomial fit H(Q) or eta(Q) from tabulated data (least squares)."""

    def __init__(self, Q, Y, deg=2, label="manufacturer data"):
        self.Q = np.array([si(q) for q in Q], float)
        self.Y = np.array([si(y) for y in Y], float)
        self.c = np.polyfit(self.Q, self.Y, deg)
        self.label = label
        resid = self.Y - np.polyval(self.c, self.Q)
        self.r2 = 1 - np.sum(resid ** 2) / max(np.sum((self.Y - self.Y.mean()) ** 2), 1e-30)

    def __call__(self, q):
        return float(np.polyval(self.c, q))


def system_curve(static_head, K=None, pipes=None, g=G):
    """H_sys(Q) = Δz + K Q².  `pipes`: list of dicts (L, D, f, sumK) to build K."""
    if K is None:
        K = 0.0
        for p in pipes or []:
            A = math.pi * si(p["D"]) ** 2 / 4
            K += (p.get("f", 0.0) * si(p["L"]) / si(p["D"]) + p.get("sumK", 0.0)) / (2 * g * A * A)
    Hs = si(static_head)
    return lambda q: Hs + K * q * q


def operating_point(pump, system, Qmax=None, eta=None, rho=998.0, g=G):
    Qmax = Qmax or 10.0
    f = lambda q: pump(q) - system(q)
    qs = np.linspace(0, Qmax, 2000)
    vals = [f(q) for q in qs]
    root = None
    for a, b, fa, fb in zip(qs[:-1], qs[1:], vals[:-1], vals[1:]):
        if fa * fb <= 0:
            root = optimize.brentq(f, a, b, xtol=1e-14)
            break
    if root is None:
        raise ValueError("No operating point in range")
    H = pump(root)
    rep = Report(problem="Pump–system operating point")
    rep.step("Match", "H_available(Q) = H_required(Q)", "Brent", f"Q = {fmt(root)} m³/s, H = {fmt(H)} m")
    out = Result(Q=root, H=H, report=rep)
    if eta is not None:
        e = eta(root) if callable(eta) else float(eta)
        bhp = si(rho) * g * root * H / e
        out["eta"], out["bhp"] = e, bhp
        rep.step("Brake power", "bhp = ρ g Q H / η", "", f"bhp = {fmt(bhp)} W")
    rep.results = {k: v for k, v in out.items() if isinstance(v, float)}
    return out


def series(*pumps):
    return lambda q: sum(p(q) for p in pumps)


def parallel(*pumps, Qmax=100.0):
    """Return H(Q) of pumps in parallel (numerical inversion; pumps with shut-off
    head below H are excluded, as a check valve would do)."""
    def Qtot(H):
        s = 0.0
        for p in pumps:
            if p(0) > H:
                hi = Qmax
                while p(hi) > H and hi < 1e12:
                    hi *= 2
                s += optimize.brentq(lambda q: p(q) - H, 0, hi)
        return s
    Hmax = max(p(0) for p in pumps)

    def H_of_Q(Q):
        if Q <= 0:
            return Hmax
        lo = -1.0
        while Qtot(lo) < Q:
            lo *= 2
        return optimize.brentq(lambda H: Qtot(H) - Q, lo, Hmax - 1e-12)
    return H_of_Q


def affinity(QA=None, HA=None, PA=None, nA=1.0, nB=1.0, DA=1.0, DB=1.0, rhoA=1.0, rhoB=1.0):
    r_n, r_D = si(nB) / si(nA), si(DB) / si(DA)
    out = Result(report=Report(problem="Affinity laws"))
    if QA is not None:
        out["QB"] = si(QA) * r_n * r_D ** 3
    if HA is not None:
        out["HB"] = si(HA) * r_n ** 2 * r_D ** 2
    if PA is not None:
        out["PB"] = si(PA) * (si(rhoB) / si(rhoA)) * r_n ** 3 * r_D ** 5
    out.report.step("Affinity", "Q∝nD³, H∝n²D², P∝ρn³D⁵", f"n ratio {fmt(r_n)}, D ratio {fmt(r_D)}",
                    ", ".join(f"{k} = {fmt(v)}" for k, v in out.items()))
    out.report.results = dict(out)
    return out


def specific_speed_pump(n, Q, H, g=G):
    """Returns dimensionless N_Sp (rad based) and US customary N_Sp,US."""
    w = si(n); Q = si(Q); H = si(H)
    nsp = w * math.sqrt(Q) / (g * H) ** 0.75
    rpm = w * 60 / (2 * math.pi); gpm = Q / (3.785411784e-3 / 60); ft = H / 0.3048
    us = rpm * math.sqrt(gpm) / ft ** 0.75
    kind = "centrifugal" if nsp < 1.5 else ("mixed" if nsp < 3.5 else "axial")
    rep = Report(problem="Pump specific speed")
    rep.step("N_Sp", "N_Sp = ω V̇^{1/2} / (gH)^{3/4}", "", f"N_Sp = {fmt(nsp)}, N_Sp,US = {fmt(us)} → {kind}")
    rep.results = {"NSp": nsp, "NSp_US": us}
    return Result(NSp=nsp, NSp_US=us, kind=kind, report=rep)


def specific_speed_turbine(n, bhp, H, rho=998.0, g=G):
    w = si(n); P = si(bhp); H = si(H)
    nst = w * math.sqrt(P / si(rho)) / (g * H) ** 1.25
    rep = Report(problem="Turbine specific speed")
    rep.step("N_St", "N_St = ω (bhp/ρ)^{1/2} / (gH)^{5/4}", "", f"N_St = {fmt(nst)}")
    rep.results = {"NSt": nst, "NSt_US": nst * NST_RAD_TO_US}
    return Result(NSt=nst, NSt_US=nst * NST_RAD_TO_US, report=rep)


def euler_centrifugal(n, Q, r1, b1, r2, b2, alpha1=0.0, alpha2=None, beta2=None, rho=1.2, g=G, eta=1.0):
    """Euler turbomachine equation with velocity triangles.

    Angles: alpha = absolute flow angle from radial; beta = blade angle measured
    from the tangential direction opposite to rotation (Çengel convention).
    """
    w = si(n); Q = si(Q); r1, b1, r2, b2 = map(si, (r1, b1, r2, b2))
    a1 = si(alpha1)
    V1n = Q / (2 * math.pi * r1 * b1); V2n = Q / (2 * math.pi * r2 * b2)
    V1t = V1n * math.tan(a1)
    if alpha2 is not None:
        V2t = V2n * math.tan(si(alpha2))
    else:
        V2t = w * r2 - V2n / math.tan(si(beta2))
    H = (w * r2 * V2t - w * r1 * V1t) / g / 1.0
    Tsh = si(rho) * Q * (r2 * V2t - r1 * V1t)
    bhp = w * Tsh / eta
    beta1 = math.degrees(math.atan2(V1n, w * r1 - V1t))
    beta2c = math.degrees(math.atan2(V2n, w * r2 - V2t))
    rep = Report(problem="Euler turbomachine equation")
    rep.step("Normal velocities", "V_n = V̇/(2π r b)", "", f"V1n = {fmt(V1n)}, V2n = {fmt(V2n)} m/s")
    rep.step("Tangential velocities", "V_t = V_n tan α", "", f"V1t = {fmt(V1t)}, V2t = {fmt(V2t)} m/s")
    rep.step("Net head", "H = (ω/g)(r2V2t − r1V1t)", "", f"H = {fmt(H)} m of fluid")
    rep.step("Shaft power", "bhp = ω ρ V̇ (r2V2t − r1V1t)", "", f"bhp = {fmt(bhp)} W")
    rep.step("Blade angles", "tan β = V_n/(ωr − V_t)", "", f"β1 = {fmt(beta1)}°, β2 = {fmt(beta2c)}°")
    rep.results = {"H": H, "bhp": bhp, "beta1": beta1, "beta2": beta2c}
    return Result(H=H, bhp=bhp, Tshaft=Tsh, V1n=V1n, V2n=V2n, V1t=V1t, V2t=V2t,
                  beta1=beta1, beta2=beta2c, report=rep)


def blade_design_centrifugal(n, Q, H, r1, b1, r2, b2, rho=998.0, g=G):
    """Design blade angles for a target head with no inlet swirl (V1t = 0)."""
    w = si(n); Q = si(Q); H = si(H); r1, b1, r2, b2 = map(si, (r1, b1, r2, b2))
    V1n = Q / (2 * math.pi * r1 * b1); V2n = Q / (2 * math.pi * r2 * b2)
    V2t = g * H / (w * r2)
    beta1 = math.degrees(math.atan(V1n / (w * r1)))
    beta2 = math.degrees(math.atan(V2n / (w * r2 - V2t)))
    bhp = si(rho) * g * Q * H
    rep = Report(problem="Centrifugal pump blade design")
    rep.step("Blade angles", "tan β1 = V1n/(ωr1); V2t = gH/(ωr2); tan β2 = V2n/(ωr2 − V2t)", "",
             f"β1 = {fmt(beta1)}°, β2 = {fmt(beta2)}°")
    rep.results = {"beta1": beta1, "beta2": beta2, "bhp": bhp}
    return Result(beta1=beta1, beta2=beta2, bhp=bhp, V2t=V2t, report=rep)


def propeller_pitch(V, n, r, alpha):
    """Blade pitch angle θ = α + arctan(V/(ωr))."""
    th = si(alpha) + math.atan(si(V) / (si(n) * si(r)))
    return math.degrees(th)


def npsh_available(P_inlet_abs, V_inlet, Pv, rho=998.0, g=G):
    rho = si(rho)
    return si(P_inlet_abs) / (rho * g) + si(V_inlet) ** 2 / (2 * g) - si(Pv) / (rho * g)


def turbine_scaling(DA, nA, QA, HA, bhpA, etaA, HB, nB=None, DB=None, rho=998.0, g=G):
    """Geometrically similar turbine at the same C_H, C_Q, C_P (BEP) + Moody step-up."""
    DA, nA, QA, HA, bhpA, HB = map(si, (DA, nA, QA, HA, bhpA, HB))
    if nB is None and DB is not None:          # same C_H at a given diameter → speed
        nB = nA * (DA / si(DB)) * math.sqrt(HB / HA)
    nB = si(nB) if nB is not None else nA
    if DB is None:
        DB = DA * (nA / nB) * math.sqrt(HB / HA)
    DB = si(DB)
    QB = QA * (nB / nA) * (DB / DA) ** 3
    bhpB = bhpA * (nB / nA) ** 3 * (DB / DA) ** 5
    etaB = 1 - (1 - etaA) * (DA / DB) ** 0.2
    rep = Report(problem="Turbine scaling (affinity + Moody)")
    rep.step("Diameter from C_H", "D_B = D_A (n_A/n_B) √(H_B/H_A)", "", f"D_B = {fmt(DB)} m")
    rep.step("Flow & power", "Q ∝ nD³, bhp ∝ n³D⁵", "", f"Q_B = {fmt(QB)} m³/s, bhp_B = {fmt(bhpB)} W")
    rep.step("Moody efficiency step-up", "η_B = 1 − (1 − η_A)(D_A/D_B)^{1/5}", "", f"η_B = {fmt(etaB)}")
    rep.results = {"DB": DB, "QB": QB, "bhpB": bhpB, "etaB": etaB}
    return Result(DB=DB, nB=nB, QB=QB, bhpB=bhpB, etaB=etaB, report=rep)


def pipe_system(dz, D, L, eps=0.0, sumK=0.0, nu=1.004e-6, alpha_exit=0.0, g=G):
    """Required head H(Q) = Δz + (f L/D + ΣK + α_exit) V²/2g with Darcy f from Colebrook / 64/Re."""
    from .equation_engine import _fD
    dz, D, L, eps, nu = si(dz), si(D), si(L), si(eps), si(nu)
    A = math.pi * D * D / 4

    def H(q):
        if q <= 0:
            return dz
        V = q / A
        f = _fD(V * D / nu, eps / D)
        return dz + (f * L / D + sumK + alpha_exit) * V * V / (2 * g)
    return H


def pelton(r, Vj, Dj, beta, eta=1.0, n=None, rho=998.0):
    """Pelton wheel: Q = Vj·A_jet; optimum ωr = Vj/2; bhp = η ρ Q ωr (Vj − ωr)(1 − cos β)."""
    r, Vj, Dj, b, rho = si(r), si(Vj), si(Dj), si(beta), si(rho)
    Q = Vj * math.pi * Dj * Dj / 4
    w = si(n) if n is not None else Vj / (2 * r)
    bhp = eta * rho * Q * w * r * (Vj - w * r) * (1 - math.cos(b))
    rep = Report(problem="Pelton wheel")
    rep.step("Flow", "Q = V_j π D_j²/4", "", f"Q = {fmt(Q)} m³/s")
    rep.step("Optimum speed", "ω r = V_j/2", "", f"n = {fmt(w * 60 / (2 * math.pi))} rpm")
    rep.step("Shaft power", "bhp = η ρ Q ωr (V_j − ωr)(1 − cos β)", "", f"bhp = {fmt(bhp)} W")
    rep.results = {"Q": Q, "n_rpm": w * 60 / (2 * math.pi), "bhp": bhp}
    return Result(Q=Q, n_rpm=w * 60 / (2 * math.pi), bhp=bhp, report=rep)


def francis(n, Q, r1, b1, r2, b2, alpha2=None, alpha1=None, beta2=None, beta1=None, rho=998.0, g=G):
    """Francis runner (2 = inlet, 1 = outlet), Çengel convention: α from radial, β blade angle from
    the tangential direction. Give either the flow angles (α2, α1) or the blade angles (β2, β1)."""
    w = si(n); Q = si(Q); r1, b1, r2, b2 = map(si, (r1, b1, r2, b2))
    V2n = Q / (2 * math.pi * r2 * b2); V1n = Q / (2 * math.pi * r1 * b1)
    V2t = V2n * math.tan(si(alpha2)) if alpha2 is not None else w * r2 - V2n / math.tan(si(beta2))
    V1t = V1n * math.tan(si(alpha1)) if alpha1 is not None else w * r1 - V1n / math.tan(si(beta1))
    a2 = math.degrees(math.atan2(V2t, V2n)); a1 = math.degrees(math.atan2(V1t, V1n))
    B2 = math.degrees(math.atan2(V2n, w * r2 - V2t)); B1 = math.degrees(math.atan2(V1n, w * r1 - V1t))
    bhp = si(rho) * Q * w * (r2 * V2t - r1 * V1t)
    H = bhp / (si(rho) * g * Q)
    swirl = "none" if abs(V1t) < 1e-9 else ("forward" if V1t > 0 else "reverse")
    rep = Report(problem="Francis turbine runner (Euler)")
    rep.step("Normal velocities", "V_n = V̇/(2π r b)", "", f"V2n = {fmt(V2n)}, V1n = {fmt(V1n)} m/s")
    rep.step("Tangential velocities", "V_t = V_n tan α  or  ωr − V_n/tan β", "", f"V2t = {fmt(V2t)}, V1t = {fmt(V1t)} m/s")
    rep.step("Angles", "α = atan(V_t/V_n), β = atan(V_n/(ωr − V_t))", "",
             f"α2 = {fmt(a2)}°, α1 = {fmt(a1)}°, β2 = {fmt(B2)}°, β1 = {fmt(B1)}° ({swirl} swirl)")
    rep.step("Power & head", "bhp = ρ V̇ ω (r2V2t − r1V1t),  H = bhp/(ρ g V̇)", "", f"bhp = {fmt(bhp)} W, H = {fmt(H)} m")
    rep.results = {"bhp": bhp, "H": H, "alpha2": a2, "alpha1": a1, "beta2": B2, "beta1": B1}
    return Result(bhp=bhp, H=H, alpha2=a2, alpha1=a1, beta2=B2, beta1=B1, swirl=swirl, report=rep)


def npsh_line(dz_surface, D, L, eps=0.0, sumK=0.0, Patm=101325.0, Pv=3169.0, rho=998.0, nu=1.004e-6,
              alpha2=1.05, g=G):
    """Available NPSH of a suction line as a function of Q (Çengel Eq. 14-8 with the energy equation):
    NPSH(Q) = (Patm − Pv)/(ρg) + (z1 − z2) − [f L/D + ΣK + (α2 − 1)] V²/2g."""
    from .equation_engine import _fD
    dz, D, L, eps, Patm, Pv, rho, nu = map(si, (dz_surface, D, L, eps, Patm, Pv, rho, nu))
    A = math.pi * D * D / 4

    def npsh(q):
        V = q / A
        f = _fD(V * D / nu, eps / D) if q > 0 else 0.0
        return (Patm - Pv) / (rho * g) + dz - (f * L / D + sumK + alpha2 - 1) * V * V / (2 * g)
    return npsh


def cavitation_limit(npsh_avail, npsh_req, Qmax):
    """Largest flow rate without cavitation: NPSH_available(Q) = NPSH_required(Q)."""
    f = lambda q: npsh_avail(q) - npsh_req(q)
    qs = np.linspace(1e-9, si(Qmax), 4000)
    vals = [f(q) for q in qs]
    root = None
    for a, b, fa, fb in zip(qs[:-1], qs[1:], vals[:-1], vals[1:]):
        if fa * fb <= 0:
            root = optimize.brentq(f, a, b, xtol=1e-14)
            break
    if root is None:
        raise ValueError("NPSH curves do not intersect in range")
    rep = Report(problem="Cavitation-limited flow rate")
    rep.step("Intersection", "NPSH_available(Q) = NPSH_required(Q)", "Brent",
             f"Q = {fmt(root)} m³/s, NPSH = {fmt(npsh_req(root))} m")
    rep.results = {"Q": root, "NPSH": npsh_req(root)}
    return Result(Q=root, NPSH=npsh_req(root), report=rep)
