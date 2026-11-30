"""CFE — Compressible Flow Engine (Chapter 12).

Ideal gas, constant k.  Every relation is invertible:
isentropic (T/T0, P/P0, ρ/ρ0, A/A*, sub/supersonic inverse), normal shock,
oblique shock (θ–β–Ma, weak/strong), Prandtl–Meyer expansion, Rayleigh flow,
Fanno flow, converging and converging–diverging nozzles with back pressure
(choking, normal-shock location).
"""
from __future__ import annotations
import math
from scipy import optimize

from ..core.units import si
from ..core.report import Report, Result, fmt


# ----------------------------------------------------------- isentropic
def T_T0(M, k=1.4): return 1.0 / (1 + (k - 1) / 2 * M * M)
def P_P0(M, k=1.4): return T_T0(M, k) ** (k / (k - 1))
def rho_rho0(M, k=1.4): return T_T0(M, k) ** (1 / (k - 1))


def A_Astar(M, k=1.4):
    return (1 / M) * ((2 / (k + 1)) * (1 + (k - 1) / 2 * M * M)) ** ((k + 1) / (2 * (k - 1)))


def M_from_A(AoAs, k=1.4, supersonic=False):
    if AoAs < 1 - 1e-12:
        raise ValueError("A/A* < 1 impossible")
    if abs(AoAs - 1) < 1e-12:
        return 1.0
    f = lambda M: A_Astar(M, k) - AoAs
    return optimize.brentq(f, 1.0, 100.0) if supersonic else optimize.brentq(f, 1e-8, 1.0)


def M_from_P(PoP0, k=1.4):
    return math.sqrt(2 / (k - 1) * (PoP0 ** (-(k - 1) / k) - 1))


def M_from_T(ToT0, k=1.4):
    return math.sqrt(2 / (k - 1) * (1 / ToT0 - 1))


def isentropic(M=None, k=1.4, AoAs=None, PoP0=None, ToT0=None, supersonic=False):
    if M is None:
        if AoAs is not None:
            M = M_from_A(AoAs, k, supersonic)
        elif PoP0 is not None:
            M = M_from_P(PoP0, k)
        else:
            M = M_from_T(ToT0, k)
    rep = Report(problem="Isentropic flow")
    r = dict(M=M, T_T0=T_T0(M, k), P_P0=P_P0(M, k), rho_rho0=rho_rho0(M, k), A_Astar=A_Astar(M, k))
    rep.step("Isentropic ratios", "T/T0 = [1+(k−1)Ma²/2]⁻¹, P/P0 = (T/T0)^{k/(k−1)}, …", f"Ma = {fmt(M)}",
             ", ".join(f"{k_} = {fmt(v)}" for k_, v in r.items()))
    rep.results = r
    return Result(r, report=rep)


def critical_ratios(k=1.4):
    return {"T*/T0": 2 / (k + 1), "P*/P0": (2 / (k + 1)) ** (k / (k - 1)),
            "rho*/rho0": (2 / (k + 1)) ** (1 / (k - 1))}


def mass_flow(A, P0, T0, M, R=287.0, k=1.4):
    A, P0, T0 = si(A), si(P0), si(T0)
    return A * P0 * M * math.sqrt(k / (R * T0)) * (1 + (k - 1) / 2 * M * M) ** (-(k + 1) / (2 * (k - 1)))


# ----------------------------------------------------------- normal shock
def normal_shock(M1, k=1.4):
    M2 = math.sqrt((M1 ** 2 + 2 / (k - 1)) / (2 * k / (k - 1) * M1 ** 2 - 1))
    P2P1 = (1 + k * M1 ** 2) / (1 + k * M2 ** 2)
    T2T1 = (1 + M1 ** 2 * (k - 1) / 2) / (1 + M2 ** 2 * (k - 1) / 2)
    r2r1 = P2P1 / T2T1
    P02P01 = (M1 / M2) * ((1 + M2 ** 2 * (k - 1) / 2) / (1 + M1 ** 2 * (k - 1) / 2)) ** ((k + 1) / (2 * (k - 1)))
    ds_R = -math.log(P02P01)
    rep = Report(problem="Normal shock")
    rep.step("Downstream Mach", "Ma2² = (Ma1² + 2/(k−1)) / (2k Ma1²/(k−1) − 1)", "", f"Ma2 = {fmt(M2)}")
    rep.step("Ratios", "P2/P1, T2/T1, ρ2/ρ1, P02/P01", "",
             f"{fmt(P2P1)}, {fmt(T2T1)}, {fmt(r2r1)}, {fmt(P02P01)}")
    rep.check("entropy increase (Ma1 > 1)", ds_R >= -1e-12)
    rep.results = dict(M2=M2, P2_P1=P2P1, T2_T1=T2T1, rho2_rho1=r2r1, P02_P01=P02P01)
    return Result(M2=M2, P2_P1=P2P1, T2_T1=T2T1, rho2_rho1=r2r1, P02_P01=P02P01, ds_R=ds_R, report=rep)


# ----------------------------------------------------------- oblique shock
def theta_from_beta(M1, beta, k=1.4):
    return math.atan(2 / math.tan(beta) * (M1 ** 2 * math.sin(beta) ** 2 - 1) /
                     (M1 ** 2 * (k + math.cos(2 * beta)) + 2))


def oblique_shock(M1, theta, k=1.4, strong=False):
    th = si(theta)
    mu = math.asin(1 / M1)
    bs = optimize.minimize_scalar(lambda b: -theta_from_beta(M1, b, k), bounds=(mu, math.pi / 2),
                                  method="bounded", options={"xatol": 1e-12})
    bmax = bs.x
    thmax = theta_from_beta(M1, bmax, k)
    if th > thmax:
        raise ValueError(f"Detached shock: θ > θmax = {math.degrees(thmax):.2f}°")
    f = lambda b: theta_from_beta(M1, b, k) - th
    beta = optimize.brentq(f, bmax, math.pi / 2 - 1e-12) if strong else optimize.brentq(f, mu + 1e-12, bmax)
    M1n = M1 * math.sin(beta)
    ns = normal_shock(M1n, k)
    M2 = ns.M2 / math.sin(beta - th)
    rep = Report(problem="Oblique shock")
    rep.step("θ–β–Ma relation", "tanθ = 2cotβ (Ma1²sin²β − 1)/(Ma1²(k+cos2β)+2)", "",
             f"β = {fmt(math.degrees(beta))}° ({'strong' if strong else 'weak'})")
    rep.step("Normal components", "Ma1,n = Ma1 sinβ; Ma2 = Ma2,n / sin(β−θ)", "",
             f"Ma1n = {fmt(M1n)}, Ma2 = {fmt(M2)}")
    rep.results = dict(beta=math.degrees(beta), M2=M2, P2_P1=ns.P2_P1, theta_max=math.degrees(thmax))
    return Result(beta=math.degrees(beta), M1n=M1n, M2n=ns.M2, M2=M2, P2_P1=ns.P2_P1, T2_T1=ns.T2_T1,
                  rho2_rho1=ns.rho2_rho1, P02_P01=ns.P02_P01, theta_max=math.degrees(thmax), report=rep)


# ----------------------------------------------------------- Prandtl–Meyer
def nu_PM(M, k=1.4):
    a = math.sqrt((k + 1) / (k - 1))
    return a * math.atan(math.sqrt((k - 1) / (k + 1) * (M * M - 1))) - math.atan(math.sqrt(M * M - 1))


def M_from_nu(nu, k=1.4):
    return optimize.brentq(lambda M: nu_PM(M, k) - nu, 1.0, 50.0)


def prandtl_meyer(M1, theta, k=1.4, P1=None):
    th = si(theta)
    n1 = nu_PM(M1, k); n2 = n1 + th
    M2 = M_from_nu(n2, k)
    P2P1 = P_P0(M2, k) / P_P0(M1, k)
    rep = Report(problem="Prandtl–Meyer expansion")
    rep.step("Expansion", "ν(Ma2) = ν(Ma1) + θ", f"ν1 = {fmt(math.degrees(n1))}°",
             f"ν2 = {fmt(math.degrees(n2))}°, Ma2 = {fmt(M2)}")
    out = Result(M2=M2, nu1=math.degrees(n1), nu2=math.degrees(n2), P2_P1=P2P1,
                 mu1=math.degrees(math.asin(1 / M1)), mu2=math.degrees(math.asin(1 / M2)), report=rep)
    if P1 is not None:
        out["P2"] = si(P1) * P2P1
    rep.results = {k_: v for k_, v in out.items() if isinstance(v, float)}
    return out


# ----------------------------------------------------------- Rayleigh
def rayleigh(M, k=1.4):
    P = (1 + k) / (1 + k * M * M)
    T = (M * P) ** 2
    T0 = (k + 1) * M * M * (2 + (k - 1) * M * M) / (1 + k * M * M) ** 2
    P0 = P * ((2 + (k - 1) * M * M) / (k + 1)) ** (k / (k - 1))
    V = M * M * (1 + k) / (1 + k * M * M)
    return {"T0_T0s": T0, "P_Ps": P, "T_Ts": T, "P0_P0s": P0, "V_Vs": V, "rho_rhos": 1 / V}


def rayleigh_M_from_T0(T0r, k=1.4, supersonic=False):
    f = lambda M: rayleigh(M, k)["T0_T0s"] - T0r
    return optimize.brentq(f, 1.0, 50) if supersonic else optimize.brentq(f, 1e-6, 1.0)


def rayleigh_heating(M1, T1, P1, q=None, T02=None, cp=1005.0, k=1.4, R=287.0):
    """Heat addition to a constant-area duct (Rayleigh line)."""
    T1, P1 = si(T1), si(P1)
    T01 = T1 / T_T0(M1, k)
    T02 = si(T02) if T02 is not None else T01 + si(q) / cp
    r1 = rayleigh(M1, k)
    T0s = T01 / r1["T0_T0s"]
    if T02 > T0s * (1 + 1e-12):
        raise ValueError("Heat addition exceeds choking limit")
    M2 = rayleigh_M_from_T0(T02 / T0s, k, supersonic=M1 > 1)
    r2 = rayleigh(M2, k)
    T2 = T1 * r2["T_Ts"] / r1["T_Ts"]; P2 = P1 * r2["P_Ps"] / r1["P_Ps"]
    V1 = M1 * math.sqrt(k * R * T1); V2 = V1 * r2["V_Vs"] / r1["V_Vs"]
    P01 = P1 / P_P0(M1, k); P02 = P2 / P_P0(M2, k)
    rep = Report(problem="Rayleigh flow (heat addition)")
    rep.step("Stagnation temperature", "T02 = T01 + q/cp", "", f"T02 = {fmt(T02)} K")
    rep.step("Exit Mach", "T0/T0* (Ma2) = T02/T0*", "", f"Ma2 = {fmt(M2)}")
    rep.results = dict(M2=M2, T2=T2, P2=P2, V2=V2, T02=T02, P02=P02)
    return Result(M2=M2, T2=T2, P2=P2, V1=V1, V2=V2, T01=T01, T02=T02, P01=P01, P02=P02, report=rep)


# ----------------------------------------------------------- Fanno
def fanno(M, k=1.4):
    t = (k + 1) / (2 + (k - 1) * M * M)
    fLD = (1 - M * M) / (k * M * M) + (k + 1) / (2 * k) * math.log((k + 1) * M * M / (2 + (k - 1) * M * M))
    return {"fLs_D": fLD, "T_Ts": t, "P_Ps": math.sqrt(t) / M, "V_Vs": M * math.sqrt(t),
            "P0_P0s": (1 / M) * (1 / t) ** ((k + 1) / (2 * (k - 1))), "rho_rhos": 1 / (M * math.sqrt(t))}


def fanno_M_from_fLD(fLD, k=1.4, supersonic=False):
    f = lambda M: fanno(M, k)["fLs_D"] - fLD
    return optimize.brentq(f, 1.0, 50) if supersonic else optimize.brentq(f, 1e-6, 1.0)


def fanno_duct(M1, T1, P1, f, L, D, k=1.4, R=287.0):
    T1, P1, L, D = si(T1), si(P1), si(L), si(D)
    r1 = fanno(M1, k)
    Lstar = r1["fLs_D"] * D / f
    rep = Report(problem="Fanno flow (adiabatic, friction)")
    rep.step("Sonic length", "f L*/D = (1−Ma²)/(kMa²) + (k+1)/(2k) ln[...]", "", f"L* = {fmt(Lstar)} m")
    if L > Lstar:
        rep.warnings.append("Duct longer than L*: flow chokes; inlet conditions must change.")
        return Result(Lstar=Lstar, choked=True, report=rep)
    M2 = fanno_M_from_fLD(r1["fLs_D"] - f * L / D, k, supersonic=M1 > 1)
    r2 = fanno(M2, k)
    T2 = T1 * r2["T_Ts"] / r1["T_Ts"]; P2 = P1 * r2["P_Ps"] / r1["P_Ps"]
    V1 = M1 * math.sqrt(k * R * T1); V2 = V1 * r2["V_Vs"] / r1["V_Vs"]
    rep.step("Exit state", "fL*/D (Ma2) = fL*/D(Ma1) − fL/D", "", f"Ma2 = {fmt(M2)}, T2 = {fmt(T2)} K, P2 = {fmt(P2)} Pa")
    rep.results = dict(Lstar=Lstar, M2=M2, T2=T2, P2=P2, V2=V2)
    return Result(Lstar=Lstar, M2=M2, T2=T2, P2=P2, V1=V1, V2=V2, choked=False, report=rep)


# ----------------------------------------------------------- nozzles
def converging_nozzle(P0, T0, Pb, A_exit, R=287.0, k=1.4):
    P0, T0, Pb, Ae = si(P0), si(T0), si(Pb), si(A_exit)
    Pstar = P0 * critical_ratios(k)["P*/P0"]
    Pe = max(Pb, Pstar)
    Me = M_from_P(Pe / P0, k)
    m = mass_flow(Ae, P0, T0, Me, R, k)
    rep = Report(problem="Converging nozzle")
    rep.step("Exit pressure", "P_e = max(P_b, P*)", f"P* = {fmt(Pstar)} Pa", f"P_e = {fmt(Pe)} Pa, Ma_e = {fmt(Me)}")
    rep.step("Mass flow", "ṁ = A P0 Ma √(k/RT0) [1+(k−1)Ma²/2]^{−(k+1)/2(k−1)}", "", f"ṁ = {fmt(m)} kg/s")
    rep.results = {"Me": Me, "Pe": Pe, "mdot": m, "choked": Pb <= Pstar}
    return Result(Me=Me, Pe=Pe, mdot=m, choked=Pb <= Pstar, Te=T0 * T_T0(Me, k), report=rep)


def cd_nozzle(P0, T0, A_throat, A_exit, Pb, R=287.0, k=1.4):
    """Converging–diverging nozzle regimes; normal shock position (area) if inside."""
    P0, T0, At, Ae, Pb = map(si, (P0, T0, A_throat, A_exit, Pb))
    AeAt = Ae / At
    Me_sub = M_from_A(AeAt, k, False); Me_sup = M_from_A(AeAt, k, True)
    P_sub = P0 * P_P0(Me_sub, k); P_sup = P0 * P_P0(Me_sup, k)
    ns_e = normal_shock(Me_sup, k)
    P_shock_exit = P_sup * ns_e.P2_P1
    rep = Report(problem="Converging–diverging nozzle")
    rep.step("Critical back pressures", "P_e,sub, P_shock@exit, P_e,sup", "",
             f"{fmt(P_sub)}, {fmt(P_shock_exit)}, {fmt(P_sup)} Pa")
    mdot_choked = mass_flow(At, P0, T0, 1.0, R, k)
    if Pb >= P_sub:
        Me = M_from_P(Pb / P0, k)
        m = mass_flow(Ae, P0, T0, Me, R, k)
        regime, Ashock = "subsonic (not choked)" if Pb > P_sub else "choked, subsonic exit", None
        Pe = Pb
    elif Pb > P_shock_exit:
        def resid(As):
            M1 = M_from_A(As / At, k, True)
            sh = normal_shock(M1, k)
            P02 = P0 * sh.P02_P01
            Astar2 = At / sh.P02_P01
            Me = M_from_A(Ae / Astar2, k, False)
            return P02 * P_P0(Me, k) - Pb
        Ashock = optimize.brentq(resid, At * (1 + 1e-9), Ae)
        M1 = M_from_A(Ashock / At, k, True)
        sh = normal_shock(M1, k)
        Me = M_from_A(Ae * sh.P02_P01 / At, k, False)
        Pe = Pb; m = mdot_choked; regime = "normal shock in diverging section"
        rep.step("Shock location", "P02 P(Ma_e)/P0 = P_b with A*₂ = A_t P01/P02", "",
                 f"A_shock = {fmt(Ashock)} m², Ma1 = {fmt(M1)}")
    else:
        Me, Pe, m, Ashock = Me_sup, P_sup, mdot_choked, None
        regime = "supersonic exit (" + ("over" if Pb > P_sup else ("design" if Pb == P_sup else "under")) + "-expanded)"
    rep.step("Regime", "", "", regime)
    rep.results = {"Me": Me, "Pe": Pe, "mdot": m, "regime": regime}
    return Result(Me=Me, Pe=Pe, mdot=m, regime=regime, A_shock=Ashock, P_sub=P_sub, P_sup=P_sup,
                  P_shock_exit=P_shock_exit, report=rep)


# ----------------------------------------------------------- real-gas speed of sound
def speed_of_sound_eos(eos, T, P, params, k=None, cv=None):
    """Speed of sound for any explicit equation of state P(v, T) (specific volume v in m³/kg, SI units).
    eos: expression string in v, T and the names in `params` (e.g. "R*T/(v - b) - a/v**2").
    With cv: exact isentropic route (∂P/∂v)_s = (∂P/∂v)_T − T (∂P/∂T)_v² / cv  (Maxwell relation),
    which also gives k = cp/cv with cp − cv = −T (∂P/∂T)_v² / (∂P/∂v)_T.
    With k only: Eq. 12-10, c² = k (∂P/∂ρ)_T = −k v² (∂P/∂v)_T."""
    import sympy as sp
    v_, T_ = sp.symbols("v T", positive=True)
    loc = {"v": v_, "T": T_, **{n: sp.Float(float(si(x))) for n, x in params.items()}}
    Pe = sp.sympify(eos, locals=loc)
    T, P = float(si(T)), float(si(P))
    Pv = sp.lambdify(v_, sp.diff(Pe, v_).subs(T_, T)); PT = sp.lambdify(v_, sp.diff(Pe, T_).subs(T_, T))
    f = sp.lambdify(v_, Pe.subs(T_, T) - P)
    v0 = float(loc["R"]) * T / P if "R" in loc else 1.0
    v = optimize.brentq(f, v0 * 0.2, v0 * 5)
    dPv, dPT = float(Pv(v)), float(PT(v))
    rep = Report(problem="Speed of sound from an equation of state")
    rep.step("Specific volume", "P(v, T) = P", f"T = {fmt(T)} K, P = {fmt(P)} Pa", f"v = {fmt(v)} m³/kg")
    rep.step("Derivatives", "(∂P/∂v)_T, (∂P/∂T)_v", "", f"{fmt(dPv)} Pa·kg/m³, {fmt(dPT)} Pa/K")
    if cv is not None:
        cv = float(si(cv))
        dPvs = dPv - T * dPT ** 2 / cv
        k = (cv - T * dPT ** 2 / dPv) / cv
        rep.step("Isentropic slope", "(∂P/∂v)_s = (∂P/∂v)_T − T(∂P/∂T)_v²/cv", "", f"k = {fmt(k)}")
    else:
        dPvs = k * dPv
    c = math.sqrt(-v * v * dPvs)
    rep.step("Speed of sound", "c² = −v² (∂P/∂v)_s", "", f"c = {fmt(c)} m/s")
    rep.results = {"c": c, "v": v, "k": k}
    return Result(c=c, v=v, k=k, dPdv_T=dPv, dPdT_v=dPT, report=rep)
