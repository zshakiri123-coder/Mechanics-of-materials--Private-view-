"""Chapter 8 review problems 8-80, 8-125E…8-138."""
import math
from scipy import integrate, optimize
from . import P, RFI, ART
from ..core.units import si, to
from ..core.props import water, ROUGHNESS
from ..engines.relations import run
from ..engines.tanks import drain
from .pr08 import sj, ref_pipe

g = 9.81
CI = ROUGHNESS["cast_iron"]
W70F = water("70 degF")
W20 = water(20)


def _p8_80(eng=True):
    Q, D = 18 / 1800, 0.05; V = Q / (math.pi * D * D / 4); K = 0.12 + 2 * 0.3
    if eng:
        hL = run("pipe", {"Q": Q, "D": D, "L": 20, "K": K, "eps": 0, "rho": 920, "mu": 0.045})["hL"]
    else:
        hL = ref_pipe(Q, D, 20, 920, 0.045, 0, K)["hL"]
    hp = 5 + hL + 1.05 * V * V / (2 * g)
    return {"W_kW": 920 * g * Q * hp / 0.82 / 1e3}


def _fountain(eps, eng=True):
    Q, L, dP = si("20 gal/min"), si("50 ft"), si("60 psi")
    K = 0.5 + 3 * 1.1 + 0.2 + 5 + 1.0          # entrance, miter bends, gate, angle valve, exit KE
    if eng:
        D = run("pipe", {"Q": Q, "L": L, "K": K, "eps": eps, "rho": W70F["rho"], "mu": W70F["mu"], "dP": dP},
                bounds={"D": (0.002, 0.2)})["D"]
    else:
        D = optimize.brentq(lambda D: ref_pipe(Q, D, L, W70F["rho"], W70F["mu"], eps, K)["dP"] - dP, 0.002, 0.2)
    return {"D_in": D / 0.0254}


def _hydro(D, eng=True):
    Q = 0.8
    hL = run("pipe", {"Q": Q, "D": D, "L": 200, "eps": CI, "rho": W20["rho"], "mu": W20["mu"]})["hL"] if eng else \
        ref_pipe(Q, D, 200, W20["rho"], W20["mu"], CI)["hL"]
    return 0.84 * W20["rho"] * g * Q * (70 - hL)


def _siphon(head_ft, D_in=0.35, L_ft=6, eng=True):
    D, L, z = D_in * 0.0254, L_ft * 0.3048, head_ft * 0.3048
    if eng:
        Q = run("pipe_reservoirs", {"z1": z, "z2": 0, "D": D, "L": L, "K": 2.8 + 1.0, "eps": 0,
                                    "rho": W70F["rho"], "mu": W70F["mu"]})["Q"]
    else:
        def r(V):
            return z - (sj(W70F["rho"] * V * D / W70F["mu"], 0) * L / D + 3.8) * V * V / (2 * g)
        Q = optimize.brentq(r, 1e-4, 50) * math.pi * D * D / 4
    return 0.00835 * 0.3048 ** 3 / Q


def _two_tanks(Cd, D1=0.30, D2=0.12, d=0.005, h1=0.50, h2=0.15):
    A1, A2, a = math.pi * D1 ** 2 / 4, math.pi * D2 ** 2 / 4, math.pi * d ** 2 / 4
    def rhs(t, y):
        dh = max(y[0] - y[1], 0.0)
        q = Cd * a * math.sqrt(2 * g * dh)
        return [-q / A1, q / A2]
    ev = lambda t, y: y[0] - y[1] - 1e-9
    ev.terminal = True
    s = integrate.solve_ivp(rhs, (0, 1e5), [h1, h2], events=ev, rtol=1e-10, atol=1e-13)
    return s.t_events[0][0]


def _visc_ode(nu, H=0.40, h=0.36, d=0.006, L=0.65, D=0.63):
    A = math.pi * D * D / 4
    rhs = lambda t, y: [-math.pi * d ** 4 * g * (y[0] + L) / (128 * nu * L) / A]
    ev = lambda t, y: y[0] - h
    ev.terminal = True
    return integrate.solve_ivp(rhs, (0, 1e6), [H], events=ev, rtol=1e-11, atol=1e-13).t_events[0][0]


def _drain_closed(Dt, d, h0, Kt):
    return (Dt / d) ** 2 * math.sqrt(Kt / (2 * g)) * 2 * math.sqrt(h0)


CASES = [
    P("8-80", "pump power to fill a fuel tanker", "UEE.pipe", lambda: _p8_80(True), ref=lambda: _p8_80(False),
      note="slightly rounded entrance 0.12, smooth 90° bends 0.3 each, α_exit = 1.05, η = 0.82"),
    P("8-125E", "minimum pipe diameter for a fountain (cast iron)", "UEE.pipe (inverse D)", lambda: _fountain(CI),
      {"D_in": 0.76}, tol=0.01, note="ΣK = 0.5 + 3(1.1) + 0.2 + 5 + exit 1.0"),
    P("8-126E", "same with plastic pipe", "UEE.pipe (inverse D)", lambda: _fountain(0.0), ref=lambda: _fountain(0.0, False), tol=0.005),
    P("8-127", "hydro plant electric power output", "UEE.pipe", lambda: {"W_MW": _hydro(0.35) / 1e6},
      ref=lambda: {"W_MW": _hydro(0.35, False) / 1e6}, tol=0.005),
    P("8-128", "tripled pipe diameter: % increase in power", "UEE.pipe",
      lambda: {"pct": 100 * (_hydro(1.05) / _hydro(0.35) - 1)}, ref=lambda: {"pct": 100 * (_hydro(1.05, False) / _hydro(0.35, False) - 1)},
      tol=0.01),
    P("8-129E", "siphon fill time of a glass: full and empty bottle", "UEE.pipe_reservoirs",
      lambda: {"t_full": _siphon(4), "t_empty": _siphon(3)}, {"t_full": 2.4, "t_empty": 2.8}, tol=0.03,
      note="exit kinetic energy (α = 1) added to ΣK = 2.8; book rounds to 2 digits"),
    P("8-130E", "fill time vs hose diameter (samples 0.2 and 2 in)", "UEE.pipe_reservoirs",
      lambda: {f"t_{D}": _siphon(4, D_in=D) for D in (0.2, 2.0)}, ref=lambda: {f"t_{D}": _siphon(4, D_in=D, eng=False) for D in (0.2, 2.0)},
      tol=0.01),
    P("8-132", "sudden expansion: K_L and downstream pressure", "UEE.user-equations",
      lambda: (lambda r: {"KL": r["KL"], "P2_kPa": r["P2"] / 1e3})(__import__("hydrohub.engines.equation_engine", fromlist=["solve"]).solve(
          ["KL = (1 - (D1/D2)**2)**2", "V2 = V1*(D1/D2)**2", "P2 = P1 + rho*(V1**2 - V2**2 - KL*V1**2)/2"],
          {"D1": 0.15, "D2": 0.20, "V1": 10, "P1": 120e3, "rho": W20["rho"]})),
      ref=lambda: (lambda KL: {"KL": KL, "P2_kPa": 120 + W20["rho"] * (100 - (10 * 0.5625) ** 2 - KL * 100) / 2e3})((1 - 0.5625) ** 2)),
    P("8-134", "pool drain time vs pipe diameter (samples 1 and 10 cm)", "TKE.drain",
      lambda: {f"t_h_{d}": drain(10, d / 100, 2, fLD=0.022 * 25 / (d / 100), alpha=1.0).t / 3600 for d in (1, 10)},
      ref=lambda: {f"t_h_{d}": _drain_closed(10, d / 100, 2, 1 + 0.022 * 25 / (d / 100)) / 3600 for d in (1, 10)}, tol=0.002,
      note="f = 0.022 as in Prob. 8-133"),
    P("8-135", "pool drain time: 8-133 (well-rounded) vs sharp entrance", "TKE.drain",
      lambda: {"t133_h": drain(10, 0.03, 2, fLD=0.022 * 25 / 0.03, alpha=1.0).t / 3600,
               "t135_h": drain(10, 0.03, 2, K=0.5, fLD=0.022 * 25 / 0.03, alpha=1.0).t / 3600},
      {"t133_h": 86.7}, ref=lambda: {"t135_h": _drain_closed(10, 0.03, 2, 1.5 + 0.022 * 25 / 0.03) / 3600}, tol=0.003,
      note="8-133 printed answer (86.7 h) reproduced; sharp entrance adds K = 0.5"),
    P("8-136", "orifice discharge coefficient from two-tank equalisation time", "ODE (RK45) + Brent",
      lambda: {"Cd": optimize.brentq(lambda Cd: _two_tanks(Cd) - 170, 0.3, 1.2)},
      ref=lambda: (lambda A1, A2, a: {"Cd": 2 * math.sqrt(0.35) / (170 * a * math.sqrt(2 * g) * (1 / A1 + 1 / A2))})(
          math.pi * 0.09 / 4, math.pi * 0.0144 / 4, math.pi * 0.005 ** 2 / 4), tol=0.002),
    P("8-138", "oil viscosity from laminar tank-tube draining", "ODE (RK45) + Brent",
      lambda: {"nu": optimize.brentq(lambda nu: _visc_ode(nu) - 2842, 1e-6, 1e-2)},
      ref=lambda: {"nu": math.pi * 0.006 ** 4 * g * 2842 / (128 * 0.65 * math.pi * 0.63 ** 2 / 4 * math.log(1.05 / 1.01))},
      tol=0.002, note="vertical discharge tube (Fig. P8-137): driving head h + L, Hagen–Poiseuille"),
    RFI("8-77E", "parametric on 8-76E", "depends on Prob. 8-76E (elevation truncated)"),
    RFI("8-121", "parametric on 8-120", "depends on Prob. 8-120 (data split across columns)"),
    RFI("8-131E", "truncated", "statement truncated in the PDF text"),
    *[ART(i, "inventory artefact", "chapter body text captured as a problem number (no problem statement)") for i in ("8-1", "8-7")],
]
