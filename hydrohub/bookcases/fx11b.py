"""Chapter 10-11 items that need chart/table readings or were split across PDF columns.  Chart values come
from curves digitized from the rendered book pages (engines.external_flow.FIGS); the reference column repeats
each calculation by hand with independent interpolation."""
import math
from scipy import optimize
from . import P, RFI
from ..core.props import air, water
from ..core.units import si
from ..engines import external_flow as ef
from ..engines.equation_engine import solve

g = 9.81


def _lin(pts, x):
    for (x0, y0), (x1, y1) in zip(pts[:-1], pts[1:]):
        if x0 <= x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    raise ValueError(x)


def _inv(pts, y):
    return _lin([(b, a) for a, b in pts], y)


# ------------------------------------------------------------------ 10-61 line source from u_r
def _p10_61(eng=True):
    import sympy as sp
    r, th, q = sp.symbols("r theta q", positive=True)          # q = V̇/L
    ur = q / (2 * sp.pi * r)
    if eng:
        phi = sp.integrate(ur, r)                               # ∂φ/∂r = u_r
        psi = sp.integrate(r * ur, th)                          # (1/r)∂ψ/∂θ = u_r
        chk = sp.simplify(sp.diff(phi, th) / r) == 0 and sp.simplify(-sp.diff(psi, r)) == 0   # u_θ = 0
        f = sp.lambdify((r, th, q), [phi, psi])
    else:
        f = lambda r_, t_, q_: [q_ / (2 * math.pi) * math.log(r_), q_ / (2 * math.pi) * t_]
        chk = True
    a, b = f(2.0, 0.7, 3.0)
    return {"phi(2,0.7)": float(a), "psi(2,0.7)": float(b), "u_theta_zero": bool(chk)}


# ------------------------------------------------------------------ 10-87 apparent thickness of a plate
def _p10_87(eng=True):
    nu, x, h = air(20)["nu"], 0.25, 0.75
    ds = ef.boundary_layer(x, 5.0, nu).delta_star if eng else 1.72 * x / math.sqrt(5.0 * x / nu)
    return {"h_app_cm": h + 2 * ds * 100}


# ------------------------------------------------------------------ chapter 11
def _p11_29(eng=True):
    CD, A, rho, V = 1.3, 0.3 * 0.9, 1.25, 50 / 3.6       # Table 11-1: rectangular rod, sharp corners, L/D = 0.9/0.3 = 3
    FD = ef.drag_lift(V, A, rho=rho, CD=CD).FD if eng else CD * A * rho * V * V / 2
    E = FD * 60000e3 / 0.28                              # fuel energy per year, J
    m = E / 42000e3
    L_ = m / 0.75
    return {"FD": FD, "fuel_L": L_, "cost_usd": 0.50 * L_}


def _p11_33(eng=True):
    W, arm_W, arm_F, A, rho, CD = 5000 * g, 1.0, 0.75 + 1.0, 8 * 2, 1.1, 2.2   # Table 11-1 square rod: C_D = 2.2
    FD = W * arm_W / arm_F                               # tipping: F_D·(0.75 + 1) = W·(2/2) about the lee wheels
    if eng:
        V = solve(["FD = CD*A*rho*V**2/2"], {"FD": FD, "CD": CD, "A": A, "rho": rho})["V"]
    else:
        V = math.sqrt(2 * FD / (CD * A * rho))
    return {"V_kmh": V * 3.6}


def _isa(z):
    T = 288.15 - 0.0065 * z
    return 101325 * (T / 288.15) ** 5.2559 / (287.0 * T)


def _p11_89(eng=True):
    W, A, V, P = 1800 * g, 42.0, 280 / 3.6, 190e3
    rho = _isa(4000)
    if eng:
        s = solve(["W = CL*A*rho*V**2/2", "P/V = CD*A*rho*V**2/2"], {"W": W, "A": A, "rho": rho, "V": V, "P": P})
        return {"CL": s["CL"], "CD": s["CD"]}
    q = rho * V * V / 2 * A
    return {"CL": W / q, "CD": P / V / q}


def _p11_90(eng=True):
    if eng:
        return {"alpha_deg": ef.fig_inverse("11-43:LD", 80.0), "LD_at_0": ef.fig_value("11-43:LD", 0.0)}
    pts = ef.FIGS["11-43:LD"]
    return {"alpha_deg": _inv(pts, 80.0), "LD_at_0": _lin(pts, 0.0)}


def _p11_91(eng=True):
    W, A, rho = 15000.0, 46.0, 1.225
    CL5 = ef.fig_value("11-45:CL", 5.0) if eng else _lin(ef.FIGS["11-45:CL"], 5.0)
    if eng:
        V1, V2 = ef.lift_required_speed(W, A, CL5, rho), ef.lift_required_speed(W, A, 1.52, rho)
    else:
        V1, V2 = math.sqrt(2 * W / (rho * CL5 * A)), math.sqrt(2 * W / (rho * 1.52 * A))
    return {"V_takeoff_kmh": V1 * 3.6, "V_stall_kmh": V2 * 3.6}


def _spin(D, V, rpm, eng=True):
    x = rpm * 2 * math.pi / 60 * D / (2 * V)
    if eng:
        return x, ef.fig_value("11-53:CD", x), ef.fig_value("11-53:CL", x)
    return x, _lin(ef.FIGS["11-53:CD"], x), _lin(ef.FIGS["11-53:CL"], x)


def _p11_93E(eng=True):
    w = water("60 degF"); D, V = si("2.4 in"), si("4 ft/s")
    x, CD, CL = _spin(D, V, 500, eng)
    A = math.pi * D * D / 4; q = w["rho"] * V * V / 2
    return {"spin_ratio": x, "FL_lbf": CL * A * q / 4.448222, "FD_lbf": CD * A * q / 4.448222,
            "Re": V * D / w["nu"]}


def _p11_97(eng=True):
    a = air(25); D, V = 1.0, 35 / 3.6
    Re = V * D / a["nu"]
    CD = ef.fig_value("11-34:sphere", math.log10(Re)) if eng else _lin(ef.FIGS["11-34:sphere"], math.log10(Re))
    FD = ef.drag_lift(V, math.pi * D * D / 4, rho=a["rho"], CD=CD).FD if eng else CD * math.pi / 4 * a["rho"] * V * V / 2
    return {"FD": FD}


def _p11_101E(eng=True):
    lbf = 4.448222; W = 150000 * lbf; A = si("1800 ft2")
    rho0, rho = si("0.075 lbm/ft3"), si("0.0208 lbm/ft3"); V = si("550 mi/h")
    out = {}
    for lab, CLm in (("noflap", 1.52), ("flap", 3.48)):
        out[f"Vsafe_mph_{lab}"] = 1.2 * (ef.lift_required_speed(W, A, CLm, rho0) if eng else
                                         math.sqrt(2 * W / (rho0 * CLm * A))) / si("1 mi/h")
    CL = 2 * W / (rho * V * V * A)
    if eng:
        alpha, CD = ef.fig_inverse("11-45:CL", CL), ef.fig_value("11-45:polar", CL)
        P = ef.drag_lift(V, A, rho=rho, CD=CD).FD * V
    else:
        alpha, CD = _inv(ef.FIGS["11-45:CL"], CL), _lin(ef.FIGS["11-45:polar"], CL)
        P = CD * A * rho * V ** 3 / 2
    out.update({"CL_cruise": CL, "alpha_deg": alpha, "CD": CD, "P_hp": P / 745.7})
    return out


def _p11_102(eng=True):
    a = air(25); D, V = 0.08, 10.0
    x, CD, _ = _spin(D, V, 3500, eng)
    CD0 = ef.fig_value("11-53:CD", 0.0) if eng else _lin(ef.FIGS["11-53:CD"], 0.0)
    return {"spin_ratio": x, "CD_spin": CD, "increase_pct": 100 * (CD / CD0 - 1), "Re": V * D / a["nu"]}


def _p11_104(eng=True):
    m, A, rho, cr, fb = 17000.0, 9.2, 1.25, 0.05, 350.0
    F = lambda V, CD: CD * A * rho * V * V / 2 + cr * m * g + fb
    V1 = 110 / 3.6
    Pw = F(V1, 0.96) * V1
    if eng:
        V2 = optimize.brentq(lambda V: F(V, 0.76) * V - Pw, V1, 3 * V1)
    else:
        lo, hi = V1, 3 * V1
        for _ in range(200):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if F(mid, 0.76) * mid < Pw else (lo, mid)
        V2 = (lo + hi) / 2
    return {"V_kmh": V2 * 3.6}


def _p11_105(eng=True):
    D, rs, rf, V = 0.003, 2500.0, 875.0, 0.12
    if eng:
        mu = solve(["3*pi*mu*V*D = (rs - rf)*g*pi*D**3/6"], {"V": V, "D": D, "rs": rs, "rf": rf, "g": g})["mu"]
    else:
        mu = (rs - rf) * g * D * D / (18 * V)
    return {"mu": mu, "Re": rf * V * D / mu}


CHART = "chart value digitized from the rendered page"

CASES = [
    P("10-61", "line source: φ and ψ starting from u_r", "FFE (symbolic integration)", _p10_61, ref=lambda: _p10_61(False),
      note="φ = (V̇/L)/(2π)·ln r, ψ = (V̇/L)/(2π)·θ; u_θ = 0 verified; statement read from p. 556"),
    P("10-87", "apparent thickness of a plate with displacement effect (x = 25 cm)", "EFE.boundary_layer", _p10_87,
      {"h_app_cm": 3.75}, ref=lambda: _p10_87(False), tol=0.02,
      note="ENGINE ≠ BOOK: laminar δ* = 1.72x/√Re_x = 0.150 cm at x = 25 cm (Re_x = 8.2×10⁴) → h + 2δ* = 1.05 cm; "
           "the printed 3.75 cm matches no consistent reading (even h + 2δ gives 1.61 cm)"),
    P("11-29", "taxicab roof sign: drag and annual fuel cost", "EFE.drag_lift + energy", _p11_29, ref=lambda: _p11_29(False),
      note="C_D = 1.3 from Table 11-1 (rectangular rod, sharp corners, L/D = 3); statement completed from p. 602"),
    P("11-33", "wind speed that tips over an empty semi", "UEE (moment balance + drag)", _p11_33, ref=lambda: _p11_33(False),
      note="C_D = 2.2 from Table 11-1 (square rod, sharp corners); tipping about the leeward wheels"),
    P("11-89", "lift and drag coefficients of a small airplane at 4000 m", "UEE (lift = weight, thrust = drag)", _p11_89,
      ref=lambda: _p11_89(False), note="statement completed from p. 607; ρ(4000 m) = 0.819 kg/m³ (standard atmosphere)"),
    P("11-90", "angle of attack for C_L/C_D = 80 (NACA 64(1)-412)", "EFE.fig_inverse (Fig. 11-43)", _p11_90,
      {"LD_at_0": 50}, ref=lambda: _p11_90(False), tol=0.05,
      note=CHART + " (Fig. 11-43); the statement's L/D = 50 at 0° is reproduced by the digitized curve"),
    P("11-91", "takeoff and stall speeds of a light plane (NACA 23012)", "EFE.fig_value (Fig. 11-45) + lift", _p11_91,
      {"V_takeoff_kmh": 94, "V_stall_kmh": 67.4}, ref=lambda: _p11_91(False), tol=0.04,
      note="ENGINE ≠ BOOK (chart reading): the digitized NACA 23012 curve of Fig. 11-45 gives C_L(5°) = 0.70 → 99 km/h; "
           "the book's 94 km/h needs C_L = 0.78, above the plotted line. Stall speed (C_L,max = 1.52) agrees: 67.4 km/h"),
    P("11-93E", "lift and drag on a spinning ball in water", "EFE.fig_value (Fig. 11-53)", _p11_93E,
      ref=lambda: _p11_93E(False), note=CHART + " (Fig. 11-53, Re ≈ 6×10⁴ as on the chart)"),
    P("11-97", "wind drag on a 1-m spherical tank", "EFE.fig_value (Fig. 11-34) + drag", _p11_97, {"FD": 3.5},
      ref=lambda: _p11_97(False), tol=0.03,
      note="ENGINE ≠ BOOK (chart reading): Re = 6.2×10⁵ lies in the drag crisis of Fig. 11-34 where C_D falls steeply; "
           "the digitized curve gives C_D = 0.092 → 4.1 N, the book reads C_D ≈ 0.08 → 3.5 N"),
    P("11-101E", "airliner with NACA 23012 wings: safe speeds, cruise angle and power", "EFE.fig_value (Fig. 11-45)",
      _p11_101E, ref=lambda: _p11_101E(False),
      note=CHART + "; C_L,max = 1.52 / 3.48 (labelled); safe speed = 1.2 V_stall as in Example 11-5"),
    P("11-102", "increase of a ball's drag coefficient due to spin", "EFE.fig_value (Fig. 11-53)", _p11_102,
      ref=lambda: _p11_102(False), note=CHART),
    P("11-104", "tractor-trailer top speed with a fairing", "UEE (power balance) + Brent", _p11_104, {"V_kmh": 133},
      ref=lambda: _p11_104(False), tol=0.01,
      note="ENGINE ≠ BOOK: at the same wheel power (423 kW at 110 km/h) the reduced drag gives 115.5 km/h; 133 km/h "
           "would require a negative rolling + bearing resistance (statement completed from p. 609)"),
    P("11-105", "viscosity from the terminal velocity of a glass ball (Stokes)", "UEE (Stokes drag = net weight)", _p11_105,
      ref=lambda: _p11_105(False), note="statement completed from p. 609; Re ≪ 1 confirms Stokes law"),
    RFI("11-47E", "flat plate in light oil", "the viscosity and density of 'light oil' at 75 °F are not given anywhere in the "
        "supplied PDF (the property tables of the appendix are not included), so no value can be used without inventing it"),
]
