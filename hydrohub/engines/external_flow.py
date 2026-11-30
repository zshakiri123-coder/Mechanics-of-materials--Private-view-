"""EFE — External Flow Engine (Chapters 10–11): drag, lift, boundary layers.

Flat plate (laminar / turbulent / mixed / rough), boundary-layer thicknesses
(Blasius laminar, 1/7-power turbulent), drag coefficient correlations for
spheres and cylinders across Re, Stokes creeping flow and terminal velocity,
drag/lift from user coefficients, tabulated C_D of common bodies.
"""
from __future__ import annotations
import math
import numpy as np
from scipy import optimize

from ..core.units import si
from ..core.report import Report, Result, fmt

CD_TABLE = {   # representative values, Re > 1e4 (Çengel Tables 11-1/11-2)
    "sphere_laminar": 0.5, "sphere_turbulent": 0.2, "cylinder_laminar": 1.2, "cylinder_turbulent": 0.3,
    "flat_plate_normal_3d": 1.1, "flat_plate_normal_2d": 2.0, "cube": 1.05, "hemisphere_concave_front": 1.2,
    "hemisphere_convex_front": 0.4, "disk": 1.1, "car_sedan": 0.3, "bicycle_upright": 1.1,
    "semi_truck": 0.9, "person_standing": 1.2, "square_rod_2d": 2.2, "parachute": 1.3,
}


def flat_plate_cf(ReL, regime="auto", eps_L=None, Re_cr=5e5):
    """Average friction coefficient over a plate of length L (one side)."""
    if eps_L:
        return (1.89 - 1.62 * math.log10(eps_L)) ** -2.5, "rough"
    if regime == "laminar" or (regime == "auto" and ReL < Re_cr):
        return 1.328 / math.sqrt(ReL), "laminar"
    if regime == "turbulent":
        return 0.074 / ReL ** 0.2, "turbulent"
    # combined laminar + turbulent (Re_cr = 5e5): Cf = 0.074/Re^0.2 − 1742/Re
    return 0.074 / ReL ** 0.2 - 1742.0 / ReL, "mixed"


def flat_plate(V, L, b=1.0, rho=1.2, mu=1.8e-5, regime="auto", sides=1, eps=None):
    V, L, b, rho, mu = map(si, (V, L, b, rho, mu))
    ReL = rho * V * L / mu
    Cf, reg = flat_plate_cf(ReL, regime, eps_L=si(eps) / L if eps else None)
    FD = sides * Cf * b * L * rho * V * V / 2
    rep = Report(problem="Flat-plate friction drag")
    rep.step("Reynolds number", "Re_L = ρVL/μ", "", f"Re_L = {fmt(ReL)} ({reg})")
    rep.step("Friction coefficient", {"laminar": "C_f = 1.328/Re_L^{1/2}", "turbulent": "C_f = 0.074/Re_L^{1/5}",
                                      "mixed": "C_f = 0.074/Re_L^{1/5} − 1742/Re_L",
                                      "rough": "C_f = (1.89 − 1.62 log ε/L)^{−2.5}"}[reg], "", f"C_f = {fmt(Cf)}")
    rep.step("Drag force", "F_D = C_f A ρV²/2", "", f"F_D = {fmt(FD)} N")
    rep.results = {"ReL": ReL, "Cf": Cf, "FD": FD}
    return Result(ReL=ReL, Cf=Cf, FD=FD, regime=reg, report=rep)


def boundary_layer(x, V, nu, regime="laminar"):
    x, V, nu = si(x), si(V), si(nu)
    Re = V * x / nu
    if regime == "laminar":
        d, ds, th, cf = 4.91 * x / Re ** 0.5, 1.72 * x / Re ** 0.5, 0.664 * x / Re ** 0.5, 0.664 / Re ** 0.5
        f = "δ = 4.91x/Re^{1/2}, δ* = 1.72x/Re^{1/2}, θ = 0.664x/Re^{1/2}"
    elif regime == "turbulent_1/7":
        d, ds, th, cf = 0.16 * x / Re ** (1 / 7), 0.020 * x / Re ** (1 / 7), 0.016 * x / Re ** (1 / 7), \
            0.027 / Re ** (1 / 7)
        f = "δ = 0.16x/Re^{1/7}, δ* = 0.020x/Re^{1/7}, θ = 0.016x/Re^{1/7} (Table 10-4 col. a)"
    else:
        d, ds, th, cf = 0.38 * x / Re ** 0.2, 0.048 * x / Re ** 0.2, 0.037 * x / Re ** 0.2, 0.059 / Re ** 0.2
        f = "δ = 0.38x/Re^{1/5}, δ* = 0.048x/Re^{1/5}, θ = 0.037x/Re^{1/5} (1/7 power)"
    rep = Report(problem=f"Boundary layer ({regime})")
    rep.step("Thicknesses", f, f"Re_x = {fmt(Re)}", f"δ = {fmt(d)} m, δ* = {fmt(ds)} m, θ = {fmt(th)} m")
    rep.results = {"Re_x": Re, "delta": d, "delta_star": ds, "theta": th, "Cf_x": cf}
    return Result(Re_x=Re, delta=d, delta_star=ds, theta=th, Cf_x=cf, H=ds / th, report=rep)


def cd_sphere(Re):
    """Smooth-sphere standard drag curve, Clift & Gauvin (1970): ±6 % for Re < 3×10⁵."""
    return 24 / Re * (1 + 0.15 * Re ** 0.687) + 0.42 / (1 + 42500 * Re ** -1.16)


def cd_cylinder(Re):
    """White fit for a smooth circular cylinder, 1 < Re < 2e5."""
    return 1 + 10 / Re ** (2 / 3)


def body_drag(shape, V, D, rho=1.2, mu=1.8e-5, L=1.0, CD=None):
    V, D, rho, mu, L = map(si, (V, D, rho, mu, L))
    Re = rho * V * D / mu
    if CD is None:
        CD = cd_sphere(Re) if shape == "sphere" else cd_cylinder(Re)
    A = math.pi * D * D / 4 if shape == "sphere" else D * L
    FD = CD * A * rho * V * V / 2
    rep = Report(problem=f"Drag on a {shape}")
    rep.step("Re and C_D", "Re = ρVD/μ; C_D(Re)", "", f"Re = {fmt(Re)}, C_D = {fmt(CD)}")
    rep.step("Drag", "F_D = C_D A ρV²/2", "", f"F_D = {fmt(FD)} N")
    rep.results = {"Re": Re, "CD": CD, "FD": FD}
    return Result(Re=Re, CD=CD, FD=FD, report=rep)


def terminal_velocity(D, rho_p, rho=1.2, mu=1.8e-5, g=9.81, shape="sphere", law="auto"):
    """Settling velocity: Stokes if Re<1 else iterate with C_D(Re)."""
    D, rho_p, rho, mu = map(si, (D, rho_p, rho, mu))
    Vs = (rho_p - rho) * g * D * D / (18 * mu)
    Re = rho * Vs * D / mu
    rep = Report(problem="Terminal velocity")
    rep.step("Stokes estimate", "V = (ρ_p − ρ) g D²/(18μ)", "", f"V = {fmt(Vs)} m/s, Re = {fmt(Re)}")
    if law == "stokes" or (law == "auto" and Re < 1):
        V = Vs
    else:
        f = lambda V: (rho_p - rho) * g * math.pi * D ** 3 / 6 - cd_sphere(rho * V * D / mu) * \
            math.pi * D * D / 4 * rho * V * V / 2
        V = optimize.brentq(f, 1e-9, 1e4)
        rep.step("Drag-law iteration", "W − F_B = C_D(Re) A ρV²/2", "", f"V = {fmt(V)} m/s")
    rep.results = {"V": V, "Re": rho * V * D / mu}
    return Result(V=V, Re=rho * V * D / mu, report=rep)


def drag_lift(V, A, rho=1.2, CD=None, CL=None):
    V, A, rho = map(si, (V, A, rho))
    q = rho * V * V / 2
    out = Result(report=Report(problem="Drag & lift"))
    if CD is not None:
        out["FD"] = CD * A * q; out["P_drag"] = out["FD"] * V
    if CL is not None:
        out["FL"] = CL * A * q
    out.report.step("Forces", "F = C A ρV²/2", f"q = {fmt(q)} Pa", ", ".join(f"{k} = {fmt(v)}" for k, v in out.items()))
    out.report.results = dict(out)
    return out


def lift_required_speed(W, A, CL, rho=1.2):
    return math.sqrt(2 * si(W) / (si(rho) * CL * si(A)))


def integral_bl(profile="eta", laminar=True, cf_coeff=None, cf_exp=None):
    """Kármán momentum-integral analysis for an assumed profile u/U = f(η), η = y/δ (0 ≤ η ≤ 1).

    Laminar: τw = μU f'(0)/δ  ⇒  δ/x = sqrt(2 f'(0) / (θ/δ)) / sqrt(Re_x).
    Turbulent (cf_coeff, cf_exp given, C_f,x = a Re_x^b):  (θ/δ) dδ/dx = a/2 Re_x^b
                                                             ⇒ δ/x = a/(2(θ/δ)(1+b)) Re_x^b.
    Returns δ*/δ, θ/δ, H and the δ/x coefficient (and exponent)."""
    import sympy as sp
    eta = sp.Symbol("eta", positive=True)
    f = sp.nsimplify(sp.sympify(profile, locals={"eta": eta, "pi": sp.pi}), rational=True)
    ds = sp.integrate(sp.expand(1 - f), (eta, 0, 1))
    th = sp.integrate(sp.expand(f - f * f), (eta, 0, 1))
    H = sp.simplify(ds / th)
    rep = Report(problem="Kármán integral boundary-layer analysis")
    rep.step("Displacement & momentum thickness", "δ*/δ = ∫(1−f)dη ; θ/δ = ∫f(1−f)dη", f"f = {f}",
             f"δ*/δ = {fmt(float(ds))}, θ/δ = {fmt(float(th))}, H = {fmt(float(H))}")
    out = Result(ds=float(ds), th=float(th), H=float(H), report=rep)
    if laminar and cf_coeff is None:
        fp0 = sp.limit(sp.diff(f, eta), eta, 0, "+")
        if not fp0.is_finite:
            rep.warnings.append("f'(0) is infinite: wall shear undefined, δ/x not available for this profile")
            rep.results = {k: v for k, v in out.items() if isinstance(v, float)}
            return out
        C = float(sp.sqrt(2 * fp0 / th))
        out["delta_coeff"], out["delta_exp"] = C, -0.5
        rep.step("Momentum integral (laminar)", "dθ/dx = τw/(ρU²) = ν f'(0)/(Uδ)", f"f'(0) = {fp0}", f"δ/x = {fmt(C)}/√Re_x")
    else:
        a, b = float(cf_coeff), float(cf_exp)
        C = a / (2 * float(th) * (1 + b))
        out["delta_coeff"], out["delta_exp"] = C, b
        rep.step("Momentum integral (turbulent)", "dθ/dx = C_f,x/2", f"C_f,x = {a} Re_x^{b}", f"δ/x = {fmt(C)} Re_x^{b}")
    rep.results = {k: v for k, v in out.items() if isinstance(v, float)}
    return out


def blasius(eta_max=10.0):
    """Blasius flat-plate boundary layer: f''' + ½ f f'' = 0, f(0) = f'(0) = 0, f'(∞) = 1 (shooting + RK45).

    Returns f''(0), η at u/U = 0.99, and the displacement / momentum thickness integrals (in units of √(νx/U))."""
    from scipy import integrate, optimize
    import numpy as np

    def shoot(s, dense=False):
        sol = integrate.solve_ivp(lambda e, F: [F[1], F[2], -0.5 * F[0] * F[2]], (0, eta_max), [0, 0, s],
                                  rtol=1e-11, atol=1e-13, dense_output=dense)
        return sol
    s = optimize.brentq(lambda s: shoot(s).y[1, -1] - 1.0, 0.1, 1.0, xtol=1e-14)
    sol = shoot(s, True)
    e = np.linspace(0, eta_max, 20001)
    fp = sol.sol(e)[1]
    eta99 = float(optimize.brentq(lambda q: sol.sol(q)[1] - 0.99, 1.0, eta_max))
    ds = float(np.trapezoid(1 - fp, e)); th = float(np.trapezoid(fp * (1 - fp), e))
    rep = Report(problem="Blasius boundary layer (similarity ODE)")
    rep.step("Shooting", "f''' + ½ f f'' = 0, f'(∞) = 1", "Brent on f''(0)", f"f''(0) = {fmt(s)}")
    rep.step("Thicknesses", "δ99: f' = 0.99; δ* = ∫(1−f')dη; θ = ∫f'(1−f')dη", "",
             f"η99 = {fmt(eta99)}, δ*·√(U/νx) = {fmt(ds)}, θ·√(U/νx) = {fmt(th)}")
    rep.results = {"fpp0": s, "eta99": eta99, "ds": ds, "th": th}
    return Result(fpp0=s, eta99=eta99, ds=ds, th=th, Cf_coeff=2 * s, report=rep)


# ----------------------------------------------------------- digitized book charts
# Curves digitized from the rendered pages of the supplied PDF (pixel colour tracing of the plotted line,
# axes calibrated from the frame lines).  Used where the book itself reads a coefficient off a chart.
FIGS = {
    # Fig. 11-43, NACA 64(1)-412: (alpha deg, C_L/C_D)
    "11-43:LD": [(-3.24, 0.0), (-2.10, 18.0), (-0.95, 36.3), (0.19, 53.7), (1.33, 69.5), (1.90, 76.1), (2.48, 82.1),
                 (3.05, 87.6), (3.62, 92.4), (4.19, 96.1)],
    # Fig. 11-45, NACA 23012 without flaps: (alpha deg, C_L); C_L,max = 1.52 (labelled)
    "11-45:CL": [(-1.43, 0.033), (-0.59, 0.111), (0.25, 0.200), (1.09, 0.290), (1.93, 0.379), (2.77, 0.468),
                 (3.61, 0.557), (4.45, 0.646), (5.29, 0.735), (6.13, 0.824), (6.97, 0.913), (7.82, 1.002),
                 (8.66, 1.102), (9.50, 1.192), (10.34, 1.269), (11.18, 1.336), (12.02, 1.403), (12.86, 1.448)],
    # Fig. 11-45, clean polar: (C_L, C_D)
    "11-45:polar": [(0.156, 0.0057), (0.290, 0.0069), (0.423, 0.0080), (0.557, 0.0103), (0.690, 0.0114),
                    (0.824, 0.0149), (0.958, 0.0172), (1.091, 0.0218), (1.225, 0.0321), (1.359, 0.0366),
                    (1.492, 0.0401)],
    # Fig. 11-53, smooth spinning sphere at Re = 6e4: (omega D / 2V, C_D) and (omega D / 2V, C_L)
    "11-53:CD": [(0.0, 0.487), (0.21, 0.474), (0.36, 0.462), (0.51, 0.458), (0.67, 0.462), (0.82, 0.476),
                 (0.97, 0.496), (1.13, 0.519), (1.28, 0.541), (1.44, 0.561), (1.59, 0.579), (1.74, 0.597),
                 (1.90, 0.605), (2.05, 0.605)],
    "11-53:CL": [(0.0, 0.0), (0.21, 0.036), (0.36, 0.072), (0.51, 0.111), (0.67, 0.153), (0.82, 0.200),
                 (0.97, 0.259), (1.13, 0.308), (1.28, 0.336), (1.44, 0.353), (1.59, 0.363), (1.74, 0.369),
                 (1.90, 0.370), (2.05, 0.366)],
    # Fig. 11-34, smooth sphere through the drag crisis: (log10 Re, C_D)
    "11-34:sphere": [(5.0, 0.432), (5.1, 0.417), (5.2, 0.399), (5.3, 0.378), (5.4, 0.323), (5.5, 0.111),
                     (5.6, 0.083), (5.7, 0.082), (5.8, 0.093), (5.9, 0.113)],
}


def fig_value(fig, x):
    """Linear interpolation on a digitized book chart (see FIGS)."""
    pts = FIGS[fig]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    if not xs[0] <= x <= xs[-1]:
        raise ValueError(f"{fig}: {x} outside the digitized range {xs[0]}…{xs[-1]}")
    return float(np.interp(x, xs, ys))


def fig_inverse(fig, y):
    """x at which a monotonic digitized curve reaches y."""
    pts = FIGS[fig]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    return float(np.interp(y, ys, xs))
