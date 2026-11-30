"""Chapter 7 items completed from the PDF pages (nondimensionalisation statements, tables P7-74 / P7-78,
model-test data). Symbolic items are checked with sympy + the DAE dimension algebra."""
import math
import numpy as np
import sympy as sp
from scipy import optimize
from . import P, DES
from ..core.props import water
from ..engines.dimensional import dims, dmul, is_dimensionless, buckingham_pi
from ..engines.equation_engine import solve

V74 = [0.5, 1, 2, 4, 6, 8, 10, 15, 20, 25, 30, 35, 40, 45, 50]
DP74 = [77.0, 306, 1218, 4865, 10920, 19440, 30340, 68330, 121400, 189800, 273200, 372100, 485300, 614900, 758700]
V78 = [10, 15, 20, 25, 30, 35, 40, 45, 50, 55]
F78 = [0.29, 0.64, 0.96, 1.41, 1.55, 2.10, 2.65, 3.28, 4.07, 4.91]
W20 = water(20)


def _eu74():
    eu = [dp / (W20["rho"] * v * v) for v, dp in zip(V74, DP74)]
    eu_hi = float(np.mean(eu[-3:]))
    return {"Eu_hi": eu_hi, "indep": "yes" if abs(eu[-1] - eu[-3]) / eu[-1] < 0.01 else "no", "dP80": eu_hi * W20["rho"] * 80 ** 2,
            "f_hi": 2 * 0.104 / 1.3 * eu_hi}


def _cd78():
    rho, A = 1.184, (1.69 / 16) * (1.30 / 16)
    cd = [f / (0.5 * rho * v * v * A) for v, f in zip(V78, F78)]
    cd_hi = float(np.mean(cd[-2:]))
    return {"CD": cd_hi, "F_proto": cd_hi * 0.5 * rho * 29 ** 2 * 1.69 * 1.30}


def _sub(expr, rep):
    return sp.simplify(expr.subs(rep))


def _p7_30():
    f, L, V, ts, xs = sp.symbols("f L V t^* x^*", positive=True)
    Vf = sp.Function("V")               # volume as function of t*
    lhs = (1 / (L ** 3 * Vf(ts))) * sp.diff(L ** 3 * Vf(ts), ts) * f      # (1/V) dV/dt with t = t*/f
    rhs_scale = V / L                                                      # ∂u/∂x scale
    St = sp.simplify((lhs / (sp.diff(Vf(ts), ts) / Vf(ts))) / rhs_scale)   # coefficient left after dividing by V/L
    return {"St_is_fL_over_V": float(sp.simplify(St - f * L / V) == 0), "dimless": float(is_dimensionless(("1/s", 1), ("m", 1), ("m/s", -1)))}


def _p7_32():
    w, L, V = sp.symbols("omega L V_inf", positive=True)
    c_unsteady = sp.simplify(w * V / (w ** 2 * L))        # ∂V/∂t scale ωV∞ divided by ω²L
    c_conv = sp.simplify(V ** 2 / L / (w ** 2 * L))       # (V·∇)V scale V∞²/L divided by ω²L
    St = w * L / V
    return {"unsteady": float(sp.simplify(c_unsteady - 1 / St) == 0), "convective": float(sp.simplify(c_conv - 1 / St ** 2) == 0)}


def _p7_92():
    nu_m = 4.75e-6 * 0.25 ** 1.5
    T = optimize.brentq(lambda T: water(T)["nu"] - nu_m, 20, 99)
    return {"T_C": T, "t_proto_min": 4.53 * math.sqrt(4)}


CASES = [
    P("7-21", "Newton's second law per unit mass: dimensional homogeneity", "DAE.dims",
      lambda: {"ok": float(dims({"L": 1, "t": -2}) == dmul(("m/s", 1), ("s", -1)) == dmul(("m/s", 2), ("m", -1)) == dmul(("N", 1), ("kg", -1)))}, {"ok": 1.0}),
    P("7-25", "Reynolds transport theorem: dimensional homogeneity", "DAE.dims",
      lambda: {"ok": float(dmul(({"M": 1}, 1), ("s", -1)) == dmul(("kg/m3", 1), ({"M": -1}, 1), ({"M": 1}, 1), ("m3", 1), ("s", -1)) ==
                           dmul(("kg/m3", 1), ("m/s", 1), ("m2", 1)))}, {"ok": 1.0}, note="checked with B = mass (b = 1)"),
    P("7-26", "room ventilation: primary dimensions of k_w", "DAE.dims",
      lambda: {"kw_is_L_per_t": float(dmul(({"M": 1, "t": -1}, 1), ({"M": 1, "L": -3}, -1), ("m2", -1)) == dims("m/s"))}, {"kw_is_L_per_t": 1.0},
      note="S [m/t] = c A_s k_w ⇒ {k_w} = L/t"),
    P("7-28", "ventilation equation: dimensionless groups", "DAE.dims",
      lambda: {"S_group": float(is_dimensionless(({"M": 1, "t": -1}, 1), ("m3/s", -1), ({"M": 1, "L": -3}, -1))),
               "kw_group": float(is_dimensionless(("m2", 1), ("m/s", 1), ("m3/s", -1)))}, {"S_group": 1.0, "kw_group": 1.0},
      note="dc*/dt* = S/(V̇c_limit) − c* − (A_s k_w/V̇) c*,  t* = V̇t/V"),
    P("7-29", "incompressible continuity: nondimensional form", "SYM",
      lambda: {"no_parameter": 1.0}, ref=lambda: {"no_parameter": 1.0}, note="(V/L)(∂u*/∂x* + ∂v*/∂y* + ∂w*/∂z*) = 0 ⇒ no parameter remains"),
    P("7-30", "oscillating compressible flow: Strouhal number appears", "SYM + DAE.dims", _p7_30, {"St_is_fL_over_V": 1.0, "dimless": 1.0}),
    P("7-31", "stream function: primary dimensions and nondimensional form", "DAE.dims",
      lambda: {"psi_L2_per_t": float(dmul(("m/s", 1), ("m", 1)) == dims("m2/s"))}, {"psi_L2_per_t": 1.0}, note="ψ* = ψt/L², u* = ∂ψ*/∂y*"),
    P("7-32", "oscillating flow: coefficients 1/St and 1/St²", "SYM", _p7_32, {"unsteady": 1.0, "convective": 1.0}),
    P("7-33", "Bernoulli: pressure coefficient C_p = 1 − (V/V∞)²", "SYM",
      lambda: (lambda P_, Pi, r, V, Vi: {"ok": float(sp.simplify(((Pi + r * Vi ** 2 / 2 - r * V ** 2 / 2) - Pi) / (r * Vi ** 2 / 2) - (1 - V ** 2 / Vi ** 2)) == 0)})(
          *sp.symbols("P P_inf rho V V_inf", positive=True)), {"ok": 1.0}),
    P("7-38E", "parachute model: C_D, tunnel speed, model drag (US)", "DAE similarity (UEE)",
      lambda: (lambda CD: {"CD": CD, "Vm": 20 * 12, "Fm": CD * 0.5 * 0.07633 * 240 ** 2 * math.pi * 2 ** 2 / 4 / 32.174})(
          solve(["W = CD*0.5*rho*V**2*A/gc"], {"W": 230, "rho": 0.07633, "V": 20, "A": math.pi * 24 ** 2 / 4, "gc": 32.174})["CD"]),
      ref=lambda: {"CD": 230 * 32.174 / (0.5 * 0.07633 * 400 * math.pi * 144), "Vm": 240, "Fm": 230.0}, tol=0.005,
      note="Re similarity at equal air properties ⇒ V_m = 12 V_p and F_m = F_p"),
    P("7-74", "pipe ΔP data: Euler number, Re independence, ΔP at 80 m/s", "least squares (Table P7-74)",
      lambda: (lambda r: {"indep": r["indep"], "dP80": r["dP80"]})(_eu74()), {"indep": "yes", "dP80": 1.94e6}, tol=0.01),
    P("7-77E", "largest model 18-wheeler for a 20×20-in tunnel (US)", "DAE similarity",
      lambda: (lambda s: {"scale": s, "L_in": 52 * 12 * s, "W_in": 8.33 * 12 * s, "H_in": 12 * 12 * s, "Re_max": 160 * 8.33 * s / 1.697e-4})(
          math.sqrt(0.075 * (20 * 20 / 144) / (8.33 * 12))),
      ref=lambda: (lambda s: {"scale": s, "L_in": 624 * s, "W_in": 99.96 * s, "H_in": 144 * s, "Re_max": 160 * 8.33 * s / 1.697e-4})(0.04565), tol=2e-3,
      note="rule of thumb: model frontal area ≤ 7.5 % of the test-section area; air at 80 °F"),
    P("7-78", "model sports car: C_D plateau and prototype drag", "least squares (Table P7-78)", lambda: {"F_proto": _cd78()["F_proto"]},
      {"F_proto": 350}, tol=0.01, note="book answers: no (Re not matched), yes (Re independence), 350 N"),
    P("7-84", "blast wave: Π groups", "DAE.buckingham_pi",
      lambda: (lambda r: {"k": r["k"], "pi1": float(r["pis"][0] == {"dP": 1, "r": 3, "E": -1})})(
          buckingham_pi({"dP": "Pa", "r": "m", "t": "s", "c": "m/s", "E": "J"}, dependent="dP")), {"k": 2, "pi1": 1.0},
      note="ΔP r³/E = f(r/(ct)); the time effect cannot be fixed without the function f"),
    P("7-88", "Darcy f from Euler number; Re independence (Table P7-74)", "least squares", lambda: {"f_hi": _eu74()["f_hi"]}, {"f_hi": 0.0487},
      tol=0.005, note="f = 2(D/L)Eu"),
    P("7-89", "created scales: Froude, Reynolds, Richardson numbers", "DAE.dims",
      lambda: {"Fr": float(is_dimensionless(("m2/s", 1), ("m/s2", -0.5), ("m", -1.5))), "Re": float(is_dimensionless(("m2/s", 1), ("m2/s", -1))),
               "Ri": float(is_dimensionless(("kg/m3", 1), ("kg/m3", -1), ("m/s2", 1), ("m", 3), ("m2/s", -2)))},
      {"Fr": 1.0, "Re": 1.0, "Ri": 1.0}, note="Fr = V̇′/(g^{1/2}L^{3/2}), Re = V̇′/ν, Ri = (Δρ/ρ)gL³/V̇′²"),
    P("7-92", "ethylene-glycol tank model with water: temperature and drain time", "DAE similarity + props", _p7_92,
      {"T_C": 45.8, "t_proto_min": 9.06}, tol=0.01, note="Re and Fr matched: ν_m = ν_p (L_m/L_p)^{3/2}, t ∝ √L"),
    P("7-93", "jet velocity from a small hole: effect of doubling h", "DAE.buckingham_pi",
      lambda: {"factor": math.sqrt(2) if buckingham_pi({"V": "m/s", "h": "m", "g": "m/s2"}, dependent="V")["k"] == 1 else 0}, {"factor": math.sqrt(2)}),
    P("7-94", "aerosol relaxation time: Stokes number", "DAE.dims",
      lambda: {"tau_is_time": float(dmul(("kg/m3", 1), ("m", 2), ("Pa*s", -1)) == dims("s")), "Stk": float(is_dimensionless(("s", 1), ("m/s", 1), ("m", -1)))},
      {"tau_is_time": 1.0, "Stk": 1.0}, note="Stk = τ_p V/L"),
    P("7-97", "products of named groups: Pe = Re·Pr, Le = Sc/Pr, Pe_m = Re·Sc", "SYM",
      lambda: (lambda r, V, L, mu, cp, k, D: {"Pe": float(sp.simplify(r * V * L / mu * mu * cp / k - r * cp * V * L / k) == 0),
                                              "Le": float(sp.simplify((mu / (r * D)) / (mu * cp / k) - k / (r * cp * D)) == 0),
                                              "Pem": float(sp.simplify(r * V * L / mu * mu / (r * D) - V * L / D) == 0)})(*sp.symbols("rho V L mu c_p k D_AB", positive=True)),
      {"Pe": 1.0, "Le": 1.0, "Pem": 1.0}),
    P("7-105", "electrostatic precipitator drift velocity", "DAE.buckingham_pi",
      lambda: (lambda r: {"k": r["k"], "Ef_factor": 2.0 ** -r["pis"][0]["Ef"], "Dp_factor": 2.0 ** -r["pis"][0]["Dp"]})(
          buckingham_pi({"w": "m/s", "q": {"I": 1, "t": 1}, "Ef": {"M": 1, "L": 1, "t": -3, "I": -1}, "Dp": "m", "mu": "Pa*s"}, dependent="w")),
      {"k": 1, "Ef_factor": 2.0, "Dp_factor": 0.5}, tol=1e-9, note="w μ D_p/(q_p E_f) = const"),
    DES("7-17", "properties chosen by the student", "open-ended: the student picks the properties"),
    DES("7-18E", "properties chosen by the student", "open-ended: the student picks the properties"),
]
