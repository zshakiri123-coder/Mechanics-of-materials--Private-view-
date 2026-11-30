"""Chapter 5 items completed from the PDF pages (statements/figures missing from the extracted text)."""
import math
from . import P
from ..engines.tanks import drain
from ..engines.equation_engine import solve

g = 9.81


def _p5_48():
    DT, Do, mdot = 1.0, 0.05, 5.0                       # sample values (the problem is symbolic)
    zmax = drain(DT, Do, 0.0, t_end=1e5, Q_in=mdot / 1000).h_eq
    At, Ao = math.pi * DT ** 2 / 4, math.pi * Do ** 2 / 4
    q, k = mdot / 1000, Ao * math.sqrt(2 * g)
    s = math.sqrt(0.2)
    T = 2 * At * (-s / k - q / k ** 2 * math.log(1 - k * s / q))      # closed-form time to reach z = 0.2 m
    return {"zmax": zmax, "z_at_T": drain(DT, Do, 0.0, t_end=T, Q_in=q).h}


CASES = [
    P("5-39", "burst pipe: water shoots up 34 m → gage pressure", "UEE.bernoulli",
      lambda: {"P_kPa": solve(["P = rho*g*h"], {"rho": 1000, "g": g, "h": 34})["P"] / 1e3}, ref=lambda: {"P_kPa": 1000 * g * 34 / 1e3}),
    P("5-48", "tank with inflow and a bottom orifice: max height and z(t)", "TKE.drain (with inflow)", _p5_48,
      ref=lambda: {"zmax": (5 / 1000 / (math.pi * 0.05 ** 2 / 4)) ** 2 / (2 * g), "z_at_T": 0.2}, tol=2e-3,
      note="symbolic problem checked with D_T = 1 m, D_o = 5 cm, ṁ = 5 kg/s: z_max = (ṁ/ρA_o)²/2g; "
           "t(z) = 2A_T[−√z/k − (q/k²) ln(1 − k√z/q)], k = A_o√(2g)"),
    P("5-58", "atomizer: minimum piston speed", "UEE.bernoulli",
      lambda: (lambda r: {"V_jet": r["V2"], "V_piston": r["V1"]})(solve(
          ["rho_a*V2**2/2 = rho_w*g*h", "V1 = V2*(d/D)**2"], {"rho_a": 95e3 / (287 * 293.15), "rho_w": 1000, "g": g, "h": 0.10, "d": 0.003, "D": 0.05},
          bounds={"V2": (0, 1000)})),
      ref=lambda: (lambda V2: {"V_jet": V2, "V_piston": V2 * (0.3 / 5) ** 2})(math.sqrt(2 * 1000 * g * 0.1 / (95e3 / (287 * 293.15)))),
      note="Fig. P5-58: hole 0.3 cm, lift 10 cm, bore 5 cm; liquid taken as water"),
    P("5-72E", "hydro plant with 36 ft head loss (US)", "UEE.turbine_gen",
      lambda: {"m_lbms": solve(["W = eta*m*g*(h - hL)"], {"W": 100e3, "eta": 0.83, "g": g, "h": 240 * 0.3048, "hL": 36 * 0.3048})["m"] / 0.45359237},
      ref=lambda: {"m_lbms": 370 * 240 / 204}, tol=0.01, note="5-71E answer 370 lbm/s scaled by the available head 204/240"),
    P("5-80", "pumped-storage revenue per year", "UEE.energy_eq",
      lambda: (lambda Wp, Wt: {"Wp_kW": Wp / 1e3, "Wt_kW": Wt / 1e3, "usd_year": 365 * 10 * (Wt / 1e3 * 0.08 - Wp / 1e3 * 0.03)})(
          solve(["Wp = rho*g*Q*(h + hL)/eta"], {"rho": 1000, "g": g, "Q": 2, "h": 40, "hL": 4, "eta": 0.75})["Wp"],
          solve(["Wt = eta*rho*g*Q*(h - hL)"], {"rho": 1000, "g": g, "Q": 2, "h": 40, "hL": 4, "eta": 0.75})["Wt"]),
      ref=lambda: (lambda Wp, Wt: {"Wp_kW": Wp, "Wt_kW": Wt, "usd_year": 3650 * (Wt * 0.08 - Wp * 0.03)})(9.81 * 2 * 44 / 0.75, 0.75 * 9.81 * 2 * 36),
      note="Fig. P5-80: reservoir 40 m above the lake"),
]
