"""Chapter 2 problems whose data are only in figures/tables — read from the PDF (Figs. P2-43…P2-75,
the ρ(z) table of Prob. 2-10 and Table A-4 for R-134a)."""
import math
import numpy as np
from scipy import integrate
from . import P
from ..engines import viscous as vs
from ..engines.equation_engine import solve

g = 9.81
Z = [6377, 6378, 6379, 6380, 6381, 6382, 6383, 6385, 6387, 6392, 6397, 6402]
RHO = [1.225, 1.112, 1.007, 0.9093, 0.8194, 0.7364, 0.6601, 0.5258, 0.4135, 0.1948, 0.08891, 0.04008]


def _p2_10():
    h = np.array(Z, float) - 6377
    c = np.polyfit(h, np.log(RHO), 2)                      # ln ρ quadratic in altitude (km)
    rho = lambda hk: float(np.exp(np.polyval(c, hk)))
    m = integrate.quad(lambda hk: rho(hk) * 4 * math.pi * ((6377 + hk) * 1e3) ** 2 * 1e3, 0, 25)[0]
    return {"rho_7km": rho(7.0), "m_atm": m}


def _p2_10_ref():
    r = np.array(Z, float) * 1e3
    rho7 = RHO[6] + (RHO[7] - RHO[6]) * (7 - 6) / 2          # linear interpolation 6 → 8 km
    return {"rho_7km": rho7, "m_atm": float(np.trapezoid(4 * math.pi * r ** 2 * np.array(RHO), r))}


def _p2_43(oil):
    W, f, th = 150.0, 0.27, math.radians(20)
    if not oil:
        return solve(["F*cos(th) - W*sin(th) - f*Nn = 0", "Nn = W*cos(th) + F*sin(th)"], {"W": W, "f": f, "th": th})["F"]
    Fs = vs.film_drag(0.5 * 0.2, 0.8, [(0.0004, 0.0, 0.012)]).F
    return (W * math.sin(th) + Fs) / math.cos(th)


def _frustum(mu):
    return vs.body_torque(lambda z: 0.02 + z / 3, 0.12, 0.0012, 200, mu, end_radii=(0.06, 0.02)).W


def _frustum_ref(mu):
    side = 2 * math.pi * mu * 200 / 0.0012 * math.sqrt(1 + 1 / 9) * 0.75 * (0.06 ** 4 - 0.02 ** 4)
    ends = math.pi * mu * 200 / (2 * 0.0012) * (0.06 ** 4 + 0.02 ** 4)
    return (side + ends) * 200


CASES = [
    P("2-10", "atmospheric density fit ρ(z) and mass of the atmosphere", "least squares + quadrature", _p2_10, ref=_p2_10_ref, tol=0.03,
      note="table read from the PDF; reference = linear interpolation and trapezoid rule on the raw table"),
    P("2-34", "density change of R-134a liquid cooled 10 → 0 °C", "UEE.compressibility",
      lambda: {"drho": solve(["drho = -beta*rho*dT"], {"beta": 0.00280, "rho": 1261, "dT": -10})["drho"]},
      ref=lambda: {"drho": 1295 - 1261}, tol=0.05, note="Table A-4: β(10 °C) = 0.00280 K⁻¹; reference = tabulated densities 1261 → 1295"),
    P("2-43", "block on an incline: force without and with an oil film", "UEE + VDE.film_drag",
      lambda: (lambda a, b: {"F_dry": a, "F_oil": b, "pct": 100 * (a - b) / a})(_p2_43(False), _p2_43(True)),
      ref=lambda: (lambda a, b: {"F_dry": a, "F_oil": b, "pct": 100 * (a - b) / a})(
          150 * (math.sin(math.radians(20)) + 0.27 * math.cos(math.radians(20))) / (math.cos(math.radians(20)) - 0.27 * math.sin(math.radians(20))),
          (150 * math.sin(math.radians(20)) + 0.012 * 0.8 * 0.1 / 0.0004) / math.cos(math.radians(20))),
      note="Fig. P2-43: 20° incline; contact face 50 × 20 cm"),
    P("2-45", "plate between a fixed and a moving wall: zero-velocity point and force", "VDE.film_drag",
      lambda: {"y0_mm": 2.6 * 0.3 / 1.3, "F": vs.film_drag(0.04, 1.0, [(0.001, 0.0, 0.027), (0.0026, -0.3, 0.027)]).F},
      ref=lambda: {"y0_mm": 0.6, "F": 1.62}, note="Fig. P2-45: h1 = 1 mm, h2 = 2.6 mm, wall at 0.3 m/s opposite"),
    P("2-46", "rotating frustum damper: power at 20 °C and 80 °C", "VDE.body_torque",
      lambda: (lambda a, b: {"W20": a, "W80": b, "reduction_pct": 100 * (1 - b / a)})(_frustum(0.1), _frustum(0.0078)),
      ref=lambda: (lambda a, b: {"W20": a, "W80": b, "reduction_pct": 100 * (1 - b / a)})(_frustum_ref(0.1), _frustum_ref(0.0078)),
      tol=0.003, note="Fig. P2-46: D = 12 cm, d = 4 cm, L = 12 cm, film 1.2 mm on all sides"),
    P("2-53", "wall drag of laminar pipe flow (u_max = 3 m/s)", "UEE.user-equations",
      lambda: {"F": solve(["F = 4*pi*mu*umax*L"], {"mu": 0.001, "umax": 3, "L": 15})["F"]}, ref=lambda: {"F": 4 * math.pi * 0.001 * 3 * 15},
      note="τ_w = 2μu_max/R ⇒ F = 4πμu_max L (independent of R)"),
    P("2-54", "same with u_max = 5 m/s", "UEE.user-equations",
      lambda: {"F": solve(["F = 4*pi*mu*umax*L"], {"mu": 0.001, "umax": 5, "L": 15})["F"]}, {"F": 0.942}, tol=0.003),
    P("2-75", "disk damper torque T = 0.5πμ(1/a + 1/b)R⁴ω (numeric check)", "VDE.disk_torque",
      lambda: {"T": vs.disk_torque(0, 0.1, 0.002, 50, faces=1, mu=0.3).T + vs.disk_torque(0, 0.1, 0.003, 50, faces=1, mu=0.3).T},
      ref=lambda: {"T": 0.5 * math.pi * 0.3 * (1 / 0.002 + 1 / 0.003) * 0.1 ** 4 * 50}, note="R = 10 cm, a = 2 mm, b = 3 mm, μ = 0.3, ω = 50 rad/s"),
]
