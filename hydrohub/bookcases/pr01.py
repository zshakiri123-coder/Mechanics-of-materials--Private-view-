"""Chapter 1 end-of-chapter problems (units, weight, EES-type equation systems)."""
import math
from scipy import optimize
from . import P, RFI, ART
from ..core.units import si, to
from ..engines.equation_engine import solve


def _fs(fun, x0):
    x = optimize.fsolve(fun, x0, xtol=1e-13)
    return list(x)


def _sys(eqs, names, guess=None, **kw):
    r = solve(eqs, {}, guess=guess, **kw) if guess else solve(eqs, {}, **kw)
    return {n: r[n] for n in names}


CASES = [
    P("1-14", "weight of tank + water", "UEE.user-equations",
      lambda: {"W": solve(["W = (m_t + rho*V)*g"], {"m_t": 3, "rho": 1000, "V": 0.2, "g": 9.81})["W"]},
      ref=lambda: {"W": 203 * 9.81}),
    P("1-15", "mass and weight of room air", "UEE.user-equations",
      lambda: (lambda r: {"m": r["m"], "W": r["W"]})(solve(["m = rho*V", "W = m*g"], {"rho": 1.16, "V": 6 * 6 * 8, "g": 9.81})),
      {"m": 334.1, "W": 3277}, tol=0.002),
    P("1-16", "height where weight drops 1 % (g = a − bz)", "UEE.user-equations",
      lambda: {"z": solve(["a - b*z = 0.99*a"], {"a": 9.807, "b": 3.32e-6})["z"]}, {"z": 29539}, tol=0.001),
    P("1-17E", "astronaut on the moon: spring vs beam scale", "units",
      lambda: {"spring_lbf": to(si("150 lbm") * si("5.48 ft/s2"), "lbf"), "beam_lbf": 150.0},
      {"spring_lbf": 25.5, "beam_lbf": 150}, tol=0.003),
    P("1-18", "net force at 6 g", "UEE.user-equations", lambda: {"F": solve(["F = m*n*g"], {"m": 90, "n": 6, "g": 9.81})["F"]},
      ref=lambda: {"F": 90 * 6 * 9.81}),
    P("1-19", "acceleration of a thrown rock", "UEE.user-equations",
      lambda: {"a": solve(["F - m*g = m*a"], {"F": 150, "m": 5, "g": 9.79})["a"]}, ref=lambda: {"a": (150 - 5 * 9.79) / 5}),
    P("1-20", "1-19 with equation software", "UEE.user-equations",
      lambda: {"a": solve(["F - m*g = m*a"], {"F": 150, "m": 5, "g": 9.79})["a"]}, ref=lambda: {"a": 20.21}, tol=0.001),
    P("1-21", "weight reduction at 13 000 m", "UEE.user-equations",
      lambda: {"pct": solve(["pct = 100*(g0 - g1)/g0"], {"g0": 9.807, "g1": 9.767})["pct"]}, ref=lambda: {"pct": 100 * 0.04 / 9.807}),
    P("1-28", "positive root of 2x³ − 10x^0.5 − 3x = −3", "UEE.user-equations",
      lambda: {"x": solve(["2*x**3 - 10*x**0.5 - 3*x = -3"], {}, bounds={"x": (1.0, 5.0)})["x"]},
      ref=lambda: {"x": optimize.brentq(lambda x: 2 * x ** 3 - 10 * x ** 0.5 - 3 * x + 3, 1.0, 5.0, xtol=1e-14)},
      note="a second positive root exists near x ≈ 0.1; the bracketed one is reported"),
    P("1-29", "x³ − y² = 7.75, 3xy + y = 3.5", "UEE.user-equations",
      lambda: (lambda r: {"x": r["x"], "y": r["y"]})(solve(["x**3 - y**2 = 7.75", "3*x*y + y = 3.5"], {}, bounds={"x": (0, 10), "y": (0, 10)})),
      ref=lambda: dict(zip("xy", _fs(lambda v: [v[0] ** 3 - v[1] ** 2 - 7.75, 3 * v[0] * v[1] + v[1] - 3.5], [2.5, 1])))),
    P("1-30", "three nonlinear equations (set 1)", "UEE.user-equations",
      lambda: (lambda r: {k: r[k] for k in "xyz"})(solve(["2*x - y + z = 5", "3*x**2 + 2*y = z + 2", "x*y + 2*z = 8"], {},
                                                          bounds={"x": (0, 10), "y": (-10, 10), "z": (0, 10)})),
      ref=lambda: dict(zip("xyz", _fs(lambda v: [2 * v[0] - v[1] + v[2] - 5, 3 * v[0] ** 2 + 2 * v[1] - v[2] - 2,
                                                 v[0] * v[1] + 2 * v[2] - 8], [1, 1, 2])))),
    P("1-31", "three nonlinear equations (set 2)", "UEE.user-equations",
      lambda: (lambda r: {k: r[k] for k in "xyz"})(solve(["x**2*y - z = 1", "x - 3*y**0.5 + x*z = -2", "x + y - z = 2"], {},
                                                          bounds={"x": (0, 10), "y": (0.01, 10), "z": (-5, 5)})),
      ref=lambda: dict(zip("xyz", _fs(lambda v: [v[0] ** 2 * v[1] - v[2] - 1, v[0] - 3 * abs(v[1]) ** 0.5 + v[0] * v[2] + 2,
                                                 v[0] + v[1] - v[2] - 2], [1.2, 0.8, 0.2])))),
    P("1-32", "weight of 80 kg at three elevations", "UEE.user-equations",
      lambda: {f"W_{z}": solve(["W = m*(a - b*z)"], {"m": 80, "a": 9.807, "b": 3.32e-6, "z": z})["W"] for z in (0, 1610, 8848)},
      ref=lambda: {f"W_{z}": 80 * (9.807 - 3.32e-6 * z) for z in (0, 1610, 8848)}),
    P("1-33", "which steak is the better buy ($/kg)", "units",
      lambda: (lambda a, b: {"usd_kg_12oz": a, "usd_kg_320g": b, "better": "320 g" if b < a else "12 oz"})(
          3.15 / si("12 oz"), 2.80 / 0.320),
      ref=lambda: {"usd_kg_12oz": 3.15 / (0.75 * 0.45359237), "usd_kg_320g": 8.75, "better": "320 g"}),
    P("1-34", "jet thrust in N and kgf", "units", lambda: {"N": si("85000 lbf"), "kgf": si("85000 lbf") / 9.80665},
      ref=lambda: {"N": 85000 * 4.4482216, "kgf": 85000 * 0.45359237}),
    *[ART(i, "inventory artefact", "chapter body text captured as a problem number (no problem statement)")
      for i in ("1-1", "1-2", "1-5")],
]
