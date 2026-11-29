"""Minimal, dependency-free unit system (SI <-> US Customary).

Every quantity is converted to SI base (kg, m, s, K, mol) for computation.
Dimensions are tracked as exponent tuples (M, L, T, Theta) so that
dimensional consistency can be verified.

Usage:
    si("5.8 psi")          -> 39989.9 (Pa)
    si("0.2 ft3/s")        -> 0.005663 (m3/s)
    to(39989.9, "kPa")     -> 39.99
    Q("62.42 lbm/ft3").dim -> (1,-3,0,0)
"""
from __future__ import annotations
import math
import re

g0 = 9.80665  # standard gravity, m/s2

# name: (factor_to_SI, (M, L, T, Theta))
_U: dict[str, tuple[float, tuple[int, int, int, int]]] = {}


def _def(names, factor, dim):
    for n in names.split():
        _U[n] = (factor, dim)


M_, L_, T_, K_ = (1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)
ONE = (0, 0, 0, 0)
# length
_def("m", 1.0, L_); _def("km", 1e3, L_); _def("cm", 1e-2, L_); _def("mm", 1e-3, L_)
_def("um micron", 1e-6, L_); _def("nm", 1e-9, L_)
_def("ft", 0.3048, L_); _def("in", 0.0254, L_); _def("yd", 0.9144, L_); _def("mi mile", 1609.344, L_)
# mass
_def("kg", 1.0, M_); _def("g", 1e-3, M_); _def("mg", 1e-6, M_); _def("t tonne", 1e3, M_)
_def("lbm lb", 0.45359237, M_); _def("slug", 14.593903, M_); _def("oz", 0.028349523, M_)
# time
_def("s sec", 1.0, T_); _def("min", 60.0, T_); _def("h hr", 3600.0, T_); _def("day", 86400.0, T_)
_def("ms", 1e-3, T_)
# temperature differences / absolute (K, R). degC/degF handled specially.
_def("K", 1.0, K_); _def("R", 5.0 / 9.0, K_)
_def("dK", 1.0, K_); _def("dC", 1.0, K_); _def("dF", 5.0 / 9.0, K_)
# force
F_ = (1, 1, -2, 0)
_def("N", 1.0, F_); _def("kN", 1e3, F_); _def("MN", 1e6, F_); _def("dyne", 1e-5, F_)
_def("lbf", 4.4482216152605, F_); _def("kgf", g0, F_); _def("kip", 4448.2216152605, F_)
# pressure
P_ = (1, -1, -2, 0)
_def("Pa", 1.0, P_); _def("kPa", 1e3, P_); _def("MPa", 1e6, P_); _def("GPa", 1e9, P_)
_def("bar", 1e5, P_); _def("mbar", 100.0, P_); _def("atm", 101325.0, P_)
_def("psi psia psig", 6894.757293168, P_); _def("ksi", 6894757.293168, P_)
_def("mmHg torr", 133.322387415, P_); _def("inHg", 3386.38815789, P_)
_def("inH2O", 249.08891, P_); _def("mH2O", 9806.65, P_)
# energy / power
E_ = (1, 2, -2, 0); W_ = (1, 2, -3, 0)
_def("J", 1.0, E_); _def("kJ", 1e3, E_); _def("MJ", 1e6, E_); _def("Btu", 1055.05585, E_)
_def("cal", 4.1868, E_); _def("kWh", 3.6e6, E_)
_def("W", 1.0, W_); _def("kW", 1e3, W_); _def("MW", 1e6, W_); _def("hp", 745.69987, W_)
# volume
V_ = (0, 3, 0, 0)
_def("L liter", 1e-3, V_); _def("mL", 1e-6, V_); _def("gal", 3.785411784e-3, V_)
_def("ft3cu", 0.0283168466, V_)
# angles / dimensionless
_def("rad", 1.0, ONE); _def("deg", math.pi / 180.0, ONE); _def("percent %", 0.01, ONE)
_def("rev", 2 * math.pi, ONE); _def("rpm", 2 * math.pi / 60.0, (0, 0, -1, 0))
_def("Hz", 1.0, (0, 0, -1, 0))
# viscosity
_def("P poise", 0.1, (1, -1, -1, 0)); _def("cP", 1e-3, (1, -1, -1, 0))
_def("St stokes", 1e-4, (0, 2, -1, 0)); _def("cSt", 1e-6, (0, 2, -1, 0))
# flow
_def("gpm", 3.785411784e-3 / 60.0, (0, 3, -1, 0)); _def("cfm", 0.0283168466 / 60.0, (0, 3, -1, 0))
_def("cfs", 0.0283168466, (0, 3, -1, 0)); _def("mph", 0.44704, (0, 1, -1, 0))
_def("knot", 0.514444, (0, 1, -1, 0))
_def("ha", 1e4, (0, 2, 0, 0)); _def("acre", 4046.8564224, (0, 2, 0, 0))
_def("mol", 1.0, ONE); _def("kmol", 1e3, ONE)

_TOKEN = re.compile(r"([A-Za-z%]+[A-Za-z0-9]*?)(\^?-?\d+)?$")


def _dim_mul(a, b, p=1):
    return tuple(x + p * y for x, y in zip(a, b))


def parse_unit(expr: str):
    """Return (factor_to_SI, dim) for a unit expression.

    Accepts '*', '·', '.', ' ' as multiplication, '/' as division (everything
    after the first '/' is in the denominator unless parenthesised the same
    way textbooks write 'kg/m·s'), and exponents as 'm3', 'm^3', 's-1'.
    """
    expr = expr.strip()
    if expr in ("", "-", "1"):
        return 1.0, ONE
    expr = expr.replace("·", "*").replace("⋅", "*").replace("²", "2").replace("³", "3")
    expr = expr.replace("°C", "dC").replace("°F", "dF").replace("°", "deg")
    num, *dens = expr.split("/")
    factor, dim = 1.0, ONE
    parts = [(num, 1)] + [(d, -1) for d in dens]
    for text, sgn in parts:
        for tok in re.split(r"[*\s]+", text.strip("() ")):
            if not tok or tok == "1":
                continue
            f, d = _parse_token(tok)
            factor *= f ** sgn
            dim = _dim_mul(dim, d, sgn)
    return factor, dim


def _parse_token(tok):
    if tok in _U:
        return _U[tok]
    m = re.match(r"^([A-Za-z%]+?)\^?(-?\d+)$", tok)
    if m and m.group(1) in _U:
        f, d = _U[m.group(1)]
        p = int(m.group(2))
        return f ** p, tuple(p * x for x in d)
    raise ValueError(f"Unknown unit token: {tok!r}")


class Q:
    """A physical quantity stored in SI."""

    __slots__ = ("v", "dim")

    def __init__(self, value, unit: str | None = None):
        if isinstance(value, Q):
            self.v, self.dim = value.v, value.dim
            return
        if isinstance(value, str) and unit is None:
            value, unit = _split(value)
        unit = unit or ""
        if unit.strip() in ("degC", "C", "°C"):
            self.v, self.dim = float(value) + 273.15, K_
            return
        if unit.strip() in ("degF", "F", "°F"):
            self.v, self.dim = (float(value) + 459.67) * 5.0 / 9.0, K_
            return
        f, d = parse_unit(unit)
        self.v, self.dim = float(value) * f, d

    def to(self, unit):
        return to(self.v, unit)

    def __float__(self):
        return self.v

    def __repr__(self):
        return f"Q({self.v:.6g} SI, dim={self.dim})"


def _split(s: str):
    s = s.strip().replace(",", "")
    m = re.match(r"^\s*([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*(.*)$", s)
    if not m:
        raise ValueError(f"Cannot parse quantity {s!r}")
    return float(m.group(1)), m.group(2)


def si(x, expect_dim=None):
    """Convert a number (assumed SI), Q, or 'value unit' string to an SI float."""
    if x is None:
        return None
    if isinstance(x, (int, float)):
        return float(x)
    q = Q(x)
    if expect_dim is not None and q.dim != expect_dim:
        raise ValueError(f"Dimension mismatch for {x!r}: got {q.dim}, expected {expect_dim}")
    return q.v


def to(value_si: float, unit: str) -> float:
    unit = unit.strip()
    if unit in ("degC", "°C", "C"):
        return value_si - 273.15
    if unit in ("degF", "°F", "F"):
        return value_si * 9.0 / 5.0 - 459.67
    f, _ = parse_unit(unit)
    return value_si / f


def dim_of(unit: str):
    return parse_unit(unit)[1]


# Preferred display units for the two unit systems
DISPLAY = {
    "SI": {"length": "m", "pressure": "kPa", "flow": "m3/s", "force": "kN", "power": "kW",
           "velocity": "m/s", "density": "kg/m3", "viscosity": "kg/m*s", "mass_flow": "kg/s"},
    "US": {"length": "ft", "pressure": "psi", "flow": "ft3/s", "force": "lbf", "power": "hp",
           "velocity": "ft/s", "density": "lbm/ft3", "viscosity": "lbm/ft*s", "mass_flow": "lbm/s"},
}
