"""Fluid property SSOT (single source of truth).

Water: Cengel & Cimbala Table A-3 (saturated water, 0.01-100 °C).
Air:   Cengel & Cimbala Table A-9 (air at 1 atm).
Ideal gases: R, k (Table A-1/A-2 values).
Pipe roughness: Table 8-2.  Manning n: Table 13-1 (representative values).
Minor loss coefficients: Table 8-4 (representative values).
Interpolation: linear (as in textbook practice).
"""
from __future__ import annotations
import bisect
import math
from .units import si

# T(°C): (Psat kPa, rho kg/m3, mu kg/m·s, sigma N/m)
WATER = {
    0.01: (0.6113, 999.8, 1.792e-3, 0.0757), 5: (0.8721, 999.9, 1.519e-3, 0.0749),
    10: (1.2276, 999.7, 1.307e-3, 0.0742), 15: (1.7051, 999.1, 1.138e-3, 0.0735),
    20: (2.339, 998.0, 1.002e-3, 0.0727), 25: (3.169, 997.0, 0.891e-3, 0.0720),
    30: (4.246, 996.0, 0.798e-3, 0.0712), 35: (5.628, 994.0, 0.720e-3, 0.0704),
    40: (7.384, 992.1, 0.653e-3, 0.0696), 45: (9.593, 990.1, 0.596e-3, 0.0688),
    50: (12.35, 988.1, 0.547e-3, 0.0679), 55: (15.76, 985.2, 0.504e-3, 0.0671),
    60: (19.94, 983.3, 0.467e-3, 0.0662), 65: (25.03, 980.4, 0.433e-3, 0.0654),
    70: (31.19, 977.5, 0.404e-3, 0.0645), 75: (38.58, 974.7, 0.378e-3, 0.0636),
    80: (47.39, 971.8, 0.355e-3, 0.0627), 85: (57.83, 968.1, 0.333e-3, 0.0617),
    90: (70.14, 965.3, 0.315e-3, 0.0608), 95: (84.55, 961.5, 0.297e-3, 0.0599),
    100: (101.33, 957.9, 0.282e-3, 0.0589),
}
# T(°C): (rho kg/m3, mu kg/m·s)  air at 1 atm
AIR = {
    -50: (1.582, 1.474e-5), -40: (1.514, 1.527e-5), -30: (1.451, 1.579e-5),
    -20: (1.394, 1.630e-5), -10: (1.341, 1.680e-5), 0: (1.292, 1.729e-5),
    5: (1.269, 1.754e-5), 10: (1.246, 1.778e-5), 15: (1.225, 1.802e-5),
    20: (1.204, 1.825e-5), 25: (1.184, 1.849e-5), 30: (1.164, 1.872e-5),
    35: (1.145, 1.895e-5), 40: (1.127, 1.918e-5), 50: (1.092, 1.963e-5),
    60: (1.059, 2.008e-5), 70: (1.028, 2.052e-5), 80: (0.9994, 2.096e-5),
    90: (0.9718, 2.139e-5), 100: (0.9458, 2.181e-5), 120: (0.8977, 2.264e-5),
    140: (0.8542, 2.345e-5), 160: (0.8148, 2.420e-5), 180: (0.7788, 2.504e-5),
    200: (0.7459, 2.577e-5),
}
# gas: (R J/kg·K, k)
GASES = {
    "air": (287.0, 1.4), "helium": (2077.0, 1.667), "argon": (208.1, 1.667),
    "co2": (188.9, 1.289), "nitrogen": (296.8, 1.4), "oxygen": (259.8, 1.395),
    "hydrogen": (4124.0, 1.405), "methane": (518.2, 1.299), "steam": (461.5, 1.327),
    "combustion": (287.0, 1.33),
}
# common liquids at ~20 °C: (rho, mu)
LIQUIDS = {
    "water": (998.0, 1.002e-3), "seawater": (1025.0, 1.08e-3), "mercury": (13600.0, 1.53e-3),
    "glycerin": (1260.0, 1.49), "engine_oil": (888.0, 0.800), "gasoline": (750.0, 2.9e-4),
    "ethanol": (789.0, 1.2e-3), "methanol": (788.4, 5.857e-4), "kerosene": (820.0, 1.64e-3),
}
# absolute roughness, m (Table 8-2)
ROUGHNESS = {
    "glass": 0.0, "plastic": 0.0, "pvc": 0.0, "drawn_tubing": 1.5e-6, "copper": 1.5e-6,
    "brass": 1.5e-6, "stainless_steel": 2e-6, "commercial_steel": 4.5e-5, "wrought_iron": 4.5e-5,
    "galvanized_iron": 1.5e-4, "cast_iron": 2.6e-4, "asphalted_cast_iron": 1.2e-4,
    "concrete": 1.0e-3, "riveted_steel": 3.0e-3, "wood_stave": 5.0e-4, "rubber": 1e-5,
}
# Manning n (Table 13-1 representative)
MANNING_N = {
    "glass": 0.010, "brass": 0.011, "steel_smooth": 0.012, "steel_painted": 0.014,
    "riveted": 0.015, "cast_iron": 0.013, "concrete_finished": 0.012,
    "concrete_unfinished": 0.014, "planed_wood": 0.012, "clay_tile": 0.014, "brickwork": 0.015,
    "asphalt": 0.016, "corrugated_metal": 0.022, "rubble_masonry": 0.025,
    "earth_clean": 0.022, "earth_gravelly": 0.025, "earth_weedy": 0.030, "earth_stony": 0.035,
    "natural_clean_straight": 0.030, "natural_sluggish": 0.040, "mountain_streams": 0.050,
    "floodplain_pasture": 0.035, "floodplain_light_brush": 0.050, "floodplain_heavy_brush": 0.075,
    "floodplain_trees": 0.15,
}
# Minor loss coefficients K_L (Table 8-4 representative)
K_MINOR = {
    "entrance_reentrant": 0.80, "entrance_sharp": 0.50, "entrance_slightly_rounded": 0.12,
    "entrance_well_rounded": 0.03, "exit": 1.0, "exit_turbulent": 1.05,
    "elbow90_flanged_smooth": 0.3, "elbow90_threaded": 0.9, "elbow90_mitered": 1.1,
    "elbow45_threaded": 0.4, "elbow45_flanged": 0.2, "return_bend_flanged": 0.2,
    "return_bend_threaded": 1.5, "tee_line_flanged": 0.2, "tee_line_threaded": 0.9,
    "tee_branch_flanged": 1.0, "tee_branch_threaded": 2.0, "union_threaded": 0.08,
    "globe_valve_open": 10.0, "angle_valve_open": 5.0, "ball_valve_open": 0.05,
    "gate_valve_open": 0.2, "gate_valve_1/4": 0.3, "gate_valve_1/2": 2.1, "gate_valve_3/4": 17.0,
    "swing_check_valve": 2.0,
}

g_std = 9.81  # textbook value used in worked examples


def _interp(table: dict, T: float, col=None):
    keys = sorted(table)
    if T <= keys[0]:
        lo = hi = keys[0]
    elif T >= keys[-1]:
        lo = hi = keys[-1]
    else:
        i = bisect.bisect_left(keys, T)
        lo, hi = keys[i - 1], keys[i]
    a, b = table[lo], table[hi]
    if lo == hi:
        return a if col is None else a[col]
    w = (T - lo) / (hi - lo)
    vals = tuple(x + w * (y - x) for x, y in zip(a, b))
    return vals if col is None else vals[col]


def water(T=20.0):
    """Saturated liquid water properties at T (°C or 'xx degF' string).

    Returns dict(rho, mu, nu, Psat (Pa), sigma, gamma)."""
    if isinstance(T, str):
        T = si(T) - 273.15
    Psat, rho, mu, sig = _interp(WATER, T)
    return {"rho": rho, "mu": mu, "nu": mu / rho, "Psat": Psat * 1e3, "sigma": sig,
            "gamma": rho * g_std, "T": T}


def air(T=20.0, P=101325.0):
    """Air properties; density scaled from 1-atm table by ideal-gas law."""
    if isinstance(T, str):
        T = si(T) - 273.15
    P = si(P)
    rho, mu = _interp(AIR, T)
    rho *= P / 101325.0
    return {"rho": rho, "mu": mu, "nu": mu / rho, "T": T}


def gas(name="air"):
    R, k = GASES[name.lower()]
    return {"R": R, "k": k, "cp": k * R / (k - 1), "cv": R / (k - 1)}


def fluid(name: str, T=20.0):
    n = name.lower()
    if n == "water":
        return water(T)
    if n == "air":
        return air(T)
    rho, mu = LIQUIDS[n]
    return {"rho": rho, "mu": mu, "nu": mu / rho}


def water_T_from_Psat(Psat):
    """Saturation temperature (°C) for a given vapour pressure (inverse of Table A-3, linear interp.)."""
    P = si(Psat) / 1e3
    keys = sorted(WATER)
    ps = [WATER[k][0] for k in keys]
    if not ps[0] <= P <= ps[-1]:
        raise ValueError("Psat outside 0.01–100 °C table range")
    for (t0, p0), (t1, p1) in zip(zip(keys, ps), zip(keys[1:], ps[1:])):
        if p0 <= P <= p1:
            return t0 + (P - p0) * (t1 - t0) / (p1 - p0)


SURFACE_TENSION = {  # N/m at 20 °C (Table 2-4)
    "water": 0.073, "mercury": 0.440, "kerosene": 0.028, "soap_solution": 0.025, "ethyl_alcohol": 0.023,
    "glycerin": 0.063, "sae30_oil": 0.035, "blood": 0.058,
}
BETA_WATER = {15: 0.151e-3, 20: 0.207e-3, 25: 0.257e-3, 30: 0.303e-3, 40: 0.385e-3, 50: 0.457e-3,
              60: 0.523e-3, 70: 0.585e-3, 80: 0.643e-3, 90: 0.698e-3, 100: 0.752e-3}  # 1/K (Table A-3)


def std_atmosphere(z):
    """ISA standard atmosphere (0–20 km): T [K], P [Pa], rho [kg/m3] at geometric altitude z."""
    z = si(z)
    g, R = 9.80665, 287.05
    if z <= 11000:
        T = 288.15 - 0.0065 * z
        P = 101325.0 * (T / 288.15) ** (g / (R * 0.0065))
    else:
        T = 216.65
        P = 22632.06 * math.exp(-g * (z - 11000) / (R * T))
    return {"T": T, "P": P, "rho": P / (R * T)}


# Unused engine oil (Cengel Table A-7 style values): T °C -> (rho, mu)
ENGINE_OIL = {0: (899.0, 3.814), 20: (888.1, 0.8374), 40: (876.1, 0.2177), 60: (864.0, 0.07399),
              80: (852.0, 0.03232), 100: (840.0, 0.01718)}


def engine_oil(T=20.0):
    rho, mu = _interp(ENGINE_OIL, si(T) - 273.15 if isinstance(T, str) else T)
    return {"rho": rho, "mu": mu, "nu": mu / rho}
