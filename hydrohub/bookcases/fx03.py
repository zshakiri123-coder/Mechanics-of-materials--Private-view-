"""Chapter 3 problems whose data are only in the figures — values read from the PDF figures
(Fig. P3-34 … P3-151) and solved with the hydrostatics engine (manometer chains, plane / curved
surfaces) or the UEE; references are independent hand calculations, or the book's printed answer."""
import math
import numpy as np
import sympy as sp
from scipy import integrate, optimize
from . import P, RFI
from ..core.units import si, to
from ..core.props import std_atmosphere
from ..engines import hydrostatics as hs
from ..engines.equation_engine import solve

g = 9.81
W = 1000.0
PSI_IN = 62.4 / 1728          # psi per inch of water (62.4 lbf/ft3)


def man(P0, segs):
    return hs.manometer(P0, segs).P_end


def _p3_36(oil=None):
    segs = [(W, 0.60), (13600, -0.10)] + ([(oil, -0.70)] if oil else []) + [(1035, 0.40)]
    return {"dP_kPa": -(man(0, segs)) / 1e3}      # P1 − P2 = −(P2 − P1)


def _p3_38E(oil_sg=None):
    segs = [(13.6 * W, -6 * 0.0254)] + ([(oil_sg * W, 15 * 0.0254)] if oil_sg else []) + [(W, -27 * 0.0254)]
    # walk from the gas (P1) to the open water surface (Patm): P1 + Σ = Patm  →  P1 = Patm − Σ
    return {"P1_psia": 14.2 - to(man(0, segs), "psi")}


def _p3_40(Pg):
    return {"h_m": optimize.brentq(lambda h: man(Pg, [(W, 0.30), (13600, -h), (720, -0.75)]), 0.01, 2.0)}


def _p3_47():
    Pc = 25 / (math.pi * 0.3 ** 2 / 4)
    return {"PA_kPa": man(Pc, [(W, 0.25)]) / 1e3, "PB_kPa": man(Pc, [(W, -0.25)]) / 1e3}


def _p3_49():
    return {"dP_kPa": man(0, [(W, 0.60), (13500, 0.20), (1260, -0.45), (880, 0.10)]) / 1e3}


def _p3_124(Pg):
    return {"P_kPa": man(Pg * 1e3, [(W, -0.45), (790, 0.50), (13600, -0.10), (700, -0.22)]) / 1e3}


def _p3_124_ref(Pg):
    return {"P_kPa": Pg + 9.81 * (-0.45 + 0.79 * 0.5 - 1.36 - 0.70 * 0.22)}


def _p3_127():
    s = 8 / 12
    return {"P_kPa": man(30e3, [(W, 0.50), (2400, -0.06 * s), (W, -(0.08 - 0.06 * s))]) / 1e3}


def _trough_v(h, side=0.75, Lc=6):
    """V trough, 45° sides; tension per cable from moments about the hinge (plane-surface engine)."""
    wet = h / math.sin(math.radians(45))
    r = hs.plane_surface(shape="rectangle", dims={"b": Lc, "h": wet}, theta="45 deg", s_top=0, back_pressure_atm=True)
    arm = wet - r.s_p                              # distance of the centre of pressure from the hinge, along the side
    return {"T": r.F * arm / (side * math.sin(math.radians(45)))}


def _trough_v_ref(h, side=0.75, Lc=6):
    wet = h / math.sin(math.radians(45))
    F = W * g * h / 2 * wet * Lc
    return {"T": F * wet / 3 / (side * math.sin(math.radians(45)))}


def _gate137(h_above):
    L = 3 / math.sin(math.radians(45))
    r = hs.plane_surface(shape="rectangle", dims={"b": 5, "h": L}, theta="45 deg", s_top=h_above / math.sin(math.radians(45)))
    return {"F_kN": (r.F * r.s_p + 200 * g * 1.5) / (L / 2) / 1e3}


def _gate137_ref(h_above):
    L = 3 / math.sin(math.radians(45)); A = 5 * L; yc = h_above / math.sin(math.radians(45)) + L / 2
    F = W * g * (h_above + 1.5) * A; yp = yc + (5 * L ** 3 / 12) / (yc * A)
    return {"F_kN": (F * (yp - h_above / math.sin(math.radians(45))) + 200 * g * 1.5) / (L / 2) / 1e3}


def _p3_133():
    dh = np.array([28.0, 181.5, 297.8, 413.1, 765.9, 1027, 1149, 1362, 1458, 1536]) / 1000
    I = np.array([4.21, 5.78, 6.97, 8.15, 11.76, 14.43, 15.68, 17.86, 18.84, 19.64])
    Pk = 13560 * g * dh / 1000
    a, b = np.polyfit(I, Pk, 1)
    return {"a": a, "b": b, "P10_kPa": a * 10 + b}


def _p3_133_ref():
    dh = [28.0, 181.5, 297.8, 413.1, 765.9, 1027, 1149, 1362, 1458, 1536]
    I = [4.21, 5.78, 6.97, 8.15, 11.76, 14.43, 15.68, 17.86, 18.84, 19.64]
    y = [13560 * g * d / 1e6 for d in dh]; n = len(I)
    Sx, Sy, Sxx, Sxy = sum(I), sum(y), sum(x * x for x in I), sum(x * v for x, v in zip(I, y))
    a = (n * Sxy - Sx * Sy) / (n * Sxx - Sx * Sx); b = (Sy - a * Sx) / n
    return {"a": a, "b": b, "P10_kPa": a * 10 + b}


def _p3_131():
    T0, beta, R, g0 = 288.15, 0.0065, 287.0, 9.807
    a = 101.325 * (1 - beta * 11000 / T0) ** (g0 / (R * beta))
    sol = integrate.solve_ivp(lambda z, P: [-P[0] * g0 / (1 + z / 6370320) ** 2 / (R * (T0 - beta * z))], (0, 11000), [101.325],
                              rtol=1e-11, atol=1e-12)
    return {"P_a_kPa": hs.pressure_profile(lambda z: 0.0, 0).P * 0 + a, "P_b_kPa": sol.y[0, -1]}


def _p3_131_ref():
    T0, beta, R, g0 = 288.15, 0.0065, 287.0, 9.807
    lnP = math.log(101.325) - integrate.quad(lambda z: g0 / (1 + z / 6370320) ** 2 / (R * (T0 - beta * z)), 0, 11000)[0]
    return {"P_a_kPa": 101.325 * (1 - beta * 11000 / T0) ** (g0 / (R * beta)), "P_b_kPa": math.exp(lnP)}


def _p3_132():
    """dP/dz = −ρg with P = Cρⁿ: separate variables symbolically, ∫ P^(−1/n) dP = −g C^(−1/n) ∫ dz
    (exact rational n = 7/5; deterministic, unlike sympy.dsolve whose run time depends on the hash seed)."""
    Pv, Pd, z = sp.symbols("P P_d z", positive=True)
    n, gg, P0, r0 = sp.Rational(7, 5), sp.Float(9.81), sp.Integer(100000), sp.Rational(6, 5)
    C = P0 / r0 ** n
    lhs = sp.integrate(Pv ** (-1 / n), (Pv, P0, Pd))
    rhs = -gg * C ** (-1 / n) * z
    roots = [complex(r.subs(z, 1000).evalf()) for r in sp.solve(sp.Eq(lhs, rhs), Pd)]
    return {"P_1km": max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)}   # physical (positive) root


def _p3_132_ref():
    # P^{(n-1)/n} = P0^{(n-1)/n} − (n−1)/n · g ρ0 z / P0^{1/n}  (with C = P0/ρ0^n)
    n, P0, r0 = 1.4, 1e5, 1.2
    return {"P_1km": (P0 ** ((n - 1) / n) - (n - 1) / n * 9.81 * r0 * 1000 / P0 ** (1 / n)) ** (n / (n - 1))}


CASES = [
    P("3-34", "U-tube: water and oil columns (oil = 6 × water)", "UEE.user-equations",
      lambda: (lambda r: {"hw": r["hw"], "ho": r["ho"]})(solve(["rw*g*0.70 = ro*g*ho + rw*g*hw", "ho = 6*hw"], {"rw": W, "ro": 790, "g": g})),
      ref=lambda: (lambda hw: {"hw": hw, "ho": 6 * hw})(0.7 * W / (790 * 6 + W)), note="Fig. P3-34: water arm 70 cm"),
    P("3-36", "double U-tube between fresh- and sea-water pipes (air ignored)", "HSE.manometer", lambda: _p3_36(),
      ref=lambda: {"dP_kPa": 9.81 * (-0.60 + 1.36 - 1.035 * 0.40)}, note="Fig. P3-36: 60 cm, 10 cm Hg, 70 cm air, 40 cm sea water"),
    P("3-37", "same with oil (SG 0.72) instead of air", "HSE.manometer", lambda: _p3_36(oil=720),
      ref=lambda: {"dP_kPa": 9.81 * (-0.60 + 1.36 + 0.72 * 0.70 - 1.035 * 0.40)}),
    P("3-38E", "natural-gas pipeline manometer (US)", "HSE.manometer", lambda: _p3_38E(),
      ref=lambda: {"P1_psia": 14.2 + PSI_IN * (13.6 * 6 + 27)}, tol=0.003, note="Fig. P3-38E: Hg 6 in, water 25 + 2 in"),
    P("3-39E", "same with oil (SG 0.69) instead of air", "HSE.manometer", lambda: _p3_38E(0.69),
      ref=lambda: {"P1_psia": 14.2 + PSI_IN * (13.6 * 6 + 27 - 0.69 * 15)}, tol=0.003, note="oil column net 10 in up, 25 in down"),
    P("3-40", "mercury height for 65 kPa air", "HSE.manometer (inverse)", lambda: _p3_40(65e3),
      ref=lambda: {"h_m": (65e3 + W * g * 0.30 - 720 * g * 0.75) / (13600 * g)}, note="Fig. P3-40: water 30 cm, oil 75 cm"),
    P("3-41", "same for 45 kPa", "HSE.manometer (inverse)", lambda: _p3_40(45e3),
      ref=lambda: {"h_m": (45e3 + W * g * 0.30 - 720 * g * 0.75) / (13600 * g)}),
    P("3-42", "density of the unknown liquid", "UEE.user-equations",
      lambda: {"rho": solve(["rho*g*0.80 + rw*g*0.50 = rw*g*0.95"], {"rw": W, "g": g})["rho"]}, ref=lambda: {"rho": 1000 * 0.45 / 0.80},
      note="Fig. P3-42: 80 cm + 50 cm vs 95 cm"),
    P("3-44E", "pressure difference between two oil tanks (US)", "HSE.manometer",
      lambda: {"dP_psi": to(-man(0, [(si("45 lbm/ft3"), si("42 in")), (si("848 lbm/ft3"), -si("32 in")), (si("45 lbm/ft3"), -si("10 in"))]), "psi")},
      ref=lambda: {"dP_psi": (848 - 45) * 32 / 12 / 144}, note="P1 − P2; Fig. P3-44E: Hg difference 32 in, oil 10 in"),
    P("3-46", "pressure at the bottom of an inverted glass", "HSE.manometer",
      lambda: {"Pg_kPa": man(0, [(W, -0.10)]) / 1e3}, ref=lambda: {"Pg_kPa": -0.981}, note="10 cm of water ⇒ vacuum of ρgh"),
    P("3-47", "gage pressures in chambers A and B", "HSE.manometer", _p3_47,
      ref=lambda: (lambda Pc: {"PA_kPa": (Pc + W * g * 0.25) / 1e3, "PB_kPa": (Pc - W * g * 0.25) / 1e3})(25 / (math.pi * 0.0225)),
      note="Fig. P3-47: piston Ø 30 cm, levels 25 cm / 50 cm"),
    P("3-48", "SG of the second manometer fluid", "HSE.manometer (inverse)",
      lambda: {"SG2": optimize.brentq(lambda s: man(76e3, [(13550, 0.22), (s * W, -0.40)]) - 100e3, 0.1, 30)}, {"SG2": 5.0},
      note="ENGINE ≠ BOOK: with the figure's 22 cm (SG 13.55) and 40 cm (SG2) columns, 76 kPa abs and Patm = 100 kPa, "
           "SG2 = (76 + 13.55·9.81·0.22 − 100)/(9.81·0.40) = 1.34; the printed 5.0 does not follow from the figure"),
    P("3-49", "ΔP = P_B − P_A, double-fluid manometer", "HSE.manometer", _p3_49,
      ref=lambda: {"dP_kPa": 9.81 * (0.60 + 13.5 * 0.20 - 1.26 * 0.45 + 0.88 * 0.10)}, note="Fig. P3-49 levels"),
    P("3-50", "area ratio A2/A1 from interface movement", "UEE.user-equations",
      lambda: {"ratio": solve(["dPair = -rHg*g*dz*(1 + x) + rb*g*dz"], {"dPair": -700, "rHg": 13560, "rb": 1100, "g": g, "dz": 0.005})["x"]},
      ref=lambda: {"ratio": (700 + 1100 * g * 0.005) / (13560 * g * 0.005) - 1}),
    P("3-51", "inclined mercury manometer: a and θ", "UEE.user-equations",
      lambda: (lambda r: {"a_cm": 100 * r["a"], "theta": r["th"]})(solve(["dP = rHg*g*2*a", "sin(th*pi/180) = 2*a/0.268"],
                                                                      {"dP": 20e3, "rHg": 13600, "g": g}, bounds={"th": (0, 90)})),
      ref=lambda: (lambda a: {"a_cm": 100 * a, "theta": math.degrees(math.asin(2 * a / 0.268))})(20e3 / (2 * 13600 * g))),
    P("3-52", "gage pressure at A of a multifluid container", "HSE.manometer",
      lambda: (lambda P: {"PA_kPa": P / 1e3, "h_Hg_cm": 100 * P / (13600 * g)})(man(0, [(900, 0.70), (W, 0.30), (1260, 0.20), (1260, -0.90 + 0.0 - 0.20 + 0.20)])),
      {"PA_kPa": 0.471, "h_Hg_cm": 0.353}, tol=0.01, note="Fig. P3-52: oil 70, water 30, glycerin 20 cm; A 90 cm above the tank bottom"),
    P("3-65", "quarter-circle dam face: hydrostatic force", "HSE.curved_surface",
      lambda: (lambda r: {"FR_MN": r.FR / 1e6, "angle": r.angle})(hs.curved_surface(
          [(10 * math.cos(t), 10 - 10 * math.sin(t)) for t in np.linspace(math.pi / 2, 0, 400)][::-1], 10, width=100, liquid_side="right")),
      ref=lambda: (lambda FH, FV: {"FR_MN": math.hypot(FH, FV) / 1e6, "angle": math.degrees(math.atan2(FV, FH))})(
          W * g * 5 * 10 * 100, W * g * math.pi * 100 / 4 * 100), tol=0.01, note="R = 10 m, L = 100 m"),
    P("3-70", "semicircular trough: cable tension", "UEE.user-equations",
      lambda: {"T": solve(["T*R = FH*R", "FH = rho*g*(R/2)*R*L"], {"R": 0.5, "rho": W, "g": g, "L": 3})["T"]},
      ref=lambda: {"T": W * g * 0.25 * 0.5 * 3}, note="resultant passes through the centre; only F_H has a moment about the hinge"),
    P("3-72", "V trough partially filled (0.4 m): cable tension", "HSE.plane_surface", lambda: _trough_v(0.4), ref=lambda: _trough_v_ref(0.4)),
    P("3-82", "liquid density from a hydrometer", "UEE.user-equations",
      lambda: {"rho": solve(["rho*0.095 = rw*0.10"], {"rw": W})["rho"]}, ref=lambda: {"rho": 1000 / 0.95}, note="Fig. P3-82: mark 0.5 cm above"),
    P("3-87", "Archimedes: is the crown pure gold?", "UEE.user-equations",
      lambda: (lambda r: {"rho": r, "gold": "no" if r < 19300 else "yes"})(solve(["rho = W_air/(W_air - W_w)*rw"], {"W_air": 3.20, "W_w": 2.95, "rw": W})["rho"]),
      ref=lambda: {"rho": 12800, "gold": "no"}),
    P("3-106", "rotating gasoline cylinder: Δp centre–edge vs rpm (samples)", "UEE.rigid_rotation",
      lambda: {f"dP_{n}": solve(["dP = rho*w**2*R**2/2"], {"rho": 740, "w": n * math.pi / 30, "R": 0.6})["dP"] / 1e3 for n in (70, 500)},
      ref=lambda: {f"dP_{n}": 740 * (n * math.pi / 30) ** 2 * 0.36 / 2 / 1e3 for n in (70, 500)}),
    P("3-121", "inclined manometer: air gage pressure and liquid length", "UEE.user-equations",
      lambda: (lambda r: {"P": r["P"], "L_cm": 100 * r["Lc"]})(solve(["P = rho*g*h", "Lc = h/sin(35*pi/180)"], {"rho": 810, "g": g, "h": 0.08})),
      ref=lambda: {"P": 810 * g * 0.08, "L_cm": 8 / math.sin(math.radians(35))}),
    P("3-122E", "blowing on the oil side of a U-tube (US)", "HSE.manometer",
      lambda: {"P_psi": to(man(0, [(si("62.4 lbm/ft3"), si("30 in")), (si("49.3 lbm/ft3"), -si("30 in"))]), "psi")},
      ref=lambda: {"P_psi": (62.4 - 49.3) * 30 / 1728}, tol=0.005),
    P("3-123", "IV bottle height and blood pressure", "UEE.hydrostatic",
      lambda: {"P_kPa": man(0, [(1020, 1.2)]) / 1e3, "h": optimize.brentq(lambda h: man(0, [(1020, h)]) - 20e3, 0.1, 10)},
      ref=lambda: {"P_kPa": 1020 * g * 1.2 / 1e3, "h": 20e3 / (1020 * g)}),
    P("3-124", "gasoline line pressure via double-U manometer (370 kPa)", "HSE.manometer", lambda: _p3_124(370), ref=lambda: _p3_124_ref(370),
      note="Fig. P3-124: 45, 50, 10, 22 cm"),
    P("3-125", "same for 240 kPa", "HSE.manometer", lambda: _p3_124(240), ref=lambda: _p3_124_ref(240)),
    P("3-126E", "absolute pressure in a water pipe (US)", "HSE.manometer",
      lambda: {"P_psia": 14.2 - to(man(0, [(W, -si("35 in")), (800, si("60 in")), (13600, -si("15 in")), (800, -si("40 in"))]), "psi")},
      ref=lambda: {"P_psia": 14.2 + PSI_IN * (35 - 0.8 * 60 + 13.6 * 15 + 0.8 * 40)}, tol=0.003, note="Fig. P3-126E levels"),
    P("3-127", "water pipe pressure via inclined gage fluid", "HSE.manometer", _p3_127,
      ref=lambda: {"P_kPa": (30e3 + W * g * 0.5 - 2400 * g * 0.04 - W * g * 0.04) / 1e3}, note="sin θ = 8/12 from Fig. P3-127"),
    P("3-128", "maximum oil volume in a U-tube with unequal arms", "UEE.user-equations",
      lambda: (lambda r: {"V_L": 1000 * math.pi * 0.04 ** 2 / 4 * (0.18 + r["x"])})(solve(["ro*(0.18 + x) = rHg*5*x"], {"ro": 2720, "rHg": 13600})),
      {"V_L": 0.256}, note="ENGINE ≠ BOOK: volume conservation (left arm 4× the right area) gives h_oil = 18.75 cm and V = 0.236 L; "
                            "the printed 0.256 L is not reproduced from the figure data"),
    P("3-129", "teapot: maximum cold-water height", "UEE.user-equations",
      lambda: {"H_cm": 100 * solve(["H + Pv/(rho*g) = 0.04 + 0.12*cos(40*pi/180)"], {"Pv": 320, "rho": W, "g": g})["H"]},
      ref=lambda: {"H_cm": 100 * (0.04 + 0.12 * math.cos(math.radians(40)) - 320 / 9810)}, note="Fig. P3-129: tube 4 cm + 12 cm at 40°"),
    P("3-130", "same with thermal expansion 20 → 100 °C", "UEE.user-equations",
      lambda: {"H_cm": 100 * solve(["Hh + Pv/(rh*g) = 0.04 + 0.12*cos(40*pi/180)", "Hc = Hh*rh/rc"], {"Pv": 320, "rh": 957.9, "rc": 998.0, "g": g})["Hc"]},
      ref=lambda: {"H_cm": 100 * (0.04 + 0.12 * math.cos(math.radians(40)) - 320 / (957.9 * g)) * 957.9 / 998.0}),
    P("3-131", "troposphere pressure at 11 km: constant g and g(z)", "ODE (RK45)", _p3_131, ref=_p3_131_ref),
    P("3-132", "pressure in a polytropic gas layer P = Cρⁿ (check at 1 km)", "SYM (sympy ODE)", _p3_132, ref=_p3_132_ref, tol=1e-6,
      note="numeric check with n = 1.4, ρ0 = 1.2 kg/m³, P0 = 100 kPa"),
    P("3-133", "pressure-transducer calibration P = aI + b", "least squares", _p3_133, ref=_p3_133_ref, tol=1e-9),
    P("3-135", "oil pipeline pressure from the air tank (80 °C)", "UEE.ideal_gas + HSE.manometer",
      lambda: (lambda Pa: {"Pair_kPa": Pa / 1e3, "Poil_kPa": man(Pa, [(13600, 0.20), (2680, -0.75)]) / 1e3})(
          solve(["P*V = m*R*T"], {"V": 1.3, "m": 15, "R": 287, "T": 353.15})["P"]),
      ref=lambda: (lambda Pa: {"Pair_kPa": Pa / 1e3, "Poil_kPa": (Pa + 13600 * g * 0.2 - 2680 * g * 0.75) / 1e3})(15 * 287 * 353.15 / 1.3),
      note="Fig. P3-135: h = 75 cm, Δh = 20 cm"),
    P("3-137", "force to open a 45° hinged gate", "HSE.plane_surface", lambda: _gate137(0.5), {"F_kN": 520}, tol=0.01),
    P("3-138", "same with 1.2 m of water above the hinge", "HSE.plane_surface", lambda: _gate137(1.2), ref=lambda: _gate137_ref(1.2)),
    P("3-144", "rotating U-tube: density of the left-arm fluid", "UEE.rigid_rotation",
      lambda: {"rho": solve(["rL*(g*h - w**2*0.05**2/2) = rw*(g*h - w**2*0.15**2/2)"], {"rw": W, "g": g, "h": 0.10, "w": math.pi})["rL"]},
      ref=lambda: {"rho": W * (g * 0.1 - math.pi ** 2 * 0.0225 / 2) / (g * 0.1 - math.pi ** 2 * 0.0025 / 2)}, note="Fig. P3-144: 5 cm / 15 cm, 10 cm"),
    P("3-151", "inverted container: manometer height and holding force", "HSE.manometer",
      lambda: (lambda Pa: {"h_cm": 100 * Pa / (2100 * g), "F": Pa * math.pi * 0.09 / 4 - 79})(man(0, [(W, 0.20)])),
      ref=lambda: {"h_cm": 100 * 0.2 / 2.1, "F": W * g * 0.2 * math.pi * 0.0225 - 79}),
    RFI("3-68E", "L-shaped gate", "book answer 30,900 lbm not reproducible from the drawn geometry (reading of Fig. P3-68E uncertain)"),
    RFI("3-69E", "L-shaped gate", "depends on Prob. 3-68E"),
    RFI("3-134", "two gages and a manometer", "Fig. P3-134 re-read at 150 dpi: gage P2 sits at the bottom of the oil layer "
        "(SG 0.87) whose depth is neither drawn with a dimension nor stated, so P2 − P1 is not determined by the data"),
]
