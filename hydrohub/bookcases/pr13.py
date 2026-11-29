"""Chapter 13 end-of-chapter problems (open-channel flow).

Engine side: OCE section objects (Rect/Trap/Triangle/Circle/Parabolic), uniform_flow, specific_energy,
hydraulic_jump, bump, sluice_gate, weir, best_section, classify_profile.
Reference side: hand closed forms (wide-channel formulas, explicit geometry, cubic roots, bisection).
"""
import math
import numpy as np
from scipy import integrate, optimize
from . import P, RFI
from ..core.units import si, to
from ..core.props import water, MANNING_N as N
from ..engines import open_channel as oc
from ..engines.equation_engine import solve

g = 9.81
FT = 0.3048
gUS = 32.2


def _bis(f, a, b):
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b); fm = f(m)
        if fa * fm <= 0:
            b = m
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def _alt(q, E, sub):
    r = sorted(x.real for x in np.roots([1, -E, 0, q * q / (2 * g)]) if abs(x.imag) < 1e-9 and x.real > 0)
    return r[-1] if sub else r[0]


def _seg(theta):          # circular segment, theta = central angle
    return theta - math.sin(theta)


def _jump_ref(y1, V1):
    Fr1 = V1 / math.sqrt(g * y1)
    y2 = 0.5 * y1 * (-1 + math.sqrt(1 + 8 * Fr1 ** 2))
    V2 = V1 * y1 / y2
    hL = (y2 - y1) ** 3 / (4 * y1 * y2)
    E1 = y1 + V1 ** 2 / (2 * g)
    return {"y2": y2, "V2": V2, "Fr2": V2 / math.sqrt(g * y2), "hL": hL, "ratio": hL / E1}


def _jump_eng(b, Q, y1):
    r = oc.hydraulic_jump(oc.Rect(b), Q, y1)
    return {"y2": r.y2, "V2": r.V2, "Fr2": r.Fr2, "hL": r.hL, "ratio": r.dissipation_ratio}


def _sluice_drowned_ref(y1, a, y3, Cc=0.61):
    y2 = Cc * a
    def resid(q):
        yv = _bis(lambda y: y1 + q * q / (2 * g * y1 * y1) - y - q * q / (2 * g * y2 * y2), y2, y1)
        return yv * yv / 2 + q * q / (g * y2) - y3 * y3 / 2 - q * q / (g * y3)
    qf = y2 * math.sqrt(2 * g * (y1 - y2) / (1 - (y2 / y1) ** 2))
    return _bis(resid, 1e-4, qf * 0.999999)


def _sluice_free_ref(y1, a, Cc=0.61):
    y2 = Cc * a
    return y2 * math.sqrt(2 * g * (y1 - y2) / (1 - (y2 / y1) ** 2))


def _Qmanning(A, P, S, n):
    return A * (A / P) ** (2 / 3) * math.sqrt(S) / n


def _yn_ref(Afun, Pfun, Q, S, n, hi=50):
    return _bis(lambda y: _Qmanning(Afun(y), Pfun(y), S, n) - Q, 1e-6, hi)


def _trap(b, z):
    return (lambda y: (b + z * y) * y), (lambda y: b + 2 * y * math.sqrt(1 + z * z))


def _cls(yn, yc):
    return "steep" if yn < yc else ("mild" if yn > yc else "critical")


def _weir_sharp_ref(H, Pw, b):
    return (0.598 + 0.0897 * H / Pw) * 2 / 3 * b * math.sqrt(2 * g) * H ** 1.5


def _broad_q_ref(H, Pw):
    return 0.65 / math.sqrt(1 + H / Pw) * math.sqrt(g) * (2 / 3) ** 1.5 * H ** 1.5


# 13-54 geometry (b = 5 m, top 10 m at 2.2 m, n = 0.016, Q = 120 m³/s) → slope; 13-55 uses it at 2.4 m
_Z54 = 2.5 / 2.2
_A54, _P54 = _trap(5, _Z54)
_S54 = (120 * 0.016 / (_A54(2.2) * (_A54(2.2) / _P54(2.2)) ** (2 / 3))) ** 2


def _p13_55():
    sec = oc.Trap(5, z=_Z54)
    S = (120 / sec.conveyance(2.2, 0.016)) ** 2
    return {"Q": oc.uniform_flow(sec, S, 0.016, y=2.4).Q}


def _p13_85():
    q = optimize.brentq(lambda q: oc.hydraulic_jump(oc.Rect(1), q, 0.6).y2 - 3, 0.5, 50)
    r = oc.hydraulic_jump(oc.Rect(1), q, 0.6)
    return {"V1": q / 0.6, "Fr1": r.Fr1, "V2": r.V2, "Fr2": r.Fr2, "ratio": r.dissipation_ratio}


def _p13_85_ref():
    Fr1 = math.sqrt(((2 * 5 + 1) ** 2 - 1) / 8); V1 = Fr1 * math.sqrt(g * 0.6); V2 = V1 / 5
    return {"V1": V1, "Fr1": Fr1, "V2": V2, "Fr2": V2 / math.sqrt(g * 3),
            "ratio": (2.4 ** 3 / (4 * 0.6 * 3)) / (0.6 + V1 ** 2 / (2 * g))}


def _p13_101E():
    Pw = optimize.brentq(lambda P: oc.weir("sharp_rect", y1=si("5 ft"), Pw=P, b=si("10 ft")).Q - si("150 ft3/s"), 0.05, 1.5)
    return {"Pw_ft": to(Pw, "ft")}


def _p13_101E_ref():
    f = lambda Pw: (0.598 + 0.0897 * (5 - Pw) / Pw) * 2 / 3 * 10 * math.sqrt(2 * gUS) * (5 - Pw) ** 1.5 - 150
    return {"Pw_ft": _bis(f, 0.2, 4.9)}


def _p13_114():
    q = math.sqrt(g * 0.5 ** 3)
    H = optimize.brentq(lambda H: oc.weir("broad", H=H, Pw=0.8, b=1).Q - q, 0.01, 10)
    return {"q": q, "y1": H + 0.8}


def _p13_123():
    A = 1.0
    P = lambda th: oc.Triangle(theta=th).P(math.sqrt(A * math.tan(th)))   # A = y²/tanθ
    return {"theta_deg": math.degrees(optimize.minimize_scalar(P, bounds=(0.1, 1.5), method="bounded",
                                                                options={"xatol": 1e-10}).x)}


def _p13_127():
    S, n = 0.001, 0.014
    D = 1.0
    Qc = oc.uniform_flow(oc.Circle(D), S, n, y=D / 2).Q
    b = optimize.brentq(lambda b: oc.uniform_flow(oc.Rect(b), S, n, y=b).Q - Qc, 0.05, 5)
    return {"b/D": b / D}


def _p13_128():
    sec = oc.Parabolic(0.4, 0.5)
    return {"Q": integrate.quad(lambda y: sec.T(y) * math.sqrt(2 * g * (0.5 - y)), 0, 0.5)[0]}


def _p13_136(V3, y3=3.0):
    q = V3 * y3
    r = oc.hydraulic_jump(oc.Rect(1), q, y3)       # conjugate of the subcritical depth
    y2 = r.y2
    hj = oc.hydraulic_jump(oc.Rect(1), q, y2)
    return {"q": q, "y1": q / 1.25, "y2": y2, "ratio": hj.dissipation_ratio}


def _p13_136_ref(V3, y3=3.0):
    q = V3 * y3
    Fr3 = V3 / math.sqrt(g * y3)
    y2 = 0.5 * y3 * (-1 + math.sqrt(1 + 8 * Fr3 ** 2))
    return {"q": q, "y1": q / 1.25, "y2": y2, "ratio": _jump_ref(y2, q / y2)["ratio"]}


def _p13_138():
    q = oc.sluice_gate(5, 0.5).q
    yn = oc.uniform_flow(oc.Rect(1000), 0.004, N["concrete_finished"], Q=q * 1000).y   # wide channel
    r = oc.hydraulic_jump(oc.Rect(1), q, yn)
    return {"q": q, "yn": yn, "y2": r.y2, "V2": r.V2, "Fr2": r.Fr2}


def _p13_138_ref():
    q = _sluice_free_ref(5, 0.5)
    yn = (q * 0.012 / math.sqrt(0.004)) ** 0.6
    j = _jump_ref(yn, q / yn)
    return {"q": q, "yn": yn, "y2": j["y2"], "V2": j["V2"], "Fr2": j["Fr2"]}


WIDE_NOTE = "wide channel: R_h ≈ y; Rh ignores the 1000-m side walls to 0.1 %"


CASES = [
    P("13-13", "speed of small surface disturbance", "UEE.user-equations",
      lambda: {f"c_{y}": solve(["c0 = sqrt(g*y)"], {"g": g, "y": y})["c0"] for y in (0.1, 0.8)},
      ref=lambda: {f"c_{y}": math.sqrt(g * y) for y in (0.1, 0.8)}, note="independent of the fluid (oil gives the same)"),
    P("13-14", "laminar/turbulent & sub/supercritical (wide)", "OCE.specific_energy + props",
      lambda: {"Re": 2 * oc.Rect(1000).Rh(0.2) / water(20)["nu"], "Fr": oc.specific_energy(oc.Rect(1), 0.4, y=0.2).Fr},
      ref=lambda: {"Re": 2 * 0.2 / 1.004e-6, "Fr": 2 / math.sqrt(g * 0.2)}, tol=0.003),
    P("13-15", "partially full circular channel: Rh, Re", "OCE.Circle",
      lambda: {"Rh": oc.Circle(2).Rh(0.5), "Re": 2 * oc.Circle(2).Rh(0.5) / water(20)["nu"]},
      ref=lambda: (lambda th: (lambda Rh: {"Rh": Rh, "Re": 2 * Rh / 1.004e-6})(0.5 * _seg(th) / (th)))(2 * math.acos(0.5)),
      tol=0.003),
    P("13-17", "sheet flow on concrete: Froude number", "OCE.specific_energy",
      lambda: {"Fr": oc.specific_energy(oc.Rect(1), 0.026, y=0.02).Fr}, ref=lambda: {"Fr": 1.3 / math.sqrt(g * 0.02)}),
    P("13-18E", "laminar/turbulent & Fr (US)", "OCE.specific_energy + props",
      lambda: {"Re": si("6 ft/s") * si("0.5 ft") / water("70 degF")["nu"],
               "Fr": oc.specific_energy(oc.Rect(1), si("6 ft/s") * si("0.5 ft"), y=si("0.5 ft"), g=si("32.2 ft/s2")).Fr},
      ref=lambda: {"Re": 6 * 0.5 / 1.059e-5, "Fr": 6 / math.sqrt(gUS * 0.5)}, tol=0.01),
    P("13-19", "half-full 3-m circular channel: Rh, Re", "OCE.Circle",
      lambda: {"Rh": oc.Circle(3).Rh(1.5), "Re": 2.5 * oc.Circle(3).Rh(1.5) / water(10)["nu"]},
      ref=lambda: {"Rh": 0.75, "Re": 2.5 * 0.75 / 1.307e-6}, tol=0.003),
    P("13-20", "tsunami propagation speed (2 km depth)", "UEE.user-equations",
      lambda: {"c": solve(["c0 = sqrt(g*y)"], {"g": g, "y": 2000})["c0"]}, ref=lambda: {"c": math.sqrt(g * 2000)}),
    P("13-31", "velocity, regime and alternate depth", "OCE.specific_energy",
      lambda: (lambda r: {"V": r.V, "Fr": r.Fr, "y_alt": r.y_alt})(oc.specific_energy(oc.Rect(0.8), 0.7, y=0.25)),
      ref=lambda: (lambda q: {"V": 3.5, "Fr": 3.5 / math.sqrt(g * 0.25), "y_alt": _alt(q, 0.25 + 3.5 ** 2 / (2 * g), True)})(0.875)),
    P("13-32", "specific energy & regime", "OCE.specific_energy",
      lambda: (lambda r: {"E": r.E, "Fr": r.Fr})(oc.specific_energy(oc.Rect(1), 2.4, y=0.4)),
      ref=lambda: {"E": 0.4 + 36 / (2 * g), "Fr": 6 / math.sqrt(g * 0.4)}),
    P("13-33", "critical depth, alternate depth, E_min", "OCE.specific_energy + critical_depth",
      lambda: (lambda r, c: {"yc": c.yc, "y_alt": r.y_alt, "Emin": c.Ec})(oc.specific_energy(oc.Rect(1), 2.4, y=0.4),
                                                                         oc.critical_depth(oc.Rect(1), 2.4)),
      ref=lambda: (lambda yc: {"yc": yc, "y_alt": _alt(2.4, 0.4 + 36 / (2 * g), True), "Emin": 1.5 * yc})((2.4 ** 2 / g) ** (1 / 3))),
    P("13-35E", "Froude number and critical depth (US)", "OCE.specific_energy",
      lambda: {f"{k}_{y}": v for y in (0.8, 0.2) for k, v in (lambda r: {"Fr": r.Fr, "yc_ft": to(r.yc, "ft")})(
          oc.specific_energy(oc.Rect(1), si("14 ft/s") * si(f"{y} ft"), y=si(f"{y} ft"), g=si("32.2 ft/s2"))).items()},
      ref=lambda: {f"{k}_{y}": v for y in (0.8, 0.2) for k, v in (("Fr", 14 / math.sqrt(gUS * y)),
                                                                 ("yc_ft", ((14 * y) ** 2 / gUS) ** (1 / 3)))},
      note="the 'ANS: 51.0 m³/s' printed here belongs to 13-37 (encoded there)"),
    P("13-36E", "same with V = 10 ft/s", "OCE.specific_energy",
      lambda: {f"Fr_{y}": oc.specific_energy(oc.Rect(1), si("10 ft/s") * si(f"{y} ft"), y=si(f"{y} ft"), g=si("32.2 ft/s2")).Fr
               for y in (0.8, 0.2)}, ref=lambda: {f"Fr_{y}": 10 / math.sqrt(gUS * y) for y in (0.8, 0.2)}),
    P("13-38", "half-full 50-cm channel: Q and regime", "OCE.Circle + specific_energy",
      lambda: (lambda Q: {"Q": Q, "Fr": oc.specific_energy(oc.Circle(0.5), Q, y=0.25).Fr})(2.8 * oc.Circle(0.5).A(0.25)),
      ref=lambda: (lambda A: {"Q": 2.8 * A, "Fr": 2.8 / math.sqrt(g * A / 0.5)})(math.pi * 0.25 ** 2 / 2),
      note="Fr based on hydraulic depth A/T"),
    *[P(pid, "half-full hexagonal channel", "OCE.Trap (60° sides)",
        (lambda Q: lambda: (lambda r: {"V": r.V, "Fr": r.Fr})(oc.specific_energy(oc.Trap(2, theta="60 deg"), Q, y=math.sqrt(3))))(Q),
        ref=(lambda Q: lambda: {"V": Q / (3 * math.sqrt(3)), "Fr": Q / (3 * math.sqrt(3)) / math.sqrt(g * 3 * math.sqrt(3) / 4)})(Q))
      for pid, Q in (("13-39", 45), ("13-40", 30))],
    P("13-51", "trapezoidal finished-concrete channel: Q", "OCE.uniform_flow",
      lambda: {"Q": oc.uniform_flow(oc.Trap(0.6, theta="50 deg"), math.tan(math.radians(0.4)), N["concrete_finished"], y=0.45).Q},
      ref=lambda: {"Q": _Qmanning((0.6 + 0.45 / math.tan(math.radians(50))) * 0.45, 0.6 + 2 * 0.45 / math.sin(math.radians(50)),
                                  math.tan(math.radians(0.4)), 0.012)}),
    P("13-52", "half-full 2-m circular channel on 1.5 m/km", "OCE.uniform_flow",
      lambda: {"Q": oc.uniform_flow(oc.Circle(2), 0.0015, N["concrete_finished"], y=1).Q},
      ref=lambda: {"Q": _Qmanning(math.pi / 2, math.pi, 0.0015, 0.012)}),
    P("13-53E", "semicircular channel full: elevation drop over 1 mi", "OCE.Circle.conveyance",
      lambda: {"dz_ft": to((si("150 ft3/s") / oc.Circle("6 ft").conveyance(si("3 ft"), N["concrete_unfinished"])) ** 2 * si("1 mi"), "ft")},
      ref=lambda: {"dz_ft": (150 * 0.014 / (1.486 * (9 * math.pi / 2) * 1.5 ** (2 / 3))) ** 2 * 5280},
      tol=0.005, note="US Manning constant 1.486 in the reference; engine works in SI"),
    P("13-55", "max flow of the 13-54 channel at 2.4 m", "OCE.uniform_flow", _p13_55,
      ref=lambda: {"Q": _Qmanning(_A54(2.4), _P54(2.4), _S54, 0.016)}),
    P("13-56", "combining two square channels: % increase in Q", "OCE.Rect.conveyance",
      lambda: {"pct": 100 * (oc.Rect(6).conveyance(3, 0.014) / (2 * oc.Rect(3).conveyance(3, 0.014)) - 1)},
      ref=lambda: {"pct": 100 * (18 * 1.5 ** (2 / 3) / 18 - 1)}),
    *[P(pid, "normal depth, trapezoidal channel (b = 5 m, 1:1)", "OCE.uniform_flow (inverse)",
        (lambda n: lambda: {"yn": oc.uniform_flow(oc.Trap(5, z=1), math.tan(math.radians(1)), n, Q=25).y})(n),
        ref=(lambda n: lambda: {"yn": _yn_ref(*_trap(5, 1), 25, math.tan(math.radians(1)), n)})(n), note=nt)
      for pid, n, nt in (("13-57", 0.014, "unfinished concrete n = 0.014"), ("13-58", 0.030, "weedy earth n = 0.030"))],
    P("13-59", "V-shaped cast-iron channel discharge", "OCE.uniform_flow",
      lambda: {"Q": oc.uniform_flow(oc.Triangle(theta="45 deg"), math.tan(math.radians(0.5)), N["cast_iron"], y=1).Q},
      {"Q": 3.59}, tol=0.005),
    P("13-60E", "minimum channel height (normal depth, US)", "OCE.uniform_flow (inverse)",
      lambda: {"yn_ft": to(oc.uniform_flow(oc.Rect("6 ft"), 0.0015, N["cast_iron"], Q="70 ft3/s").y, "ft")},
      ref=lambda: {"yn_ft": _bis(lambda y: 1.486 / 0.013 * 6 * y * (6 * y / (6 + 2 * y)) ** (2 / 3) * math.sqrt(0.0015) - 70, 0.01, 20)},
      tol=0.005),
    P("13-64", "required elevation drop, clean-earth trapezoid", "OCE.uniform_flow (inverse slope)",
      lambda: {"drop_m": 1000 * (8 / oc.Trap(1.5, z=1).conveyance(1, N["earth_clean"])) ** 2},
      ref=lambda: {"drop_m": 1000 * (8 * 0.022 / (2.5 * (2.5 / (1.5 + 2 * math.sqrt(2))) ** (2 / 3))) ** 2}),
    P("13-66", "best sections, asphalt-lined (circular, rectangular, trapezoidal)", "OCE.best_section",
      lambda: {"D": oc.best_section("circle", 4, 0.0015, N["asphalt"]).b, "b_rect": oc.best_section("rect", 4, 0.0015, N["asphalt"]).b,
               "b_trap": oc.best_section("trap", 4, 0.0015, N["asphalt"]).b},
      ref=lambda: {"D": (4 * 0.016 / (math.pi / 8 * 0.25 ** (2 / 3) * math.sqrt(0.0015))) ** 0.375,
                   "b_rect": (4 * 0.016 / (0.5 * 0.25 ** (2 / 3) * math.sqrt(0.0015))) ** 0.375,
                   "b_trap": (4 * 0.016 / (3 * math.sqrt(3) / 4 * (math.sqrt(3) / 4) ** (2 / 3) * math.sqrt(0.0015))) ** 0.375}),
    P("13-67E", "best rectangular channel (US), two linings", "OCE.best_section",
      lambda: {f"b_{m}": to(oc.best_section("rect", "800 ft3/s", 0.0005, N[m]).b, "ft") for m in ("concrete_unfinished", "concrete_finished")},
      ref=lambda: {f"b_{m}": (800 * n / (1.486 * 0.5 * 0.25 ** (2 / 3) * math.sqrt(0.0005))) ** 0.375
                   for m, n in (("concrete_unfinished", 0.014), ("concrete_finished", 0.012))}, tol=0.003),
    P("13-79", "mild / critical / steep classification", "OCE.uniform_flow + critical_depth",
      lambda: (lambda Q: (lambda yc: {"Q": Q, "yc": yc, "class": _cls(1.2, yc)})(oc.critical_depth(oc.Rect(3), Q).yc))(
          oc.uniform_flow(oc.Rect(3), 0.002, N["concrete_finished"], y=1.2).Q),
      ref=lambda: (lambda Q: (lambda yc: {"Q": Q, "yc": yc, "class": _cls(1.2, yc)})(((Q / 3) ** 2 / g) ** (1 / 3)))(
          _Qmanning(3.6, 5.4, 0.002, 0.012))),
    P("13-80", "depth range for steep slope (wide brick channel)", "UEE.user-equations",
      lambda: {"y_max": solve(["q = (1/n)*y**(5/3)*sqrt(S)", "y = (q**2/g)**(1/3)"],
                              {"n": N["brickwork"], "S": math.tan(math.radians(0.4)), "g": g}, bounds={"y": (1e-4, 10)})["y"]},
      ref=lambda: {"y_max": (g * 0.015 ** 2 / math.tan(math.radians(0.4))) ** 3}, note="steep for y < y_max (wide channel)"),
    P("13-81E", "slope classification and surface profile (US)", "OCE.uniform_flow + classify_profile",
      lambda: (lambda yn, yc: {"yn_ft": to(yn, "ft"), "yc_ft": to(yc, "ft"),
                               "profile": oc.classify_profile(yn, yc, si("3 ft"), math.tan(math.radians(0.5)))})(
          oc.uniform_flow(oc.Rect("12 ft"), math.tan(math.radians(0.5)), N["concrete_unfinished"], Q="300 ft3/s").y,
          oc.critical_depth(oc.Rect("12 ft"), si("300 ft3/s")).yc),
      ref=lambda: {"yn_ft": _bis(lambda y: 1.486 / 0.014 * 12 * y * (12 * y / (12 + 2 * y)) ** (2 / 3) *
                                 math.sqrt(math.tan(math.radians(0.5))) - 300, 0.01, 20),
                   "yc_ft": (25 ** 2 / gUS) ** (1 / 3), "profile": "S1"}, tol=0.005, note="steep channel; y = 3 ft > yc → S1"),
    P("13-83", "hydraulic jump in 8-m channel: depth, Fr, loss, power", "OCE.hydraulic_jump",
      lambda: (lambda r: dict(r, P_kW=9.81 * 86.4 * r["hL"]))(_jump_eng(8, 8 * 1.2 * 9, 1.2)),
      ref=lambda: (lambda r: dict(r, P_kW=9.81 * 86.4 * r["hL"]))(_jump_ref(1.2, 9))),
    P("13-84", "jump head loss (wide)", "OCE.hydraulic_jump", lambda: {"hL": _jump_eng(1, 0.35 * 12, 0.35)["hL"]},
      ref=lambda: {"hL": _jump_ref(0.35, 12)["hL"]}),
    P("13-85", "jump 0.6 → 3 m: velocities, Fr, dissipation", "OCE.hydraulic_jump (inverse)", _p13_85, ref=_p13_85_ref),
    P("13-87", "upstream state from downstream jump state", "OCE.hydraulic_jump (reverse conjugate)",
      lambda: (lambda r: {"y1": r.y2, "V1": 6 / r.y2, "ratio": oc.hydraulic_jump(oc.Rect(1), 6, r.y2).dissipation_ratio})(
          oc.hydraulic_jump(oc.Rect(1), 6, 2)),
      ref=lambda: (lambda y1: {"y1": y1, "V1": 6 / y1, "ratio": _jump_ref(y1, 6 / y1)["ratio"]})(
          1.0 * (-1 + math.sqrt(1 + 8 * 9 / (g * 2)))), note="momentum function is symmetric: conjugate of 2 m"),
    P("13-88E", "jump in wide channel (US)", "OCE.hydraulic_jump",
      lambda: (lambda r: {"y2_ft": r["y2"] / FT, "V2_fts": r["V2"] / FT, "Fr2": r["Fr2"], "hL_ft": r["hL"] / FT})(
          _jump_eng(1, 2 * FT * 40 * FT, 2 * FT)),
      ref=lambda: (lambda Fr1: (lambda y2: {"y2_ft": y2, "V2_fts": 80 / y2, "Fr2": 80 / y2 / math.sqrt(gUS * y2),
                                            "hL_ft": (y2 - 2) ** 3 / (8 * y2)})(-1 + math.sqrt(1 + 8 * Fr1 ** 2)))(40 / math.sqrt(gUS * 2)),
      tol=0.005, note="engine g = 9.81 vs 32.2 ft/s² in reference (0.1 %)"),
    P("13-95", "sluice gate from 14-m reservoir", "OCE.sluice_gate",
      lambda: (lambda r: {"Q": r.Q, "mode": r.mode})(oc.sluice_gate(14, 1, b=5, y3=3)),
      ref=lambda: {"Q": 5 * _sluice_free_ref(14, 1), "mode": "free (tailwater below conjugate depth)"},
      note="Cc = 0.61 energy method; book reads Cd ≈ 0.61 from Fig. 13-38 (≈ 50 m³/s)"),
    P("13-96", "is the flow choked over a 22-cm bump?", "OCE.bump",
      lambda: (lambda r: {"choked": str(r.choked), "dz_max": r.dz_max})(oc.bump(1.2, V1=2.5, dz=0.22)),
      ref=lambda: {"choked": "True", "dz_max": 1.2 + 2.5 ** 2 / (2 * g) - 1.5 * (9 / g) ** (1 / 3)}),
    P("13-97", "supercritical flow over a 30-cm bump", "OCE.bump",
      lambda: (lambda r: {"y2": r.y2, "rise": r.surface_change})(oc.bump(0.8, V1=8, dz=0.3)),
      ref=lambda: (lambda y2: {"y2": y2, "rise": y2 + 0.3 - 0.8})(_alt(6.4, 0.8 + 32 / g - 0.3, False))),
    P("13-99", "sharp-crested weir, 1-m height (13-98 repeat)", "OCE.weir",
      lambda: {"Q": oc.weir("sharp_rect", y1=2.2, Pw=1.0, b=4).Q}, ref=lambda: {"Q": _weir_sharp_ref(1.2, 1.0, 4)}),
    P("13-100", "critical slope downstream of a weir (no jump)", "OCE.weir + critical_depth",
      lambda: (lambda q: (lambda yc: {"q": q, "Sc": (q * N["concrete_unfinished"] / yc ** (5 / 3)) ** 2})(
          oc.critical_depth(oc.Rect(1), q).yc))(oc.weir("sharp_rect", y1=3, Pw=2, b=1).Q),
      ref=lambda: (lambda q: (lambda yc: {"q": q, "Sc": g * 0.014 ** 2 / yc ** (1 / 3)})((q * q / g) ** (1 / 3)))(_weir_sharp_ref(1, 2, 1)),
      note="wide channel: S_c = g n² / y_c^{1/3}; supercritical (no jump) requires S0 ≥ S_c"),
    P("13-101E", "weir height for 150 ft³/s, y1 ≤ 5 ft", "OCE.weir (inverse)", _p13_101E, ref=_p13_101E_ref, tol=0.005),
    P("13-102", "unit discharge of wide unfinished-concrete channel", "OCE.uniform_flow",
      lambda: {"q": oc.uniform_flow(oc.Rect(1000), 0.0022, N["concrete_unfinished"], y=2).Q / 1000},
      ref=lambda: {"q": 2 ** (5 / 3) * math.sqrt(0.0022) / 0.014}, tol=0.003, note=WIDE_NOTE + "; bump part needs the truncated hint"),
    P("13-104", "sluice gate from measured depths", "OCE.sluice_gate (Cc = 1, measured vena depth)",
      lambda: (lambda r: {"Q": r.Q, "Fr2": r.q / 0.45 / math.sqrt(g * 0.45)})(oc.sluice_gate(1.1, 0.45, b=5, Cc=1.0)),
      ref=lambda: (lambda q: {"Q": 5 * q, "Fr2": q / 0.45 / math.sqrt(g * 0.45)})(
          0.45 * math.sqrt(2 * g * 0.65 / (1 - (0.45 / 1.1) ** 2)))),
    P("13-105E", "free-outflow sluice gate (US)", "OCE.sluice_gate",
      lambda: (lambda r: {"q": to(r.q, "ft2/s"), "Fr2": r.q / (0.61 * si("1.1 ft")) / math.sqrt(9.81 * 0.61 * si("1.1 ft"))})(
          oc.sluice_gate("5 ft", "1.1 ft")),
      ref=lambda: (lambda y2: (lambda q: {"q": q, "Fr2": q / y2 / math.sqrt(gUS * y2)})(
          y2 * math.sqrt(2 * gUS * (5 - y2) / (1 - (y2 / 5) ** 2))))(0.61 * 1.1), tol=0.005,
      note="Cc = 0.61 (book reads Cd from Fig. 13-38)"),
    P("13-106E", "drowned sluice gate, y3 = 3.3 ft (US)", "OCE.sluice_gate (drowned)",
      lambda: {"q": to(oc.sluice_gate("5 ft", "1.1 ft", y3="3.3 ft").q, "ft2/s")},
      ref=lambda: {"q": _sluice_drowned_ref(5 * FT, 1.1 * FT, 3.3 * FT) / FT ** 2}, tol=0.005),
    P("13-107", "drowned sluice gate from 6-m lake", "OCE.sluice_gate (drowned)",
      lambda: (lambda r: {"Q": r.Q, "mode": r.mode})(oc.sluice_gate(6, 0.6, b=5, y3=3)),
      ref=lambda: {"Q": 5 * _sluice_drowned_ref(6, 0.6, 3), "mode": "drowned"}),
    P("13-108E", "free sluice outflow followed by a jump (US)", "OCE.sluice_gate + hydraulic_jump",
      lambda: (lambda q: (lambda r: {"y2_ft": 0.61, "V2_fts": to(q / (0.61 * FT), "ft/s"), "y3_ft": to(r.y2, "ft"),
                                     "V3_fts": to(r.V2, "ft/s"), "ratio": r.dissipation_ratio})(
          oc.hydraulic_jump(oc.Rect(1), q, 0.61 * FT)))(oc.sluice_gate("8 ft", "1 ft").q),
      ref=lambda: (lambda y2: (lambda q: (lambda Fr: (lambda y3: {"y2_ft": y2, "V2_fts": q / y2, "y3_ft": y3, "V3_fts": q / y3,
                                                                  "ratio": (y3 - y2) ** 3 / (4 * y2 * y3) / (y2 + (q / y2) ** 2 / (2 * gUS))})(
          0.5 * y2 * (-1 + math.sqrt(1 + 8 * Fr * Fr))))(q / y2 / math.sqrt(gUS * y2)))(
          y2 * math.sqrt(2 * gUS * (8 - y2) / (1 - (y2 / 8) ** 2))))(0.61), tol=0.005, note="Cc = 0.61 assumed"),
    *[P(pid, "broad-crested weir: Q and minimum depth", "OCE.weir + critical_depth",
        (lambda y1: lambda: (lambda Q: {"Q": Q, "yc": oc.critical_depth(oc.Rect(5), Q).yc})(oc.weir("broad", y1=y1, Pw=1, b=5).Q))(y1),
        ref=(lambda y1: lambda: (lambda Q: {"Q": Q, "yc": ((Q / 5) ** 2 / g) ** (1 / 3)})(5 * _broad_q_ref(y1 - 1, 1)))(y1))
      for pid, y1 in (("13-112", 1.6), ("13-113", 2.2))],
    P("13-114", "broad-crested weir from measured minimum depth", "OCE.weir (inverse)", _p13_114,
      ref=lambda: (lambda q: {"q": q, "y1": 0.8 + _bis(lambda H: _broad_q_ref(H, 0.8) - q, 0.01, 10)})(math.sqrt(g * 0.125)),
      note="C_wd = 0.65/√(1+H/P_w) (book Eq. 13-77); ideal energy would give H = 1.5 y_c"),
    P("13-115", "trapezoidal channel regime", "OCE.specific_energy",
      lambda: {"Fr": oc.specific_energy(oc.Trap(4, theta="45 deg"), 18, y=0.6).Fr},
      ref=lambda: {"Fr": 18 / 2.76 / math.sqrt(g * 2.76 / 5.2)}),
    P("13-116", "depth below which the flow is supercritical", "OCE.critical_depth",
      lambda: {"yc": oc.critical_depth(oc.Rect(2), 8).yc}, ref=lambda: {"yc": (16 / g) ** (1 / 3)}),
    P("13-117", "Froude numbers at V = 4 m/s", "OCE.specific_energy",
      lambda: {f"Fr_{y}": oc.specific_energy(oc.Rect(1), 4 * y, y=y).Fr for y in (0.2, 2, 1.63)},
      ref=lambda: {f"Fr_{y}": 4 / math.sqrt(g * y) for y in (0.2, 2, 1.63)}),
    P("13-118", "rectangular channel discharge (n = 0.012, 0.6°)", "OCE.uniform_flow",
      lambda: {"Q": oc.uniform_flow(oc.Rect(1.5), math.tan(math.radians(0.6)), 0.012, y=0.9).Q},
      ref=lambda: {"Q": _Qmanning(1.35, 3.3, math.tan(math.radians(0.6)), 0.012)}),
    *[P(pid, "flow depth vs bottom angle (parametric, sample angles)", "OCE.uniform_flow (inverse)",
        (lambda mk: lambda: {f"yn_{a}": oc.uniform_flow(mk(), math.tan(math.radians(a)), 0.012, Q=12).y for a in (0.5, 5, 10)})(mk),
        ref=(lambda z: lambda: {f"yn_{a}": _yn_ref(*_trap(5, z), 12, math.tan(math.radians(a)), 0.012) for a in (0.5, 5, 10)})(z))
      for pid, mk, z in (("13-119", lambda: oc.Rect(5), 0.0), ("13-120", lambda: oc.Trap(5, theta="45 deg"), 1.0))],
    P("13-122", "storm drain elevation drop (y = 1.5 m in 2-m pipe)", "OCE.Circle.conveyance",
      lambda: {"drop_m": 1000 * (12 / oc.Circle(2).conveyance(1.5, 0.012)) ** 2},
      ref=lambda: (lambda th: {"drop_m": 1000 * (12 * 0.012 / (0.5 * _seg(th) * (0.5 * _seg(th) / th) ** (2 / 3))) ** 2})(
          2 * math.acos(-0.5))),
    P("13-123", "most efficient V-channel angle", "OCE.Triangle + minimize", _p13_123, {"theta_deg": 45.0}, tol=1e-4,
      note="known optimum (half-square): θ = 45°"),
    P("13-125E", "best trapezoidal section (US, 13-124E repeat)", "OCE.best_section",
      lambda: {f"b_{d}": to(oc.best_section("trap", "200 ft3/s", d / 5280, 0.014).b, "ft") for d in (8, 10)},
      ref=lambda: {f"b_{d}": (200 * 0.014 / (1.486 * 3 * math.sqrt(3) / 4 * (math.sqrt(3) / 4) ** (2 / 3) * math.sqrt(d / 5280))) ** 0.375
                   for d in (8, 10)}, tol=0.003),
    P("13-127", "rectangular (y = b) vs half-full circular: b/D", "OCE.uniform_flow (inverse)", _p13_127,
      ref=lambda: {"b/D": (math.pi / 8 * 0.75 ** (2 / 3)) ** 0.375}),
    P("13-128", "parabolic notch, Torricelli velocity", "OCE.Parabolic + quadrature", _p13_128, {"Q": 0.246}, tol=0.003),
    P("13-130", "Manning n and Fr from measured Q (half-full)", "OCE.Circle",
      lambda: (lambda sec: {"n": sec.conveyance(0.6, 1.0) * math.sqrt(0.004) / 1.25,
                            "Fr": oc.specific_energy(sec, 1.25, y=0.6).Fr})(oc.Circle(1.2)),
      ref=lambda: (lambda A: {"n": A * 0.3 ** (2 / 3) * math.sqrt(0.004) / 1.25, "Fr": 1.25 / A / math.sqrt(g * A / 1.2)})(
          math.pi * 0.36 / 2)),
    P("13-131", "subcritical flow over a 20-cm bump", "OCE.bump",
      lambda: (lambda r: {"y2": r.y2, "V2": 2.25 / r.y2, "Fr2": 2.25 / r.y2 / math.sqrt(g * r.y2)})(oc.bump(1.8, V1=1.25, dz=0.2)),
      ref=lambda: (lambda y2: {"y2": y2, "V2": 2.25 / y2, "Fr2": 2.25 / y2 / math.sqrt(g * y2)})(
          _alt(2.25, 1.8 + 1.25 ** 2 / (2 * g) - 0.2, True))),
    P("13-132", "bump height for critical flow", "OCE.bump", lambda: {"dz": oc.bump(1.8, V1=1.25).dz_max},
      ref=lambda: {"dz": 1.8 + 1.25 ** 2 / (2 * g) - 1.5 * (2.25 ** 2 / g) ** (1 / 3)}),
    P("13-134", "free sluice gate: q, downstream depth & velocity", "OCE.sluice_gate",
      lambda: (lambda r: {"q": r.q, "y2": 0.61 * 0.3, "V2": r.q / (0.61 * 0.3)})(oc.sluice_gate(1.8, 0.3)),
      ref=lambda: (lambda q: {"q": q, "y2": 0.183, "V2": q / 0.183})(_sluice_free_ref(1.8, 0.3)), note="Cc = 0.61"),
    P("13-136", "sluice gate + jump (V3 = 4 m/s, y3 = 3 m from figure)", "OCE.hydraulic_jump",
      lambda: _p13_136(4), ref=lambda: _p13_136_ref(4)),
    P("13-137", "same with V3 = 2 m/s", "OCE.hydraulic_jump", lambda: _p13_136(2), ref=lambda: _p13_136_ref(2)),
    P("13-138", "sluice → supercritical uniform flow → jump", "OCE.sluice_gate + uniform_flow + hydraulic_jump", _p13_138,
      ref=_p13_138_ref, tol=0.005, note="Cc = 0.61, wide channel"),
    P("13-139", "spillway jump 0.5 → 4 m: velocities and power", "OCE.hydraulic_jump (inverse)",
      lambda: (lambda q: (lambda r: {"V1": q / 0.5, "V2": r.V2, "P_kW_per_m": 9.81 * q * r.hL})(oc.hydraulic_jump(oc.Rect(1), q, 0.5)))(
          optimize.brentq(lambda q: oc.hydraulic_jump(oc.Rect(1), q, 0.5).y2 - 4, 0.5, 50)),
      ref=lambda: (lambda V1: {"V1": V1, "V2": V1 / 8, "P_kW_per_m": 9.81 * V1 * 0.5 * 3.5 ** 3 / 8})(6 * math.sqrt(g * 0.5))),
    P("13-140", "sharp-crested weir, 6-m channel", "OCE.weir", lambda: {"Q": oc.weir("sharp_rect", H=0.6, Pw=1.1, b=6).Q},
      ref=lambda: {"Q": _weir_sharp_ref(0.6, 1.1, 6)}),
    *[RFI(i, "figure-dependent geometry", "section dimensions/Manning n only in the figure")
      for i in ("13-61", "13-68", "13-126")],
    RFI("13-62", "truncated", "statement truncated in the PDF text"),
]
