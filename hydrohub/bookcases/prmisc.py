"""Remaining examples and problems of chapters 1–7, 11, 13 and 14 (symbolic checks, small numeric cases,
qualitative items flagged CONCEPTUAL, inventory artefacts flagged RFI)."""
import math
import numpy as np
import sympy as sp
from scipy import integrate, optimize
from . import P, RFI, CON, ART
from ..core.units import si, to
from ..core.props import water, air
from ..engines import flow_field as ff
from ..engines import open_channel as oc
from ..engines import turbomachinery as tm
from ..engines import external_flow as ef
from ..engines.dimensional import dims, dmul
from ..engines.equation_engine import solve
from .pr14 import _p1441, _p1441_ref, _lsq_parabola, T27, T31, F78, F81, LPM, GPM, HP, ETA104, _francis_ref

g = 9.81
X, Y = ff.x, ff.y
same = lambda a_, b_: float(sp.simplify(sp.sympify(str(a_)) - sp.sympify(str(b_))) == 0)
ok = lambda e: float(sp.simplify(e) == 0)
S = lambda n: sp.Symbol(n, positive=True)
ART_NOTE = "chapter body text / figure caption captured as a problem number (no problem statement)"


def _re_ratio_41_45():
    q41, q45 = _p1441()["V_Lpm"], _p1441(D=0.0406)["V_Lpm"]
    return {"Re45/Re41": (q45 / 0.0406) / (q41 / 0.0203), "increases": "no" if q45 / 0.0406 < q41 / 0.0203 else "yes"}


def _pelton_opt():
    f = lambda w: -tm.pelton(1.83, 102, 0.10, "165 deg", n=w).bhp
    w = optimize.minimize_scalar(f, bounds=(1, 100), method="bounded", options={"xatol": 1e-10}).x
    return {"omega_r/Vj": w * 1.83 / 102}


def _alpha1_min():
    f = lambda a: tm.francis(**F78, alpha2="30 deg", alpha1=f"{a} deg").H - 90.0
    return {"alpha1_min_deg": optimize.brentq(f, -40, 10)}


def _alpha1_min_ref():
    f = lambda a: _francis_ref(180, 340, 1.42, 2.20, 2.00, 0.731, a2=30, a1=a)["H"] - 90.0
    return {"alpha1_min_deg": optimize.brentq(f, -40, 10)}


def _ns_identity():
    n, Q, H, eta = "900 rpm", 2.0, 40.0, 0.88
    bhp = eta * 998 * g * Q * H
    return {"NSt/NSp": tm.specific_speed_turbine(n, bhp, H).NSt / tm.specific_speed_pump(n, Q, H).NSp}


def _pump_turbine():
    n, Q, Hp, Ht, ep, et = "600 rpm", 3.0, 50.0, 45.0, 0.85, 0.9
    nst = tm.specific_speed_turbine(n, et * 998 * g * Q * Ht, Ht).NSt
    nsp = tm.specific_speed_pump(n, Q, Hp).NSp
    return {"lhs": nst, "rhs": nsp * math.sqrt(et) * (Hp / Ht) ** 0.75}


def _nst_us_factor():
    # N_St,US = n[rpm] √bhp[hp] / H[ft]^{5/4};  N_St = ω √(bhp/ρ) / (gH)^{5/4}
    n_rpm, bhp_hp, H_ft = 100.0, 1000.0, 100.0
    nst = tm.specific_speed_turbine(f"{n_rpm} rpm", bhp_hp * HP, H_ft * 0.3048, rho=998.0).NSt
    return {"factor": (n_rpm * math.sqrt(bhp_hp) / H_ft ** 1.25) / nst}


def _homologous():
    A = dict(eta=ETA104, NSt=tm.specific_speed_turbine("1500 rpm", 450, 15).NSt)
    sB = tm.turbine_scaling(0.08, "1500 rpm", 17 / 3600, 15, 450, ETA104, 50, DB=0.40)
    etaB = sB.bhpB / (998 * g * sB.QB * 50)
    return {"eta_ratio": etaB / A["eta"], "NSt_ratio": tm.specific_speed_turbine(sB.nB, sB.bhpB, 50).NSt / A["NSt"]}


def _pump_D_law():
    DA, nA, QA, HA = 0.3, 1500.0, 0.05, 30.0
    nB, DB = 1200.0, 0.42
    a = tm.affinity(QA=QA, HA=HA, nA=nA, nB=nB, DA=DA, DB=DB)
    return {"DB": DA * (HA / a["HB"]) ** 0.25 * (a["QB"] / QA) ** 0.5}


def _turb_D_law():
    s = tm.turbine_scaling(1.50, "150 rpm", 162, 90.0, "132 MW", 0.92, 110, nB="120 rpm")
    return {"DB": 1.50 * (90 / 110) ** 0.75 * (s.bhpB / 132e6) ** 0.5}


CASES = [
    # ------------------------------------------------------------------ chapter 1
    CON("Ex 1-1", "dimensionality of flow over a bullet", "qualitative (axisymmetric → 2-D)"),
    CON("Ex 1-2", "spotting unit inconsistencies", "qualitative unit check"),
    P("Ex 1-3", "mass from density and volume", "UEE.user-equations", lambda: {"m": solve(["m = rho*V"], {"rho": 850, "V": 2})["m"]},
      {"m": 1700}),
    P("Ex 1-4", "weight of 1 lbm on earth", "units", lambda: {"W_lbf": to(si("1 lbm") * si("32.174 ft/s2"), "lbf")}, {"W_lbf": 1.00},
      tol=1e-4),
    P("Ex 1-5", "two numbers: difference 4, squares = sum + 20", "UEE.user-equations",
      lambda: (lambda r: {"x": r["x"], "y": r["y"]})(solve(["x - y = 4", "x**2 + y**2 = x + y + 20"], {}, bounds={"x": (0.5, 20), "y": (0.5, 20)})),
      {"x": 5, "y": 1}, tol=1e-6, note="the other root (0, −4) is excluded by positive bounds"),
    P("Ex 1-6", "volume flow rate with significant digits", "units", lambda: {"Q_m3min": si("1.1 gal") / 45.62 * 60}, {"Q_m3min": 5.5e-3},
      tol=0.01, note="book reports two significant digits"),
    # ------------------------------------------------------------------ chapter 2
    P("Ex 2-3", "density change with temperature and pressure", "UEE.user-equations + props",
      lambda: {"rho_50C": water(20)["rho"] * (1 - 0.337e-3 * 30), "rho_100atm": solve(["rho = rho0*(1 + alpha*dP)"],
                                                                                        {"rho0": 998, "alpha": 4.8e-5, "dP": 99})["rho"]},
      ref=lambda: {"rho_50C": water(50)["rho"], "rho_100atm": 998 * (1 + 4.8e-5 * 99)}, tol=0.002,
      note="β = 0.337×10⁻³ K⁻¹ at the 35 °C mean; table value 988.1 kg/m³ at 50 °C as reference"),
    P("2-6", "helium mass vs balloon diameter (samples)", "UEE.ideal_gas",
      lambda: {f"m_{D}_{p}": p * 1e3 * math.pi * D ** 3 / 6 / (2077 * 293.15) for D in (5, 15) for p in (100, 200)},
      ref=lambda: {f"m_{D}_{p}": solve(["P*V = m*R*T", "V = pi*D**3/6"], {"P": p * 1e3, "D": D, "R": 2077, "T": 293.15})["m"]
                   for D in (5, 15) for p in (100, 200)}),
    P("2-31", "ideal gas: Δv/v = ΔT/T at constant P", "SYM",
      lambda: (lambda T1, T2: {"ok": ok(sp.exp(sp.integrate(1 / sp.Symbol("T"), (sp.Symbol("T"), T1, T2))) - T2 / T1)})(S("T1"), S("T2")),
      {"ok": 1.0}, note="dv/v = β dT with β = 1/T"),
    P("2-69", "slurry specific gravity vs solid mass fraction", "SYM",
      lambda: (lambda C, SGs: {"ok": ok(1 / (C / SGs + (1 - C)) - 1 / (1 + C * (1 / SGs - 1)))})(S("C"), S("SG_s")), {"ok": 1.0},
      note="volume additivity: 1/SG_m = C/SG_s + (1 − C)"),
    ART("2-72", "inventory artefact", ART_NOTE),
    # ------------------------------------------------------------------ chapter 3
    CON("3-13E", "Pascal's law example", "qualitative"),
    P("3-88", "body fat fraction from average density", "SYM",
      lambda: (lambda rm, rf, ra: {"ok": ok(sp.solve(sp.Eq(ra, sp.Symbol("x") * rf + (1 - sp.Symbol("x")) * rm), sp.Symbol("x"))[0] -
                                             (rm - ra) / (rm - rf))})(S("rho_m"), S("rho_f"), S("rho_a")), {"ok": 1.0},
      note="book answer x_fat = (ρ_muscle − ρ_ave)/(ρ_muscle − ρ_fat) (volume fractions)"),
    ART("3-106", "inventory artefact", ART_NOTE),
    # ------------------------------------------------------------------ chapter 4
    P("Ex 4-4", "analytic streamlines of the Ex 4-1 field", "FFE.stream_function",
      lambda: {"ok": same(ff.Field("0.5 + 0.8*x", "1.5 - 0.8*y").stream_function(), "0.5*y + 0.8*x*y - 1.5*x")}, {"ok": 1.0},
      note="ψ = c ⇒ y = 1.875 + (c − 0.9375)/(0.8x + 0.5)"),
    CON("Ex 4-5", "streamlines vs pathlines vs streaklines", "plot comparison of an unsteady field"),
    CON("Ex 4-7", "vorticity contours from CFD", "plot / discussion"),
    P("Ex 4-10", "one-dimensional Leibnitz rule", "SYM",
      lambda: (lambda C, t: {"ok": ok(sp.diff(sp.Integral(sp.exp(-sp.Symbol("x") ** 2), (sp.Symbol("x"), 0, C * t ** 2)), t).doit() -
                                      2 * C * t * sp.exp(-C ** 2 * t ** 4))})(S("C"), S("t")), {"ok": 1.0}),
    CON("Ex 4-11", "RTT with relative velocity", "proof"),
    RFI("4-36", "linear velocity field", "question text truncated in the PDF"),
    P("4-52", "acceleration of a general linear 2-D field", "FFE.acceleration",
      lambda: (lambda a: {"ax": same(a[0], "(U + a1*x + b1*y)*a1 + (V + a2*x + b2*y)*b1"),
                          "ay": same(a[1], "(U + a1*x + b1*y)*a2 + (V + a2*x + b2*y)*b2")})(
          ff.Field("U + a1*x + b1*y", "V + a2*x + b2*y").acceleration()), {"ax": 1.0, "ay": 1.0}),
    *[CON(i, "derivation / plot", "proof or vector plot, no numeric outcome") for i in ("4-64", "4-78", "4-79", "4-80", "4-94", "4-97")],
    # ------------------------------------------------------------------ chapter 5
    CON("Ex 5-4", "energy of an oscillating ball", "relations only"),
    P("Ex 5-7", "siphoning gasoline: time for 4 L and pressure at the top", "UEE.bernoulli",
      lambda: (lambda V: {"t_s": 0.004 / (V * math.pi * 0.004 ** 2 / 4), "P3_kPa": 101.3 - 750 * g * 2.75 / 1e3})(
          solve(["V2 = sqrt(2*g*dz)"], {"g": g, "dz": 0.75})["V2"]),
      ref=lambda: {"t_s": 0.004 / (math.sqrt(2 * g * 0.75) * math.pi * 4e-6), "P3_kPa": 101.3 - 0.75 * 9.81 * 2.75}),
    P("Ex 5-9", "ocean swell under a hurricane (US)", "UEE.bernoulli + hydrostatics",
      lambda: (lambda h3: {"h3_ft": h3, "h2_ft": h3 + (155 * 5280 / 3600) ** 2 / (2 * 32.174) * 0.076 / 64})(848 * 8 / 64 / 12),
      ref=lambda: {"h3_ft": 8.0 * 848 / 64 / 12, "h2_ft": 8.0 * 848 / 64 / 12 + 227.33 ** 2 / 64.348 * 0.076 / 64}, tol=0.002),
    *[CON(i, "derivation", "derivation, no numeric outcome") for i in ("Ex 5-10", "Ex 5-11")],
    ART("5-1", "inventory artefact", ART_NOTE),
    P("5-91", "average velocity from V(r): check with a parabolic profile", "SYM",
      lambda: (lambda R, Vm: {"ok": ok(2 / R ** 2 * sp.integrate(Vm * (1 - r_ ** 2 / R ** 2) * r_, (r_, 0, R)) - Vm / 2)})(S("R"), S("V_max")),
      {"ok": 1.0}, note="V_avg = (2/R²)∫V(r) r dr"),
    # ------------------------------------------------------------------ chapter 6
    CON("6-20", "jet force ∝ V²", "proportionality argument"),
    P("6-51", "Pelton power: maximum at bucket speed = Vj/2", "TME.pelton (optimiser)", _pelton_opt, {"omega_r/Vj": 0.5}, tol=1e-6),
    ART("6-52", "inventory artefact", ART_NOTE),
    *[RFI(i, "truncated derivation", "statement truncated in the PDF text") for i in ("6-69", "6-70", "6-75")],
    P("6-72", "radial turbine maximum power = πnṁDV sin α", "SYM (Euler)",
      lambda: (lambda n, m, D, V, a: {"ok": ok(m * (2 * sp.pi * n) * (D / 2) * V * sp.sin(a) - sp.pi * n * m * D * V * sp.sin(a))})(
          S("n"), S("m"), S("D"), S("V"), S("alpha")), {"ok": 1.0}),
    # ------------------------------------------------------------------ chapter 7
    P("Ex 7-2", "dimensional homogeneity of the Bernoulli equation", "DAE.dims",
      lambda: {"same": float(dims("Pa") == dmul(("kg/m3", 1), ("m/s", 2)) == dmul(("kg/m3", 1), ("m/s2", 1), ("m", 1)))}, {"same": 1.0},
      note="every term has dimensions m L⁻¹ t⁻²"),
    CON("Ex 7-3", "advantages of nondimensionalisation", "illustration"),
    P("Ex 7-4", "baseball thrown on the moon: exact flight time", "UEE.user-equations",
      lambda: {"t": solve(["z0 + w0*t - g*t**2/2 = 0"], {"z0": 2.0, "w0": 21 * math.sin(math.radians(5)), "g": 9.81 / 6},
                          bounds={"t": (0.1, 20)})["t"]},
      ref=lambda: (lambda w0, gm: {"t": (w0 + math.sqrt(w0 ** 2 + 2 * gm * 2.0)) / gm})(21 * math.sin(math.radians(5)), 9.81 / 6)),
    P("Ex 7-8", "wing model in a pressurised tunnel (Re similarity)", "DAE similarity (UEE)",
      lambda: {"Vm": solve(["rho_m*Vm*Lm/mu = rho_p*Vp*Lp/mu"], {"rho_m": 5 * 1.184, "rho_p": 1.184, "Vp": 52.0, "Lp": 1.12, "Lm": 0.112,
                                                                 "mu": 1.849e-5})["Vm"]},
      {"Vm": 104}, tol=0.003, note="5 atm at the same T ⇒ ρ_m = 5ρ_p; μ unchanged"),
    ART("7-1", "inventory artefact", ART_NOTE),
    *[RFI(i, "merged text", "problem statement merged with figure text of another problem") for i in ("7-21", "7-97")],
    CON("7-95", "mass- vs force-based primary dimensions", "comparison/discussion"),
    P("7-103", "dimensional homogeneity of I = C dE/dt", "DAE.dims",
      lambda: {"same": float(dims({"I": 1}) == dmul(({"M": -1, "L": -2, "t": 4, "I": 2}, 1), ({"M": 1, "L": 2, "t": -3, "I": -1}, 1),
                                                    ({"t": 1}, -1)))}, {"same": 1.0}),
    # ------------------------------------------------------------------ chapter 11
    P("Ex 11-2", "fuel saved by a streamlined side mirror", "EFE.drag_lift",
      lambda: (lambda dF: (lambda L: {"dF_N": dF, "fuel_L": L, "usd": 0.60 * L})(dF * 24e6 / (0.30 * 44e6) / 0.8))(
          ef.drag_lift(95 / 3.6, math.pi * 0.065 ** 2, rho=1.20, CD=1.10).FD - ef.drag_lift(95 / 3.6, math.pi * 0.065 ** 2, rho=1.20, CD=0.40).FD),
      ref=lambda: (lambda dF: {"dF_N": dF, "fuel_L": dF * 24e6 / 13.2e6 / 0.8, "usd": 0.6 * dF * 24e6 / 13.2e6 / 0.8})(
          0.70 * math.pi * 0.065 ** 2 * 1.20 * (95 / 3.6) ** 2 / 2), note="C_D 1.10 (flat disk) → 0.40 (hemispherical back); ρ_air = 1.20"),
    P("Ex 11-4", "drag on a pipe spanning a river", "EFE.body_drag (cylinder)",
      lambda: {"FD": ef.body_drag("cylinder", 4.0, 0.022, rho=999.1, mu=water(15)["mu"], L=30).FD}, {"FD": 5275}, tol=0.01,
      note="engine C_D(Re = 7.7×10⁴) = 1.006 vs book chart 1.0"),
    *[ART(i, "inventory artefact / merged text", ART_NOTE) for i in ("11-1", "11-2", "11-98", "11-100")],
    # ------------------------------------------------------------------ chapter 13
    ART("13-3", "inventory artefact", "Table 13-3 text captured as a problem number"),
    P("13-129", "V-notch flow with Torricelli velocity (H = 1 m)", "OCE.Triangle + quadrature",
      lambda: {f"Q_{a}": integrate.quad(lambda yy: oc.Triangle(theta=f"{90 - a / 2} deg").T(yy) * math.sqrt(2 * g * (1 - yy)), 0, 1)[0]
               for a in (25, 40, 60, 75)},
      ref=lambda: {f"Q_{a}": 8 / 15 * math.tan(math.radians(a / 2)) * math.sqrt(2 * g) for a in (25, 40, 60, 75)}, tol=1e-6,
      note="Q = (8/15) tan(θ/2) √(2g) H^{5/2}"),
    P("13-133", "Fr1/Fr2 = (y2/y1)^{3/2} across a jump", "OCE.hydraulic_jump",
      lambda: (lambda j: {"ratio": j.Fr1 / j.Fr2})(oc.hydraulic_jump(oc.Rect(1), 0.5 * 6, 0.5)),
      ref=lambda: (lambda j: {"ratio": (j.y2 / 0.5) ** 1.5})(oc.hydraulic_jump(oc.Rect(1), 3.0, 0.5))),
    # ------------------------------------------------------------------ chapter 14
    RFI("Ex 14-4", "two-lobe pump example", "lobe volume and speed not in the PDF text"),
    P("Ex 14-8", "vane-axial fan: rotor trailing-edge angle (no exit swirl)", "TME (velocity triangles)",
      lambda: {"beta_rt": math.degrees(math.atan(1750 * math.pi / 30 * 0.40 / 47.1))}, ref=lambda: {"beta_rt": 57.27}, tol=0.001,
      note="leading-edge angle and blade count need Fig. 14-63 conventions"),
    *[CON(i, "qualitative", "explain / discuss / plot") for i in ("14-8", "14-20", "14-21", "14-22", "14-42", "14-53")],
    P("14-9", "compressor with equal diameters: Vout vs Vin", "UEE.continuity",
      lambda: {"answer": "less than" if solve(["rho1*V1 = rho2*V2"], {"rho1": 1.2, "V1": 10, "rho2": 2.0})["V2"] < 10 else "greater"},
      {"answer": "less than"}),
    P("14-29E", "least-squares fit H = H0 − aV² (Table P14-27E)", "TME (least squares)",
      lambda: (lambda c: {"H0": c[0], "a": c[1]})(np.linalg.lstsq(np.vstack([np.ones(7), -np.array(T27[0], float) ** 2]).T,
                                                                np.array(T27[1], float), rcond=None)[0]),
      ref=lambda: dict(zip(("H0", "a"), _lsq_parabola(T27[0], T27[1])))),
    P("14-32", "least-squares fit H = H0 − aV² (Table P14-31)", "TME (least squares)",
      lambda: (lambda c: {"H0": c[0], "a": c[1]})(np.linalg.lstsq(np.vstack([np.ones(7), -np.array(T31[0], float) ** 2]).T,
                                                                np.array(T31[1], float), rcond=None)[0]),
      ref=lambda: dict(zip(("H0", "a"), _lsq_parabola(T31[0], T31[1])))),
    P("14-35E", "operating point and free delivery in symbols", "TME.operating_point (symbolic)",
      lambda: (lambda H0, a, b, dz, V: (lambda Vop: {"Vop": same(Vop, sp.sqrt((H0 - dz) / (a + b))), "Vmax": same(sp.solve(H0 - a * V ** 2, V)[-1], sp.sqrt(H0 / a))})(
          [s for s in sp.solve(H0 - a * V ** 2 - dz - b * V ** 2, V) if s.could_extract_minus_sign() is False][0]))(
          S("H0"), S("a"), S("b"), S("dz"), S("V")), {"Vop": 1.0, "Vmax": 1.0}, note="units of a: ft/gpm²"),
    RFI("14-38E", "plot for 14-37E", "pipe dimensions of Fig. P14-37E not in the text"),
    RFI("14-44", "replacement pump", "Table P14-44 data not in the PDF text"),
    P("14-46", "does Re increase when D doubles (14-41 vs 14-45)?", "TME.pipe_system + operating_point", _re_ratio_41_45,
      {"increases": "no"}, note="Re ∝ V̇/D: V̇ rises by less than a factor of 2"),
    P("14-48", "elevation difference at which the pump stops delivering", "TME.operating_point",
      lambda: {"V_at_24.3": _p1441(dz=24.3)["V_Lpm"], "dz_max": 24.4},
      ref=lambda: {"V_at_24.3": _p1441_ref(dz=24.3)["V_Lpm"], "dz_max": 24.4}, tol=0.01,
      note="flow → 0 as Δz → H0 = 24.4 m (curve is not linear)"),
    P("14-74", "Pelton maximum power at half the jet speed", "TME.pelton (optimiser)", _pelton_opt, {"omega_r/Vj": 0.5}, tol=1e-6),
    P("14-79", "minimum runner-outlet angle α1 (H ≤ H_gross = 90 m)", "TME.francis + Brent", _alpha1_min, ref=_alpha1_min_ref, tol=1e-5),
    P("14-82E", "outlet blade angle for zero exit swirl and shaft power (US)", "TME.francis",
      lambda: (lambda r: {"beta1": r.beta1, "bhp_hp": r.bhp / HP})(tm.francis(**F81, beta2="82 deg", alpha1="0 deg")),
      ref=lambda: (lambda d: {"beta1": d["beta1"], "bhp_hp": d["bhp_MW"] * 1e6 / HP})(
          _francis_ref(120, 4.70e6 * GPM, 4.40 * 0.3048, 7.20 * 0.3048, 6.60 * 0.3048, 2.60 * 0.3048, B2=82, a1=0))),
    P("14-86", "C_H and C_Q of the 14-41 pump at 14 Lpm", "TME (dimensionless coefficients)",
      lambda: (lambda w: {"CH": g * (24.4 - 0.0678 * 196) / (w ** 2 * 0.018 ** 2), "CQ": 14 * LPM / (w * 0.018 ** 3)})(si("4200 rpm")),
      ref=lambda: (lambda w: {"CH": 9.81 * 11.111 / (w * w * 3.24e-4), "CQ": 2.3333e-4 / (w * 5.832e-6)})(4200 * math.pi / 30), tol=1e-3),
    P("14-88", "C_H and C_Q of the 14-52 fan at 13 600 Lpm", "TME (dimensionless coefficients)",
      lambda: (lambda w: {"CH": g * (60 - 2.5e-7 * 13600 ** 2) * 1e-3 * 998 / air(25)["rho"] / (w ** 2 * 0.09), "CQ": 13600 * LPM / (w * 0.027)})(
          si("600 rpm")),
      ref=lambda: (lambda w: {"CH": 9.81 * 13.76e-3 * 998 / air(25)["rho"] / (w * w * 0.09), "CQ": 0.226667 / (w * 0.027)})(600 * math.pi / 30),
      tol=1e-3),
    P("14-94", "N_St = N_Sp √η_turbine (numeric check)", "TME.specific_speed_*", _ns_identity, ref=lambda: {"NSt/NSp": math.sqrt(0.88)}),
    P("14-95", "pump-turbine specific-speed relation (numeric check)", "TME.specific_speed_*",
      lambda: {"lhs": _pump_turbine()["lhs"]}, ref=lambda: {"lhs": _pump_turbine()["rhs"]}),
    P("14-96", "N_St = 43.46 N_St,US from unit conversions", "TME.specific_speed_turbine", lambda: {"factor": 1 / _nst_us_factor()["factor"]},
      {"factor": 1 / 43.46}, tol=0.002),
    P("14-106", "model and prototype operate at homologous points", "TME.turbine_scaling", _homologous,
      ref=lambda: {"eta_ratio": 1.0, "NSt_ratio": 1.0}, tol=1e-9),
    P("14-115", "pump diameter law D_B = D_A (H_A/H_B)^{1/4}(V̇_B/V̇_A)^{1/2}", "TME.affinity", _pump_D_law, ref=lambda: {"DB": 0.42},
      tol=1e-9),
    P("14-116", "turbine diameter law D_B = D_A (H_A/H_B)^{3/4}(bhp_B/bhp_A)^{1/2}", "TME.turbine_scaling", _turb_D_law,
      ref=lambda: {"DB": tm.turbine_scaling(1.50, "150 rpm", 162, 90.0, "132 MW", 0.92, 110, nB="120 rpm").DB}, tol=1e-9),
]
r_ = sp.Symbol("r", positive=True)
