"""Chapters 4, 9 (kinematics, differential analysis), 10 (approximate NS) and 11 (drag/lift)."""
import math
import sympy as sp
from . import Case
from ..core.units import si, to
from ..core.props import air, water
from ..engines import flow_field as ff
from ..engines import external_flow as ef
from ..engines.relations import run
from ..engines.equation_engine import solve

F41 = ("0.5 + 0.8*x", "1.5 - 0.8*y")
x, y, z, t, r, th = ff.x, ff.y, ff.z, ff.t, ff.r, ff.th


def _ex41():
    s = ff.Field(*F41).stagnation_points()[0]
    return {"x": float(s[x]), "y": float(s[y])}


def _ex43():
    f = ff.Field(*F41)
    ax, ay, _ = f.at(f.acceleration(), x=2, y=3)
    return {"ax": ax, "ay": ay}


def _ex46():
    f = ff.Field(*F41)
    S = f.strain_rate()
    return {"exx": float(S[0, 0]), "eyy": float(S[1, 1]), "exy": float(S[0, 1]),
            "div": float(f.divergence()), "zeta": float(f.vorticity()[2])}


def _ex48():
    f = ff.Field("x**2", "-2*x*y - 1")
    return {"zeta_z": str(f.vorticity()[2]), "incompressible": str(f.is_incompressible())}


def _ex49():
    f = ff.Field("-m/(2*pi*r)", "0", coords="cylindrical")
    return {"zeta_z": str(f.vorticity()[2])}


def _ex94():
    f = ff.Field("a*x**2 + b*y**2 + c*z**2", "0", "a*x*z + b*y*z**2")
    v = f.missing_component("v")
    a, b = sp.Symbol("a", real=True), sp.Symbol("b", real=True)
    expected = -3 * a * x * y - b * y ** 2 * z
    return {"match": str(sp.simplify(v - expected) == 0)}


def _ex95():
    f = ff.Field("0", "K/r", coords="cylindrical")
    return {"div": str(f.divergence())}


def _ex97():
    a, b = sp.symbols("a b", real=True)
    f = ff.Field("a*(x**2*y + y**2)", "b*x*y**2", "c*x")
    sol = sp.solve(f.divergence().subs(x, 1).subs(y, 1) * 0 + sp.expand(f.divergence()), b)
    return {"b": str(sol[0])}


def _ex99():
    f = ff.Field("0.5*x + 1.5", "-0.5*y + 0.35*x")
    psi = f.stream_function()
    expected = 0.5 * x * y + 1.5 * y - 0.175 * x ** 2
    return {"match": str(sp.simplify(psi - expected) == 0)}


def _ex912():
    f = ff.Field("0", "K/r", coords="cylindrical")
    psi = f.stream_function()
    K = sp.Symbol("K", real=True)
    return {"match": str(sp.simplify(psi + K * sp.log(r)) == 0)}


def _ex913():
    a, b, c, rho = sp.symbols("a b c rho", positive=True)
    f = ff.Field("a*x + b", "-a*y + c*x")
    P = f.pressure_field()
    expected = rho * (-a ** 2 * x ** 2 / 2 - a ** 2 * y ** 2 / 2 - a * b * x + b * c * y - c ** 2 * x ** 2 / 2) \
        if False else None
    # check gradient reproduces the Euler equation instead of a hand-typed expression
    a_ = f.acceleration()
    ok = sp.simplify(sp.diff(P, x) + sp.Symbol("rho", positive=True) * a_[0]) == 0 and \
        sp.simplify(sp.diff(P, y) + sp.Symbol("rho", positive=True) * a_[1]) == 0
    return {"grad_ok": str(ok)}


def _ex103():
    om, rho, P0 = sp.symbols("omega rho P0", positive=True)
    # solid body rotation u_theta = omega r -> dP/dr = rho omega^2 r -> P = P0 + rho omega^2 r^2 / 2
    f = ff.Field("0", "omega*r", coords="cylindrical")
    om = f.loc["omega"]
    ar = f.acceleration()[0]
    s_ = sp.Symbol("s", positive=True)
    P = P0 + sp.integrate((-rho * ar).subs(r, s_), (s_, 0, r))
    return {"match": str(sp.simplify(P - (P0 + rho * om ** 2 * r ** 2 / 2)) == 0)}


def _ex107():
    # potential flow around a cylinder: Cp = 1 - 4 sin^2(theta) on the surface
    V, a = 1.0, 1.0
    pf = ff.superpose(("uniform", V, 0), ("doublet", 2 * math.pi * V * a * a, 0, 0))
    out = {}
    for deg in (0, 90, 30):
        tt = math.radians(deg)
        u, v = pf["velocity"](a * math.cos(tt) * 1.000001 + 1e-12, a * math.sin(tt) * 1.000001)
        out[f"Cp{deg}"] = 1 - (u * u + v * v) / V ** 2
    return out


def _ex109():
    w = water("50 degF")
    Re = si("5 mph") * si("16 ft") / w["nu"]
    return {"Re": Re}


def _ex1012():
    a = air(20)
    lam = ef.boundary_layer(1.52, 10.0, a["nu"], "laminar")
    tur = ef.boundary_layer(1.52, 10.0, a["nu"], "turbulent")
    tua = ef.boundary_layer(1.52, 10.0, a["nu"], "turbulent_1/7")
    return {"delta_lam_mm": lam.delta * 1e3, "delta_tur_b_mm": tur.delta * 1e3, "delta_tur_a_mm": tua.delta * 1e3}


CASES = [
    Case("Ex 4-1", 4, "example", "stagnation point of a velocity field", "FFE.Field", _ex41,
         {"x": -0.625, "y": 1.875}, 1e-9),
    Case("Ex 4-3", 4, "example", "material acceleration", "FFE.Field", _ex43, {"ax": 1.68, "ay": 0.72}, 1e-6),
    Case("Ex 4-6", 4, "example", "strain rates, volumetric strain, vorticity", "FFE.Field", _ex46,
         {"exx": 0.8, "eyy": -0.8, "exy": 0.0, "div": 0.0, "zeta": 0.0}, 1e-9),
    Case("Ex 4-8", 4, "example", "rotationality test", "FFE.Field", _ex48,
         {"zeta_z": "-2*y", "incompressible": "True"}),
    Case("Ex 4-9", 4, "example", "line sink irrotational", "FFE.Field", _ex49, {"zeta_z": "0"}),
    Case("Ex 4-2", 4, "example", "nozzle acceleration estimate", "UEE.user-equations",
         lambda: {"ax_fts2": to(solve(["Vin = Q/(pi*Din**2/4)", "Vout = Q/(pi*Dout**2/4)",
                                       "ax = (Vout**2 - Vin**2)/(2*L)"],
                                      {"Q": "0.00187 ft3/s", "Din": "0.0350 ft", "Dout": "0.182 in",
                                       "L": "0.325 ft"})["ax"], "ft/s2")}, {"ax_fts2": 160}, 0.01,
         note="1-D estimate a = (V_out² − V_in²)/2Δx; book: 160 ft/s² (≈ 5 g)"),
    Case("Ex 9-4", 9, "example", "missing velocity component (continuity)", "FFE.Field", _ex94, {"match": "True"}),
    Case("Ex 9-5", 9, "example", "vortex: continuity in cylindrical coords", "FFE.Field", _ex95, {"div": "0"}),
    Case("Ex 9-7", 9, "example", "condition for incompressibility", "FFE.Field", _ex97, {"b": "-a"}),
    Case("Ex 9-9", 9, "example", "stream function from velocity field", "FFE.Field", _ex99, {"match": "True"}),
    Case("Ex 9-12", 9, "example", "stream function of a line vortex", "FFE.Field", _ex912, {"match": "True"}),
    Case("Ex 9-13", 9, "example", "pressure field from Navier–Stokes", "FFE.Field", _ex913, {"grad_ok": "True"}),
    Case("Ex 10-2", 10, "example", "terminal velocity of volcanic ash (Stokes)", "EFE.terminal_velocity",
         lambda: {"V": ef.terminal_velocity("50 um", 1240, rho=0.8588, mu=1.474e-5, law="stokes").V},
         {"V": 0.115}, 0.01),
    Case("Ex 10-3", 10, "example", "pressure in solid-body rotation", "FFE.Field", _ex103, {"match": "True"}),
    Case("Ex 10-7", 10, "example", "potential flow over a cylinder: Cp", "FFE.superpose", _ex107,
         {"Cp0": 1.0, "Cp90": -3.0, "Cp30": 0.0}, 1e-3),
    Case("Ex 10-9", 10, "example", "laminar or turbulent boundary layer (canoe)", "EFE.Reynolds", _ex109,
         {"Re": 8.34e6}, 0.01),
    Case("Ex 10-12", 10, "example", "laminar vs turbulent BL thickness", "EFE.boundary_layer", _ex1012,
         {"delta_lam_mm": 7.46, "delta_tur_b_mm": 36.4, "delta_tur_a_mm": 33.8}, 0.005),
    Case("Ex 10-15", 10, "example", "wall drag from BL growth (1/8 law)", "UEE.user-equations",
         lambda: {"FD": solve(["FD = w*rho*U**2*4*(d2 - d1)/45"], {"w": 0.5, "rho": 1.204, "U": 10,
                                                                    "d2": 0.077, "d1": 0.042})["FD"]},
         {"FD": 0.19}, 0.02),
    Case("Ex 11-1", 11, "example", "car drag coefficient from wind tunnel", "UEE.drag_lift",
         lambda: {"CD": run("drag_lift", {"FD": "68 lbf", "A": "22.26 ft2", "rho": "0.07489 lbm/ft3",
                                          "V": "60 mph", "CL": 0})["CD"]}, {"CD": 0.34}, 0.01),
    Case("Ex 11-3", 11, "example", "flat plate drag (hot oil)", "EFE.flat_plate",
         lambda: (lambda r: {"FD": r.FD, "Cf": r.Cf})(ef.flat_plate(2, 5, b=1, rho=876, mu=0.2177)),
         {"FD": 58.0, "Cf": 0.00662}, 0.01),
    Case("Ex 11-5", 11, "example", "wing drag power", "UEE.user-equations",
         lambda: {"P_kW": solve(["P = FD*V"], {"FD": "16.9 kN", "V": 155})["P"] / 1e3}, {"P_kW": 2620}, 0.001),
    Case("Ex 11-6", 11, "example", "spinning tennis ball: lift vs weight", "UEE.drag_lift",
         lambda: {"FL_lbf": to(run("drag_lift", {"CL": 0.21, "A": math.pi * si("2.52 in") ** 2 / 4,
                                                 "rho": "0.0735 lbm/ft3", "V": "66 ft/s", "CD": 0})["FL"], "lbf")},
         {"FL_lbf": 0.036}, 0.03, note="C_L ≈ 0.21 read from Fig. 11-53 at spin ratio ωD/2V"),
    Case("Prob 11-54", 11, "problem", "laminar plate drag when V doubles", "EFE.flat_plate",
         lambda: {"ratio": ef.flat_plate(2, 1, rho=1, mu=1e-4).FD / ef.flat_plate(1, 1, rho=1, mu=1e-4).FD},
         {"ratio": 2.83}, 0.003),
    Case("Prob 11-67", 11, "problem", "Stokes settling of dust (updraft)", "EFE.terminal_velocity",
         lambda: {"V": ef.terminal_velocity("0.1 mm", 2100, rho=1.184, mu=1.849e-5, law="stokes").V},
         {"V": 0.62}, 0.01),
    Case("Prob 11-83", 11, "problem", "take-off speed with 20 % overload", "UEE.user-equations",
         lambda: {"V2": solve(["V2 = V1*sqrt(W2/W1)"], {"V1": 190, "W1": 1, "W2": 1.2})["V2"]}, {"V2": 208}, 0.003),
    Case("Prob 11-86", 11, "problem", "take-off speed with 100 empty seats", "UEE.user-equations",
         lambda: {"V2": solve(["V2 = V1*sqrt(m2/m1)"], {"V1": 250, "m1": 400000, "m2": 400000 - 100 * 140})["V2"]},
         {"V2": 246}, 0.003),
    Case("Prob 11-103", 11, "problem", "parachute terminal velocity", "UEE.user-equations",
         lambda: {"V": solve(["W = CD*A*rho*V**2/2", "A = pi*D**2/4"], {"W": 950, "CD": 1.3, "rho": 1.2,
                                                                        "D": 8})["V"]}, {"V": 4.9}, 0.01,
         note="C_D = 1.3 for a parachute (Table 11-2)"),
]
