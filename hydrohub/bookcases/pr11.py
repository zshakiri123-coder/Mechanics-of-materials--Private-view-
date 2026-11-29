"""Chapter 11 end-of-chapter problems (drag & lift).

Charts (C_D vs Re, C_L vs spin ratio, airfoil polars) cannot be read from the PDF text: where the book's
method reads a chart, the case is RFI unless the statement itself gives C_D."""
import math
from . import P, RFI
from ..core.units import si, to
from ..core.props import air, water, engine_oil, std_atmosphere
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines import external_flow as ef

g = 9.81
CHART = "requires a value read from a chart (Fig. 11-34/11-45/11-53 or Tables 11-1/11-2) not legible in the PDF text"
TR = "statement truncated in the PDF text"


def mixed_cf(Re):
    return 0.074 / Re ** 0.2 - 1742 / Re if Re > 5e5 else 1.328 / math.sqrt(Re)


def drag(CD, A, rho, V):
    return run("drag_lift", {"CD": CD, "CL": 0, "A": A, "rho": rho, "V": V})["FD"]


CASES = [
    P("11-21", "car drag coefficient from tunnel force", "UEE.drag_lift",
      lambda: {"CD": run("drag_lift", {"FD": 300, "A": 1.40 * 1.65, "rho": air(25)["rho"], "V": "90 km/h", "CL": 0})["CD"]},
      {"CD": 0.35}, tol=0.01),
    P("11-22", "relative upstream velocity with wind", "UEE.user-equations",
      lambda: {k: solve(["Vr = Vc + Vw"], {"Vc": 80, "Vw": w})["Vr"] for k, w in (("calm", 0), ("head", 30), ("tail", -50))},
      ref=lambda: {"calm": 80.0, "head": 110.0, "tail": 30.0}),
    P("11-23", "drag & lift from resultant force", "UEE.user-equations",
      lambda: (lambda r: {"FD": r["FD"], "FL": r["FL"]})(solve(["FD = FR*cos(a)", "FL = FR*sin(a)"], {"FR": 700, "a": "35 deg"})),
      ref=lambda: {"FD": 700 * math.cos(math.radians(35)), "FL": 700 * math.sin(math.radians(35))}),
    RFI("11-24", "sphere friction drag", TR + " (book answer 0.0115)"),
    RFI("11-25E", "frontal-area fuel savings", TR), RFI("11-26E", "fuel vs frontal area", TR),
    P("11-27", "circular sign: drag & base moment (disk C_D = 1.1)", "UEE.drag_lift",
      lambda: (lambda F: {"F": F, "M": F * 1.75})(drag(1.1, math.pi * 0.25 ** 2, 100000 / (287 * 283.15), "150 km/h")),
      ref=lambda: (lambda F: {"F": F, "M": F * 1.75})(1.1 * math.pi * 0.0625 * (100000 / (287 * 283.15)) * (150 / 3.6) ** 2 / 2)),
    P("11-28E", "billboard wind force", "UEE.drag_lift",
      lambda: {"F": to(drag(2.0, si("160 ft2"), si("14.3 psi") / (287 * si("40 degF")), "90 mph"), "lbf")}, {"F": 6684},
      tol=0.01, note="C_D = 2.0 (flat plate normal to flow, Table 11-2); air at 14.3 psia, 40 °F"),
    RFI("11-29", "taxi roof sign", TR),
    RFI("11-30", "RV water tank (two orientations)", CHART + " (book answers 1.67 kW, 7.55 kW)"),
    RFI("11-31E", "fuel use vs speed", TR),
    P("11-32", "plastic sphere terminal velocity in water", "EFE.terminal_velocity",
      lambda: {"V": ef.terminal_velocity("4 mm", 1150, rho=water(20)["rho"], mu=water(20)["mu"]).V},
      ref=lambda: {"V": _morrison(0.004, 1150, water(20)["rho"], water(20)["mu"])}, tol=0.05,
      note="engine: Clift–Gauvin standard drag curve; reference: Morrison (2013) correlation (independent)"),
    RFI("11-33", "semi overturning wind", TR),
    P("11-34", "bicyclist terminal speed downhill", "UEE.user-equations",
      lambda: {k: 3.6 * solve(["m*g*sin(a) = CD*A*rho*V**2/2"], {"m": 95, "g": g, "a": "12 deg", "CD": cd, "A": A,
                                                                  "rho": 1.25})["V"] for k, cd, A in (("up", 1.1, 0.45), ("race", 0.9, 0.40))},
      {"up": 90, "race": 106}, tol=0.01, note="air density 1.25 kg/m³"),
    RFI("11-35", "cup anemometer", TR), RFI("11-36", "anemometer torque vs speed", TR),
    P("11-37E", "towing a submerged sphere (turbulent C_D = 0.2)", "UEE.drag_lift",
      lambda: (lambda F: {"F": to(F, "lbf"), "P_hp": to(F * si("12 ft/s"), "hp")})(
          drag(0.2, math.pi * si("5 ft") ** 2 / 4, "62.4 lbm/ft3", "12 ft/s")),
      ref=lambda: (lambda F: {"F": F, "P_hp": F * 12 / 550})(0.2 * math.pi * 6.25 * 62.4 / 32.174 * 144 / 2)),
    RFI("11-38", "car power: drag + rolling", TR), RFI("11-39", "power vs speed", TR),
    P("11-40", "submarine power in water and air (ellipsoid C_D = 0.1)", "UEE.drag_lift",
      lambda: {f"P_{n}": drag(0.1, math.pi * 6.25, rho, "40 km/h") * 40 / 3.6 for n, rho in (("sea", 1025), ("air", 1.30))},
      ref=lambda: {f"P_{n}": 0.1 * math.pi * 6.25 * rho * (40 / 3.6) ** 3 / 2 for n, rho in (("sea", 1025), ("air", 1.30))},
      note="ellipsoid L/D = 5, turbulent: C_D ≈ 0.1 (Table 11-2)"),
    RFI("11-41", "garbage can tipping", "drag coefficient truncated (book answer 186 km/h)"),
    RFI("11-42E", "sunroof power penalty", TR),
    RFI("11-47E", "light-oil plate drag", "oil properties truncated"),
    P("11-48", "Denver plate drag, two orientations", "EFE.flat_plate",
      lambda: {k: ef.flat_plate(6, L, b=b, rho=83400 / (287 * 298.15), mu=air(25)["mu"]).FD for k, L, b in (("a", 8, 2.5), ("b", 2.5, 8))},
      ref=lambda: (lambda rho, nu: {k: mixed_cf(6 * L / nu) * L * b * rho * 18 for k, L, b in (("a", 8, 2.5), ("b", 2.5, 8))})(
          83400 / (287 * 298.15), air(25)["mu"] / (83400 / (287 * 298.15)))),
    P("11-49", "wind friction drag on a wall", "EFE.flat_plate",
      lambda: {"F": ef.flat_plate("55 km/h", 10, b=4, rho=air(5)["rho"], mu=air(5)["mu"]).FD},
      ref=lambda: (lambda V: {"F": mixed_cf(V * 10 / air(5)["nu"]) * 40 * air(5)["rho"] * V * V / 2})(55 / 3.6)),
    P("11-50E", "local friction coefficient along a plate (plot data)", "EFE.boundary_layer",
      lambda: {f"cf{x}": ef.boundary_layer(f"{x} ft", "25 ft/s", air("70 degF")["nu"]).Cf_x for x in (1, 10)},
      ref=lambda: {f"cf{x}": 0.664 / math.sqrt(si("25 ft/s") * si(f"{x} ft") / air("70 degF")["nu"]) for x in (1, 10)}),
    RFI("11-51", "plastic sheet cooling", TR),
    P("11-52", "train roof friction drag", "EFE.flat_plate",
      lambda: {"F": ef.flat_plate("70 km/h", 8, b=3.2, rho=air(25)["rho"], mu=air(25)["mu"]).FD},
      ref=lambda: (lambda V: {"F": mixed_cf(V * 8 / air(25)["nu"]) * 25.6 * air(25)["rho"] * V * V / 2})(70 / 3.6)),
    P("11-53", "counterweight for plate drag (both sides)", "EFE.flat_plate",
      lambda: {"dm_g": 1000 * ef.flat_plate(10, 0.5, b=0.5, rho=air(25)["rho"], mu=air(25)["mu"], sides=2).FD / g},
      ref=lambda: {"dm_g": 1000 * 2 * 1.328 / math.sqrt(10 * 0.5 / air(25)["nu"]) * 0.25 * air(25)["rho"] * 50 / g}),
    P("11-55E", "refrigeration truck: turbulent friction drag & power", "EFE.flat_plate",
      lambda: (lambda F: {"F": to(F, "lbf"), "P_hp": to(F * si("65 mph"), "hp")})(
          ef.flat_plate("65 mph", "20 ft", b=si("25 ft"), rho=air("80 degF")["rho"], mu=air("80 degF")["mu"], regime="turbulent").FD),
      ref=lambda: (lambda V, L: (lambda F: {"F": F / 4.4482216, "P_hp": F * V / 745.7})(
          0.074 / (V * L / air("80 degF")["nu"]) ** 0.2 * (25 * 0.3048) * L * air("80 degF")["rho"] * V * V / 2))(
          si("65 mph"), si("20 ft"))),
    P("11-56E", "truck drag vs speed (parametric)", "EFE.flat_plate",
      lambda: {"F100": to(ef.flat_plate("100 mph", "20 ft", b=si("25 ft"), rho=air("80 degF")["rho"], mu=air("80 degF")["mu"],
                                        regime="turbulent").FD, "lbf")},
      ref=lambda: (lambda V, L: {"F100": 0.074 / (V * L / air("80 degF")["nu"]) ** 0.2 * (25 * 0.3048) * L *
                                 air("80 degF")["rho"] * V * V / 2 / 4.4482216})(si("100 mph"), si("20 ft"))),
    P("11-57", "transition location & BL thickness (air)", "EFE.boundary_layer",
      lambda: (lambda x: {"x": x, "delta_mm": 1e3 * ef.boundary_layer(x, 8, air(25)["nu"]).delta})(5e5 * air(25)["nu"] / 8),
      ref=lambda: (lambda x: {"x": x, "delta_mm": 1e3 * 4.91 * x / math.sqrt(5e5)})(5e5 * air(25)["nu"] / 8)),
    P("11-58", "transition location & BL thickness (water)", "EFE.boundary_layer",
      lambda: (lambda x: {"x": x, "delta_mm": 1e3 * ef.boundary_layer(x, 8, water(25)["nu"]).delta})(5e5 * water(25)["nu"] / 8),
      ref=lambda: (lambda x: {"x": x, "delta_mm": 1e3 * 4.91 * x / math.sqrt(5e5)})(5e5 * water(25)["nu"] / 8)),
    P("11-62E", "river drag on a submerged pipe", "EFE.body_drag",
      lambda: {"F": to(ef.body_drag("cylinder", "10 ft/s", "1.2 in", rho=water("70 degF")["rho"], mu=water("70 degF")["mu"],
                                    L="105 ft", CD=1.3).FD, "lbf")}, {"F": 1320}, tol=0.01,
      note="C_D = 1.3 read from Fig. 11-34 at Re ≈ 9×10⁴ (book's chart value); White's fit gives ≈1.0"),
    P("11-63", "wind drag on a steam pipe per metre (C_D ≈ 1.2)", "EFE.body_drag",
      lambda: {"F": ef.body_drag("cylinder", "50 km/h", 0.08, rho=air(5)["rho"], mu=air(5)["mu"], L=1, CD=1.2).FD},
      ref=lambda: {"F": 1.2 * 0.08 * air(5)["rho"] * (50 / 3.6) ** 2 / 2}, note="C_D from Fig. 11-34 at Re ≈ 8×10⁴"),
    P("11-64E", "drag on two outstretched arms", "EFE.body_drag",
      lambda: {"F": to(ef.body_drag("cylinder", "20 mph", "3 in", rho=air("60 degF")["rho"], mu=air("60 degF")["mu"], L="4 ft",
                                    CD=1.0).FD, "lbf")}, {"F": 1.02}, tol=0.02, note="C_D = 1.0 from Fig. 11-34 (Re ≈ 4.6×10⁴)"),
    P("11-65", "wind drag on a transmission line", "EFE.body_drag",
      lambda: {"F": ef.body_drag("cylinder", "40 km/h", 0.006, rho=air(15)["rho"], mu=air(15)["mu"], L=120, CD=1.0).FD},
      ref=lambda: {"F": 1.0 * 0.72 * air(15)["rho"] * (40 / 3.6) ** 2 / 2}, note="C_D ≈ 1.0 at Re ≈ 4.5×10³ (Fig. 11-34)"),
    P("11-66", "hailstone terminal velocity", "EFE.terminal_velocity",
      lambda: {"V": run("terminal_velocity", {"rho_p": 910, "rho": air(5)["rho"], "Vol": math.pi * 0.008 ** 3 / 6,
                                              "CD": 0.5, "A": math.pi * 0.008 ** 2 / 4})["V"]},
      ref=lambda: {"V": math.sqrt(4 * g * 0.008 * (910 - air(5)["rho"]) / (3 * 0.5 * air(5)["rho"]))},
      note="book method C_D = 0.5 (Table 11-2); with the standard drag curve C_D(Re ≈ 7×10³) ≈ 0.40 the engine gives 13.6 m/s"),
    P("11-68", "dust settling time from 350 m (Stokes)", "EFE.terminal_velocity",
      lambda: (lambda V: {"V": V, "t_min": 350 / V / 60})(ef.terminal_velocity("0.05 mm", 1800, rho=air(15)["rho"], mu=air(15)["mu"],
                                                                            law="stokes").V),
      ref=lambda: (lambda V: {"V": V, "t_min": 350 / V / 60})((1800 - air(15)["rho"]) * g * 0.05e-3 ** 2 / (18 * air(15)["mu"]))),
    RFI("11-69", "log on a crane", CHART), RFI("11-70", "ping-pong ball in an air jet", TR),
    RFI("11-82", "spinning tennis ball", CHART),
    P("11-84", "take-off speed, time and runway at 1600 m", "UEE.user-equations + SSOT.std_atmosphere",
      lambda: (lambda k: {"V": 220 * k, "t": 15 * k, "dL": (220 * k / 3.6 * 15 * k - 220 / 3.6 * 15) / 2})(
          math.sqrt(std_atmosphere(0)["rho"] / std_atmosphere(1600)["rho"])),
      ref=lambda: (lambda k: {"V": 220 * k, "t": 15 * k, "dL": 220 / 3.6 * 15 * (k * k - 1) / 2})(
          math.sqrt(1.225 / (std_atmosphere(1600)["P"] / (287.05 * std_atmosphere(1600)["T"])))),
      note="constant acceleration, V ∝ ρ^(−1/2)"),
    P("11-85E", "fuel rate at higher altitude (same speed)", "SSOT.std_atmosphere",
      lambda: {"q": 5 * std_atmosphere("30000 ft")["rho"] / std_atmosphere("10000 ft")["rho"]},
      ref=lambda: {"q": 5 * 0.4583 / 0.9046}, tol=0.01, note="fuel ∝ drag ∝ ρ at fixed speed; ISA densities"),
    P("11-87", "take-off speed vs passengers (parametric)", "UEE.user-equations",
      lambda: {f"V{n}": solve(["V = V0*sqrt(m/m0)"], {"V0": 250, "m0": 400000, "m": 400000 - (400 - n) * 140})["V"] for n in (0, 400)},
      ref=lambda: {f"V{n}": 250 * math.sqrt((400000 - (400 - n) * 140) / 400000) for n in (0, 400)}),
    P("11-88", "small aircraft take-off speed & wing loading", "UEE.user-equations",
      lambda: (lambda r: {"V_kmh": 3.6 * r["V"], "WL": r["WL"]})(
          solve(["m*g = CL*S*rho*V**2/2", "WL = m*g/S"], {"m": 2800, "g": g, "CL": 0.45, "S": 30, "rho": 1.225})),
      ref=lambda: {"V_kmh": 3.6 * math.sqrt(2 * 2800 * g / (1.225 * 0.45 * 30)), "WL": 2800 * g / 30}),
    RFI("11-89", "airplane lift/drag coefficients", TR + " (answer 0.65 N printed here belongs to 11-94)"),
    RFI("11-90", "airfoil L/D vs angle", CHART), RFI("11-91", "NACA 23012 take-off/stall speed", CHART + " (94, 67.4 km/h)"),
    P("11-92", "take-off speed 20 % over stall", "UEE.user-equations",
      lambda: {"V_kmh": 1.2 * 3.6 * solve(["m*g = CL*S*rho*V**2/2"], {"m": 50000, "g": g, "CL": 3.2, "S": 300, "rho": 1.225})["V"]},
      ref=lambda: {"V_kmh": 1.2 * 3.6 * math.sqrt(2 * 50000 * g / (1.225 * 3.2 * 300))}),
    RFI("11-93E", "spinning ball in water", CHART),
    P("11-94", "engine-block bottom friction drag (turbulent)", "EFE.flat_plate",
      lambda: {"F": ef.flat_plate("85 km/h", 0.7, b=0.6, rho=air(15)["rho"], mu=air(15)["mu"], regime="turbulent").FD}, {"F": 0.65},
      tol=0.02, note="answer printed beside Prob. 11-89 in the two-column PDF"),
    P("11-95", "BL thickness at the plate end for air, water, oil (plot data)", "EFE.boundary_layer",
      lambda: {k: ef.boundary_layer(2.5, 3, nu).delta for k, nu in (("air", air(20)["nu"]), ("water", water(20)["nu"]),
                                                                     ("oil", engine_oil(20)["nu"]))},
      ref=lambda: {k: 4.91 * 2.5 / math.sqrt(3 * 2.5 / nu) for k, nu in (("air", air(20)["nu"]), ("water", water(20)["nu"]),
                                                                         ("oil", engine_oil(20)["nu"]))},
      note="laminar Blasius relation at x = 2.5 m (air and water exceed Re_cr there; laminar value shown for the plot)"),
    P("11-96E", "minivan top & sides turbulent friction drag", "EFE.flat_plate",
      lambda: {"F": to(ef.flat_plate("60 mph", "11 ft", b=si("12.4 ft"), rho=air("80 degF")["rho"], mu=air("80 degF")["mu"],
                                     regime="turbulent").FD, "lbf")},
      ref=lambda: (lambda V, L: {"F": 0.074 / (V * L / air("80 degF")["nu"]) ** 0.2 * si("12.4 ft") * L * air("80 degF")["rho"] *
                                 V * V / 2 / 4.4482216})(si("60 mph"), si("11 ft"))),
    RFI("11-97", "spherical tank wind drag", CHART + " (Re ≈ 6×10⁵, drag crisis region; book 3.5 N)"),
    P("11-99", "boat bottom friction drag & power", "EFE.flat_plate",
      lambda: (lambda F: {"F": F, "P_kW": F * 30 / 3.6 / 1e3})(ef.flat_plate("30 km/h", 2, b=1.5, rho=water(15)["rho"], mu=water(15)["mu"]).FD),
      ref=lambda: (lambda V: (lambda F: {"F": F, "P_kW": F * V / 1e3})(mixed_cf(V * 2 / water(15)["nu"]) * 3 * water(15)["rho"] * V * V / 2))(30 / 3.6)),
    RFI("11-101E", "airliner flaps", TR), RFI("11-102", "spinning ball drag increase", CHART),
    RFI("11-104", "tractor-trailer top speed", TR + " (book 133 km/h)"), RFI("11-105", "Stokes viscometer", TR),
    P("11-106", "Stokes settling of aluminium balls in glycerin", "EFE.terminal_velocity",
      lambda: {f"V{d}": ef.terminal_velocity(f"{d} mm", 2600, rho=1274, mu=1.0, law="stokes").V for d in (2, 4, 10)},
      ref=lambda: {f"V{d}": (2600 - 1274) * g * (d / 1000) ** 2 / 18 for d in (2, 4, 10)}),
    P("11-107", "settling with Oseen-type correction F = 3πμDV + (9π/16)ρV²D²", "UEE.user-equations",
      lambda: {f"V{d}": solve(["3*pi*mu*D*V + (9*pi/16)*rho*V**2*D**2 = (rs - rho)*g*pi*D**3/6"],
                              {"mu": 1.0, "D": d / 1000, "rho": 1274, "rs": 2600, "g": g}, bounds={"V": (1e-9, 10)})["V"] for d in (2, 4, 10)},
      ref=lambda: {f"V{d}": (lambda A, B, C: (-B + math.sqrt(B * B - 4 * A * C)) / (2 * A))(
          9 * math.pi / 16 * 1274 * (d / 1000) ** 2, 3 * math.pi * 1.0 * d / 1000, -(1326) * g * math.pi * (d / 1000) ** 3 / 6)
          for d in (2, 4, 10)}, note="fluid density used in the quadratic term"),
    P("11-108", "aluminium ball in 40 °C oil (Stokes check)", "EFE.terminal_velocity",
      lambda: (lambda r: {"V": r.V, "Re": r.Re})(ef.terminal_velocity("2 mm", 2700, rho=876, mu=0.2177, law="stokes")),
      ref=lambda: (lambda V: {"V": V, "Re": 876 * V * 0.002 / 0.2177})((2700 - 876) * g * 4e-6 / (18 * 0.2177))),
    P("11-109", "engine oil: transition distance & BL thickness", "EFE.boundary_layer",
      lambda: (lambda x: {"x": x, "delta": ef.boundary_layer(x, 4, engine_oil(40)["nu"]).delta})(5e5 * engine_oil(40)["nu"] / 4),
      ref=lambda: (lambda x: {"x": x, "delta": 4.91 * x / math.sqrt(5e5)})(5e5 * engine_oil(40)["nu"] / 4)),
]


def _morrison(D, rho_p, rho, mu):
    from scipy.optimize import brentq

    def f(V):
        Re = rho * V * D / mu
        CD = (24 / Re + 2.6 * (Re / 5) / (1 + (Re / 5) ** 1.52) + 0.411 * (Re / 263000) ** -7.94 /
              (1 + (Re / 263000) ** -8) + 0.25 * (Re / 1e6) / (1 + Re / 1e6))
        return (rho_p - rho) * g * math.pi * D ** 3 / 6 - CD * math.pi * D * D / 4 * rho * V * V / 2
    return brentq(f, 1e-6, 10)
