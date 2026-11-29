"""Chapter 8 end-of-chapter problems (pipe flow, minor losses, networks, flow meters).

Independent reference calculations use the explicit Swamee–Jain friction factor and closed-form
laminar relations; the engines use iterated Colebrook (UEE/PNE)."""
import math
import numpy as np
from . import P, RFI
from ..core.units import si, to
from ..core.props import water, air, engine_oil, ROUGHNESS
from ..engines.relations import run
from ..engines.equation_engine import solve
from ..engines.pipe_network import Network
from ..engines.tanks import drain

g = 9.81
CI, SS, GI, CS = ROUGHNESS["cast_iron"], ROUGHNESS["stainless_steel"], ROUGHNESS["galvanized_iron"], ROUGHNESS["commercial_steel"]
FIG = "data only in the figure / truncated statement"


def sj(Re, rr):
    """Swamee–Jain explicit Darcy friction factor (independent of the engine's Colebrook)."""
    if Re < 2300:
        return 64 / Re
    return 0.25 / math.log10(rr / 3.7 + 5.74 / Re ** 0.9) ** 2


def ref_pipe(Q, D, L, rho, mu, eps=0.0, K=0.0):
    A = math.pi * D * D / 4; V = Q / A; Re = rho * V * D / mu
    f = sj(Re, eps / D)
    hL = (f * L / D + K) * V * V / (2 * g)
    return {"V": V, "Re": Re, "f": f, "hL": hL, "dP": rho * g * hL, "W": Q * rho * g * hL}


def pipe(**k):
    return run("pipe", k)


def par(rho, mu, zA, zB, pipes, pump=None):
    n = Network(rho=rho, mu=mu)
    n.reservoir("A", zA).reservoir("B", zB).junction("J", 0)
    if pump:
        n.pump("P", "A", "J", **pump)
        up = "J"
    else:
        up = "A"
    for name, L, D, eps, K in pipes:
        n.pipe(name, up, "B", L, D, eps=eps, K=K)
    return n.solve()["links"]


W10, W15, W20, W40, W60 = water(10), water(15), water(20), water(40), water(60)
OIL20, OIL40 = engine_oil(20), engine_oil(40)

CASES = [
    P("8-30", "oil discharge through a small laminar pipe", "UEE.pipe_reservoirs",
      lambda: {"Q": run("pipe_reservoirs", {"z1": 3, "z2": 0, "D": "5 mm", "L": 40, "K": 1.0, "rho": 850,
                                            "mu": 850 * 0.00062})["Q"]},
      ref=lambda: (lambda V: {"Q": V * math.pi * 0.005 ** 2 / 4})(3 * g * 0.005 ** 2 / (32 * 0.00062 * 40)), tol=0.01,
      note="reference neglects the exit kinetic energy (it is <0.1 %)"),
    P("8-31", "laminar flow in a 2-mm tube", "UEE.pipe",
      lambda: (lambda r: {"dP_kPa": r["dP"] / 1e3, "hL": r["hL"], "W": r["Wpump"]})(
          pipe(V=1.2, D="0.2 cm", L=15, rho=999.7, mu=1.307e-3)), {"dP_kPa": 188, "hL": 19.2, "W": 0.71}, tol=0.01,
      note="answers (a) 188 kPa, (b) 19.2 m, (c) 0.71 W printed in the adjacent column"),
    P("8-32", "stainless-steel pipe: ΔP, head loss, power", "UEE.pipe",
      lambda: (lambda r: {"dP": r["dP"], "hL": r["hL"], "W": r["Wpump"]})(
          pipe(Q="8 L/s", D="4 cm", L=30, rho=999.1, mu=1.138e-3, eps=SS)),
      ref=lambda: (lambda r: {"dP": r["dP"], "hL": r["hL"], "W": r["W"]})(ref_pipe(0.008, 0.04, 30, 999.1, 1.138e-3, SS)),
      tol=0.02),
    P("8-33E", "minimum plastic duct diameter (air 100 °F)", "UEE.pipe",
      lambda: {"D_ft": to(pipe(Q="12 ft3/s", hL="50 ft", L="400 ft", rho=air("100 degF")["rho"],
                               mu=air("100 degF")["mu"], eps=0)["D"], "ft")},
      ref=lambda: (lambda Q, L, h, nu: {"D_ft": 0.66 * (nu * Q ** 9.4 * (L / (g * h)) ** 5.2) ** 0.04 / 0.3048})(
          si("12 ft3/s"), si("400 ft"), si("50 ft"), air("100 degF")["nu"]), tol=0.02,
      note="reference: Swamee–Jain explicit design formula"),
    P("8-35", "laminar profile: average, maximum velocity & flow rate", "UEE.user-equations",
      lambda: (lambda r: {"Vavg": r["Vavg"], "Q": r["Q"]})(solve(["Vavg = umax/2", "Q = Vavg*pi*R**2"], {"umax": 4, "R": 0.02})),
      ref=lambda: {"Vavg": 2.0, "Q": 2 * math.pi * 0.0004}),
    P("8-36", "same profile, R = 7 cm", "UEE.user-equations",
      lambda: {"Q": solve(["Vavg = umax/2", "Q = Vavg*pi*R**2"], {"umax": 4, "R": 0.07})["Q"]},
      ref=lambda: {"Q": 2 * math.pi * 0.0049}),
    P("8-37", "air solar collector pressure drop (parallel plates)", "UEE.pipe",
      lambda: {"dP": run("duct", {"Q": 0.15, "A": 0.03, "Dh": 4 * 0.03 / 2.06, "L": 5, "rho": air(45)["rho"],
                                   "mu": air(45)["mu"]})["dP"]}, {"dP": 29},
      tol=0.05, note="ENGINE ≠ BOOK: with D_h = 4A/P and Colebrook (smooth) the engine gets ≈32 Pa; the book's 29 Pa "
                     "implies a lower friction factor than any standard smooth-pipe correlation at Re ≈ 1.7×10⁴"),
    P("8-38", "oil pipeline pumping power (laminar)", "UEE.pipe",
      lambda: {"W": pipe(V=0.5, D=0.4, L=300, rho=894, mu=2.33)["Wpump"]},
      ref=lambda: {"W": 32 * 2.33 * 300 * 0.5 / 0.16 * 0.5 * math.pi * 0.04}),
    P("8-39", "laminar head loss when V doubles", "UEE.pipe",
      lambda: {"ratio": pipe(V=0.2, D=0.01, L=1, rho=1000, mu=0.05)["hL"] / pipe(V=0.1, D=0.01, L=1, rho=1000, mu=0.05)["hL"]},
      ref=lambda: {"ratio": 2.0}),
    P("8-40", "turbulent head-loss scaling", "UEE.user-equations",
      lambda: {"smooth": solve(["r = 2**(2 - 0.2)"], {})["r"], "rough": 4.0}, ref=lambda: {"smooth": 2 ** 1.8, "rough": 4.0},
      note="f = 0.184Re^−0.2 ⇒ h_L ∝ V^1.8; fully rough ⇒ ∝ V²"),
    P("8-42E", "copper tube pumping power per ft", "UEE.pipe",
      lambda: {"W_per_ft": pipe(Q=si("1.2 lbm/s") / si("62.36 lbm/ft3"), D="0.75 in", L="1 ft", rho="62.36 lbm/ft3",
                                mu="7.536e-4 lbm/ft*s", eps=ROUGHNESS["copper"])["Wpump"]},
      ref=lambda: {"W_per_ft": ref_pipe(si("1.2 lbm/s") / si("62.36 lbm/ft3"), si("0.75 in"), si("1 ft"), si("62.36 lbm/ft3"),
                                        si("7.536e-4 lbm/ft*s"), ROUGHNESS["copper"])["W"]}, tol=0.02),
    RFI("8-43", "oil discharge pipe", FIG),
    P("8-44", "glycerin pipe: upstream pressure & level-pressure angle", "UEE.pipe_laminar_inclined",
      lambda: (lambda r: {"P_kPa": 100 + r["dP"] / 1e3, "theta": math.degrees(math.asin(r["dP"] / (1252 * g * 25)))})(
          pipe(Q="0.035 L/s", D="2 cm", L=25, rho=1252, mu=0.27)),
      ref=lambda: (lambda V: (lambda dP: {"P_kPa": 100 + dP / 1e3, "theta": math.degrees(math.asin(dP / (1252 * g * 25)))})(
          32 * 0.27 * 25 * V / 0.0004))(0.035e-3 / (math.pi * 0.0001))),
    P("8-45", "rectangular heating duct ΔP and head loss", "UEE.pipe",
      lambda: (lambda a: (lambda r: {"dP": r["dP"], "hL": r["hL"]})(
          run("duct", {"Q": 0.5, "A": 0.06, "Dh": 0.24, "L": 40, "rho": a["rho"], "mu": a["mu"], "eps": CS})))(air(40, "105 kPa")),
      {"dP": 128, "hL": 93.8}, tol=0.04,
      note="ENGINE ≠ BOOK: ΔP agrees (≈131 vs 128 Pa) but the printed head loss 93.8 m is inconsistent with "
           "h_L = ΔP/(ρg) ≈ 11 m (engine: duct template, V from the actual area, f from D_h)"),
    P("8-46", "glycerin pressure drop per 10 m (laminar)", "UEE.pipe",
      lambda: {"dP": pipe(V=3.5, D="5 cm", L=10, rho=1252, mu=0.27)["dP"]}, ref=lambda: {"dP": 32 * 0.27 * 10 * 3.5 / 0.0025}),
    P("8-47", "glycerin ΔP vs diameter at fixed Q (parametric)", "UEE.pipe",
      lambda: {f"dP{d}": pipe(Q=3.5 * math.pi * 0.025 ** 2, D=d / 100, L=10, rho=1252, mu=0.27)["dP"] for d in (5, 10)},
      ref=lambda: {f"dP{d}": 128 * 0.27 * 10 * 3.5 * math.pi * 0.025 ** 2 / (math.pi * (d / 100) ** 4) for d in (5, 10)}),
    P("8-48E", "square steel duct: ΔP and head loss per ft", "UEE.pipe",
      lambda: (lambda a: (lambda r: {"dP": to(r["dP"], "lbf/ft2"), "hL": to(r["hL"], "ft")})(
          run("duct", {"Q": "1200 cfm", "A": "1 ft2", "Dh": "1 ft", "L": "1 ft", "rho": a["rho"], "mu": a["mu"], "eps": CS})))(
          air("60 degF")),
      ref=lambda: (lambda a: (lambda V: (lambda Re: (lambda f: {"dP": to(f * a["rho"] * V * V / 2, "lbf/ft2"),
                                                                "hL": to(f * V * V / (2 * g), "ft")})(sj(Re, CS / 0.3048)))(
          a["rho"] * V * 0.3048 / a["mu"]))(si("20 ft/s")))(air("60 degF")), tol=0.03,
      note="square duct: V = Q/A (20 ft/s), friction from D_h = 1 ft"),
    P("8-49", "liquid ammonia in a copper tube", "UEE.pipe",
      lambda: (lambda r: {"dP_kPa": r["dP"] / 1e3, "hL": r["hL"], "W_kW": r["Wpump"] / 1e3})(
          pipe(Q=0.15 / 665.1, D="5 mm", L=30, rho=665.1, mu=2.361e-4, eps=ROUGHNESS["copper"])),
      {"dP_kPa": 4792, "hL": 743, "W_kW": 1.08}, tol=0.02, note="ammonia at −20 °C: ρ = 665.1 kg/m³, μ = 2.361×10⁻⁴ Pa·s"),
    P("8-58", "flow through a bottom hole: rounded vs sharp entrance", "UEE.user-equations",
      lambda: {k: solve(["z = (1 + K)*V**2/(2*g)", "Q = V*pi*D**2/4"], {"z": 3, "K": K, "g": g, "D": 0.015})["Q"]
               for k, K in (("rounded", 0.03), ("sharp", 0.5))},
      ref=lambda: {k: math.sqrt(2 * g * 3 / (1 + K)) * math.pi * 0.015 ** 2 / 4 for k, K in (("rounded", 0.03), ("sharp", 0.5))}),
    P("8-59", "actual / ideal flow ratio, sharp hole", "UEE.user-equations",
      lambda: {"ratio": solve(["r = sqrt(1/(1 + K))"], {"K": 0.5})["r"]}, ref=lambda: {"ratio": 1 / math.sqrt(1.5)}),
    P("8-60", "actual / ideal flow ratio, slightly rounded", "UEE.user-equations",
      lambda: {"ratio": solve(["r = sqrt(1/(1 + K))"], {"K": 0.12})["r"]}, ref=lambda: {"ratio": 1 / math.sqrt(1.12)}),
    P("8-68", "pump + two parallel plastic pipes", "PNE.Network",
      lambda: (lambda L: {"Q1": L["1"]["Q"], "Q2": L["2"]["Q"]})(
          par(W20["rho"], W20["mu"], 2, 9, [("1", 25, 0.03, 0, 0), ("2", 25, 0.05, 0, 0)], pump={"power": 7000, "eff": 0.68})),
      ref=lambda: (lambda r: {"Q1": r["Q1"], "Q2": r["Q2"]})(solve(
          ["hp = W/(rho*g*(Q1 + Q2))", "hp = dz + h", "h = fHaaland(rho*Q1/(pi*D1**2/4)*D1/mu, 0)*L/D1*(Q1/(pi*D1**2/4))**2/(2*g)",
           "h = fHaaland(rho*Q2/(pi*D2**2/4)*D2/mu, 0)*L/D2*(Q2/(pi*D2**2/4))**2/(2*g)"],
          {"W": 4760, "rho": W20["rho"], "g": g, "dz": 7, "D1": 0.03, "D2": 0.05, "mu": W20["mu"], "L": 25},
          guesses={"Q1": 0.004, "Q2": 0.015, "hp": 20, "h": 13})), tol=0.02,
      note="reference: Haaland friction factor, simultaneous Newton solution"),
    P("8-70", "tank draining through a sharp orifice", "TKE.drain",
      lambda: (lambda r: {"V0": r.V0, "t": r.t})(drain(3, 0.1, 2, K=0.5)),
      ref=lambda: {"V0": math.sqrt(2 * g * 2 / 1.5), "t": 900 * math.sqrt(2 * 2 / g) * math.sqrt(1.5)}),
    P("8-71", "tank draining through a 100-m pipe", "TKE.drain",
      lambda: (lambda r: {"V0": r.V0, "t": r.t})(drain(3, 0.1, 2, K=0.5, fLD=15)),
      ref=lambda: {"V0": math.sqrt(2 * g * 2 / 16.5), "t": 900 * math.sqrt(2 * 2 / g) * math.sqrt(16.5)}),
    P("8-72", "pump to drain the tank at 4 m/s", "UEE.user-equations",
      lambda: (lambda r: {"W": r["W"], "t": r["t"]})(solve(["z + hp = (1 + K + fLD)*V**2/(2*g)", "Q = V*pi*d**2/4",
                                                            "W = rho*g*Q*hp", "t = pi*Dt**2/4*z/Q"],
                                                           {"z": 2, "K": 0.5, "fLD": 15, "V": 4, "g": g, "d": 0.1,
                                                            "rho": 1000, "Dt": 3})),
      ref=lambda: (lambda Q: {"W": 9810 * Q * (16.5 * 16 / 19.62 - 2), "t": math.pi * 2.25 * 2 / Q})(4 * math.pi * 0.0025)),
    P("8-73", "laminar oil funnel: flow rate & effectiveness", "UEE.pipe_laminar_inclined",
      lambda: (lambda Q: {"Q": Q, "eff_pct": 100 * Q / (math.sqrt(2 * g * 0.40) * math.pi * 0.0025 ** 1 * 0.01)})(
          run("pipe_laminar_inclined", {"dP": OIL20["rho"] * g * 0.15, "rho": OIL20["rho"], "mu": OIL20["mu"], "L": 0.25,
                                        "D": 0.01, "th": "-90 deg"})["Q"]),
      {"Q": 4.09e-6, "eff_pct": 1.86}, tol=0.01),
    P("8-74", "funnel with doubled diameter / doubled length", "UEE.pipe_laminar_inclined",
      lambda: {"Q_2D": run("pipe_laminar_inclined", {"dP": OIL20["rho"] * g * 0.15, "rho": OIL20["rho"], "mu": OIL20["mu"],
                                                     "L": 0.25, "D": 0.02, "th": "-90 deg"})["Q"],
               "Q_2L": run("pipe_laminar_inclined", {"dP": OIL20["rho"] * g * 0.15, "rho": OIL20["rho"], "mu": OIL20["mu"],
                                                     "L": 0.50, "D": 0.01, "th": "-90 deg"})["Q"]},
      ref=lambda: {"Q_2D": OIL20["rho"] * g * 0.40 * math.pi * 0.02 ** 4 / (128 * OIL20["mu"] * 0.25),
                   "Q_2L": OIL20["rho"] * g * 0.65 * math.pi * 0.01 ** 4 / (128 * OIL20["mu"] * 0.50)}),
    P("8-75", "two plastic pipes in series draining a reservoir", "PNE.Network",
      lambda: {"Q": (lambda n: (n.reservoir("R", 18).junction("J", 0).reservoir("O", 0),
                                n.pipe("1", "R", "J", 20, 0.10, K=0.5),
                                n.pipe("2", "J", "O", 35, 0.04, K=0.5 * (1 - 0.16) + 1.0), n.solve())[-1])(
          Network(rho=W15["rho"], mu=W15["mu"]))["links"]["2"]["Q"]},
      ref=lambda: (lambda r: {"Q": r["Q"]})(solve(
          ["18 = (fHaaland(4*rho*Q/(pi*D1*mu), 0)*L1/D1 + 0.5)*(4*Q/(pi*D1**2))**2/(2*g) + "
           "(fHaaland(4*rho*Q/(pi*D2*mu), 0)*L2/D2 + K2 + 1)*(4*Q/(pi*D2**2))**2/(2*g)"],
          {"rho": W15["rho"], "mu": W15["mu"], "D1": 0.1, "D2": 0.04, "L1": 20, "L2": 35, "K2": 0.42, "g": g})), tol=0.02,
      note="sudden contraction K = 0.5(1 − d²/D²) = 0.42 assumed (chart value in Fig. 8-35); exit KE included"),
    RFI("8-76E", "river pump with dynamic-pressure inlet", "elevation difference truncated in PDF text"),
    P("8-78", "solar-shower tank height", "UEE.pipe_reservoirs",
      lambda: {"z": run("pipe_reservoirs", {"z2": 0, "Q": "0.7 L/s", "D": "1.5 cm", "L": 20, "K": 4 * 1.1 + 10 + 0.5 + 1.0,
                                            "eps": GI, "rho": W40["rho"], "mu": W40["mu"]})["z1"]},
      ref=lambda: {"z": ref_pipe(0.0007, 0.015, 20, W40["rho"], W40["mu"], GI, 4 * 1.1 + 10 + 0.5 + 1.0)["hL"]}, tol=0.02,
      note="sharp-edged inlet (0.5) and exit kinetic energy (1.0) assumed"),
    P("8-79", "air pressure on a reservoir to drive 1.2 L/s", "UEE.pipe",
      lambda: {"PA_kPa": 88 + pipe(Q="1.2 L/s", D="2 cm", L=40, K=0.5 + 2 + 0.2 + 1.0, eps=CI, rho=W10["rho"],
                                   mu=W10["mu"])["dP"] / 1e3}, {"PA_kPa": 733}, tol=0.01,
      note="initial flow rate 1.2 L/s (statement continues in the next column)"),
    P("8-81", "parallel pipes, D_A = 2 D_B: flow ratio", "PNE.Network",
      lambda: (lambda L: {"ratio": L["A"]["Q"] / L["B"]["Q"]})(par(1000, 1e-3, 10, 0, [("A", 100, 0.2, 0.02, 0),
                                                                                    ("B", 100, 0.1, 0.01, 0)])),
      ref=lambda: {"ratio": 2 ** 2.5}, tol=0.003, note="same f in both pipes: equal ε/D (fully rough)"),
    P("8-82", "parallel cast-iron pipes: flow in B", "UEE.user-equations",
      lambda: {"QB": solve(["QB = QA*sqrt(LA/LB)"], {"QA": 0.4, "LA": 1000, "LB": 3000})["QB"]}, ref=lambda: {"QB": 0.4 / math.sqrt(3)}),
    P("8-83", "parallel pipes with valves (fully turbulent)", "UEE.user-equations",
      lambda: {"QB": solve(["fr = (-2*log10(eps/(3.7*D)))**-2", "(fr*LA/D + KA)*QA**2 = (fr*LB/D + KB)*QB**2"],
                           {"eps": CI, "D": 0.3, "LA": 1000, "LB": 3000, "KA": 2.1, "KB": 10, "QA": 0.4})["QB"]},
      ref=lambda: (lambda f: {"QB": 0.4 * math.sqrt((f * 1000 / 0.3 + 2.1) / (f * 3000 / 0.3 + 10))})(
          (-2 * math.log10(CI / (3.7 * 0.3))) ** -2)),
    *[P(i, f"geothermal line ({nm}): ΔP & useful pumping power", "UEE.pipe",
        lambda eps=eps: (lambda r: {"dP_kPa": r["dP"] / 1e3, "W_MW": r["Wpump"] / 1e6})(
            pipe(Q=1.5, D=0.6, L=12000, rho=950.6, mu=0.255e-3, eps=eps)),
        ref=lambda eps=eps: (lambda r: {"dP_kPa": r["dP"] / 1e3, "W_MW": r["W"] / 1e6})(
            ref_pipe(1.5, 0.6, 12000, 950.6, 0.255e-3, eps)), tol=0.02,
        note="water at 110 °C: ρ = 950.6 kg/m³, μ = 0.255×10⁻³ Pa·s (beyond the 0–100 °C SSOT table)")
      for i, nm, eps in (("8-84", "stainless steel", SS), ("8-85", "cast iron", CI))],
    RFI("8-86E", "clothes-dryer vent", "fan data truncated in PDF text"),
    P("8-87", "hot-water recirculation pump power", "UEE.pipe",
      lambda: {"W_kW": pipe(V=2.5, D="1.2 cm", L=40, K=6 * 0.9 + 2 * 0.2, eps=CI, rho=W60["rho"], mu=W60["mu"])["Wpump"] / 0.7 / 1e3},
      {"W_kW": 0.217}, tol=0.03, note="V = 2.5 m/s, 60 °C water, 70 % pump (statement continues in next column)"),
    P("8-88", "recirculation power vs velocity (parametric)", "UEE.pipe",
      lambda: {f"W{v}": pipe(V=v, D="1.2 cm", L=40, K=5.8, eps=CI, rho=W60["rho"], mu=W60["mu"])["Wpump"] / 0.7 for v in (0.3, 3.0)},
      ref=lambda: {f"W{v}": ref_pipe(v * math.pi * 0.012 ** 2 / 4, 0.012, 40, W60["rho"], W60["mu"], CI, 5.8)["W"] / 0.7
                   for v in (0.3, 3.0)}, tol=0.03),
    P("8-89", "recirculation loop with plastic pipe", "UEE.pipe",
      lambda: {"W_kW": pipe(V=2.5, D="1.2 cm", L=40, K=5.8, eps=0, rho=W60["rho"], mu=W60["mu"])["Wpump"] / 0.7 / 1e3},
      ref=lambda: {"W_kW": ref_pipe(2.5 * math.pi * 0.012 ** 2 / 4, 0.012, 40, W60["rho"], W60["mu"], 0, 5.8)["W"] / 0.7 / 1e3},
      tol=0.03),
    P("8-98", "ammonia flow nozzle (Cd from Re, iterated)", "UEE.obstruction_meter",
      lambda: (lambda r: {"Q": r["Q"], "V": r["V"]})(run("obstruction_meter", {"d": "1.5 cm", "D": "3 cm", "rho": 624.6, "dP": "4 kPa"},
                                                      extra=["Cd = 0.9975 - 6.53*sqrt(bb)/sqrt(rho*(Q/A0)*d/1.697e-4)"],
                                                          bounds={"Q": (1e-5, 1.0)})),
      ref=lambda: (lambda Cd: {"Q": Cd * math.pi * 0.015 ** 2 / 4 * math.sqrt(2 * 4000 / (624.6 * 0.9375)),
                               "V": Cd * math.sqrt(2 * 4000 / (624.6 * 0.9375)) / 4})(
          _cd_fixed()), tol=0.003),
    P("8-99", "flow rate from a measured velocity profile", "SYM/numeric integration",
      lambda: {"Q": float(np.trapezoid(2 * math.pi * np.array([0, .01, .02, .03, .04, .05]) * np.array([6.4, 6.1, 5.2, 4.4, 2.0, 0]),
                                       dx=0.01))},
      ref=lambda: {"Q": 2 * math.pi * 0.01 * (0.061 + 0.104 + 0.132 + 0.080)}),
    RFI("8-100E", "orifice meter (US)", "statement mixed with 8-101E/8-102 in the PDF text"),
    P("8-104", "Venturi flow vs pressure drop (parametric)", "UEE.obstruction_meter",
      lambda: {f"Q{p}": run("obstruction_meter", {"Cd": 0.98, "d": "3 cm", "D": "5 cm", "rho": 999.1, "dP": p * 1000})["Q"]
               for p in (1, 10)},
      ref=lambda: {f"Q{p}": 0.98 * math.pi * 0.0009 / 4 * math.sqrt(2 * p * 1000 / (999.1 * (1 - 0.6 ** 4))) for p in (1, 10)}),
    RFI("8-105", "propane Venturi", "manometer data truncated"), RFI("8-106", "propane Venturi 7.5 cm", "depends on 8-105"),
    RFI("8-107", "vertical Venturi", FIG),
    P("8-108", "flow nozzle: water 10 °C", "UEE.obstruction_meter",
      lambda: (lambda r: {"Q": r["Q"], "V": r["V"]})(run("obstruction_meter", {"d": "1.5 cm", "D": "3 cm", "rho": 999.7, "dP": "3 kPa"},
                                                      extra=["Cd = 0.9975 - 6.53*sqrt(bb)/sqrt(rho*(Q/A0)*d/1.307e-3)"],
                                                          bounds={"Q": (1e-5, 1.0)})),
      ref=lambda: (lambda Cd: {"Q": Cd * math.pi * 0.015 ** 2 / 4 * math.sqrt(2 * 3000 / (999.7 * 0.9375)),
                               "V": Cd * math.sqrt(2 * 3000 / (999.7 * 0.9375)) / 4})(_cd_fixed(3000, 999.7, 1.307e-3)), tol=0.003),
    P("8-109", "nozzle-meter pressure difference (Cd = 0.96)", "UEE.obstruction_meter",
      lambda: {"dP": run("obstruction_meter", {"Cd": 0.96, "d": "1.5 cm", "D": "2 cm", "rho": 820, "Q": "0.8 L/s"})["dP"]},
      ref=lambda: {"dP": 820 * (1 - 0.75 ** 4) / 2 * (0.0008 / (0.96 * math.pi * 0.015 ** 2 / 4)) ** 2}),
    P("8-110", "nozzle meter with inverted air–water manometer (Cd = 0.96)", "UEE.obstruction_meter",
      lambda: {"Q": run("obstruction_meter", {"Cd": 0.96, "d": "2 cm", "D": "4 cm", "rho": 998, "rho_m": 0, "hm": "-32 cm"})["Q"]},
      ref=lambda: {"Q": 0.96 * math.pi * 0.0001 * math.sqrt(2 * 998 * 9.81 * 0.32 / (998 * 0.9375))},
      note="inverted manometer: ΔP = ρ_w g h (air column negligible)"),
    P("8-111E", "R-134a Venturi flow (US)", "UEE.obstruction_meter",
      lambda: {"Q": to(run("obstruction_meter", {"Cd": 0.98, "d": "2 in", "D": "5 in", "rho": "83.31 lbm/ft3", "dP": "7.4 psi"})["Q"],
                       "ft3/s")},
      ref=lambda: {"Q": 0.98 * math.pi / 144 * math.sqrt(2 * 7.4 * 144 / (83.31 / 32.174 * (1 - 0.4 ** 4)))}),
    P("8-112", "compressor intake duct friction power", "UEE.pipe",
      lambda: {"W": pipe(Q=0.27, D=0.2, L=8, eps=GI, rho=95000 / (287 * 288.15), mu=1.802e-5)["Wpump"]}, {"W": 9.66}, tol=0.04),
    P("8-113", "underwater cooling duct fan power", "UEE.pipe",
      lambda: {"W": pipe(V=3, D=0.2, L=15, eps=SS, rho=air(15)["rho"], mu=air(15)["mu"])["Wpump"] / 0.62},
      ref=lambda: {"W": ref_pipe(3 * math.pi * 0.01, 0.2, 15, air(15)["rho"], air(15)["mu"], SS)["W"] / 0.62}, tol=0.02),
    P("8-114", "laminar profile: radius, average & max velocity", "UEE.user-equations",
      lambda: (lambda r: {"R": r["R"], "Vavg": r["Vavg"], "umax": 6.0})(solve(["100*R**2 = 1", "Vavg = umax/2"], {"umax": 6})),
      ref=lambda: {"R": 0.1, "Vavg": 3.0, "umax": 6.0}),
    P("8-115E", "laminar profile (US): Q, ΔP, pumping power", "UEE.pipe",
      lambda: (lambda r: {"Q": to(r["Q"], "ft3/s"), "dP": to(r["dP"], "lbf/ft2"), "W": to(r["Wpump"], "lbf*ft/s")})(
          pipe(V="0.4 ft/s", D="0.08 ft", L="80 ft", rho="62.42 lbm/ft3", mu="1.038e-3 lbm/ft*s")),
      ref=lambda: {"Q": 0.4 * math.pi * 0.04 ** 2, "dP": 32 * 1.038e-3 * 80 * 0.4 / 0.0064 / 32.174,
                   "W": 0.4 * math.pi * 0.0016 * 32 * 1.038e-3 * 80 * 0.4 / 0.0064 / 32.174}),
    P("8-116E", "same flow uphill 12°", "UEE.pipe_laminar_inclined",
      lambda: {"dP": to(solve(["Q = (dP - rho*g*L*sin(th))*pi*D**4/(128*mu*L)"],
                              {"Q": 0.4 * si("1 ft") ** 3 * math.pi * 0.04 ** 2 / 1, "rho": "62.42 lbm/ft3", "g": "32.174 ft/s2",
                               "L": "80 ft", "th": "12 deg", "D": "0.08 ft", "mu": "1.038e-3 lbm/ft*s"})["dP"], "lbf/ft2")},
      ref=lambda: {"dP": 32 * 1.038e-3 * 80 * 0.4 / 0.0064 / 32.174 + 62.42 * 80 * math.sin(math.radians(12))}),
    RFI("8-117", "reentrant pipe flow ratio", "derivation in symbols (no numerical data)"),
    RFI("8-119", "geothermal pipe-diameter economics", "cost data truncated"),
    RFI("8-120", "series pipes with pump", "contraction coefficient & pipe data split across columns"),
    *[P(i, f"parallel commercial-steel pipes ({nm})", "PNE.Network",
        lambda rho=rho, mu=mu: (lambda L: {"QA": L["A"]["Q"], "QB": L["Bp"]["Q"]})(_par_links(rho, mu)),
        ref=lambda rho=rho, mu=mu: (lambda r: {"QA": r["QA"], "QB": r["QB"]})(solve(
            ["QA + QB = 3", "fHaaland(4*rho*QA/(pi*DA*mu), eps/DA)*LA/DA*(4*QA/(pi*DA**2))**2 = "
             "fHaaland(4*rho*QB/(pi*DB*mu), eps/DB)*LB/DB*(4*QB/(pi*DB**2))**2"],
            {"rho": rho, "mu": mu, "DA": 0.3, "DB": 0.45, "LA": 500, "LB": 800, "eps": CS},
            guesses={"QA": 1.0, "QB": 2.0})), tol=0.02)
      for i, nm, rho, mu in (("8-123", "oil 40 °C", OIL40["rho"], OIL40["mu"]), ("8-124", "water 100 °C", 957.9, 0.282e-3))],
]


def _cd_fixed(dP=4000, rho=624.6, mu=1.697e-4, d=0.015, beta=0.5):
    Cd = 0.96
    for _ in range(50):
        V0 = Cd * math.sqrt(2 * dP / (rho * (1 - beta ** 4)))
        Cd = 0.9975 - 6.53 * math.sqrt(beta) / math.sqrt(rho * V0 * d / mu)
    return Cd


def _par_links(rho, mu):
    n = Network(rho=rho, mu=mu)
    n.reservoir("S", 100).junction("A", 0, 0).junction("B", 0, 3.0)
    n.pipe("in", "S", "A", 1e-6, 5.0)
    n.pipe("A", "A", "B", 500, 0.30, eps=CS).pipe("Bp", "A", "B", 800, 0.45, eps=CS)
    return n.solve()["links"]
