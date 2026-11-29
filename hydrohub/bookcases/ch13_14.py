"""Chapter 13 (Open-channel flow) and Chapter 14 (Turbomachinery)."""
import math
from . import Case
from ..core.units import si, to
from ..core.props import MANNING_N
from ..engines import open_channel as oc
from ..engines import turbomachinery as tm
from ..engines.relations import run
from ..engines.equation_engine import solve

KN_US = 1.486 / 3.2808 ** (1 / 3)   # 1.486 ft^(1/3)/s expressed for SI internal computation (= 1.0)


def _ex134():
    # subsections from Fig. 13-20: A1 = 21 m², P1 = 10.5 m (n = 0.030); A2 = 16 m², P2 = 10 m (n = 0.050)
    S0 = 0.003
    Q = (1 / 0.030) * 21 * 2 ** (2 / 3) * S0 ** 0.5 + (1 / 0.050) * 16 * 1.6 ** (2 / 3) * S0 ** 0.5
    neff = 37 * 1.806 ** (2 / 3) * S0 ** 0.5 / Q
    return {"Q": Q, "n_eff": neff}


def _p13103():
    return solve(["q = (1/n)*y1**(5/3)*sqrt(S)", "y1 + q**2/(2*g*y1**2) = 1.5*yc + dz",
                  "yc = (q**2/g)**(1/3)"], {"n": 0.014, "S": 0.0022, "g": 9.81, "dz": 0.15},
                 bounds={"y1": (0.5, 50)}, pick={"y1": "max"})


CASES = [
    Case("Ex 13-1", 13, "example", "Froude number & alternate depth", "OCE.specific_energy",
         lambda: (lambda r: {"V": r.V, "Fr": r.Fr, "y_alt": r.y_alt})(oc.specific_energy(oc.Rect(0.4), 0.2, y=0.15)),
         {"V": 3.33, "Fr": 2.75, "y_alt": 0.69}, 0.005),
    Case("Ex 13-2", 13, "example", "uniform flow, trapezoidal (Manning)", "OCE.uniform_flow",
         lambda: {"Q_03": oc.uniform_flow(oc.Trap(0.8, theta="60 deg"), math.tan(math.radians(0.3)), 0.030, y=0.52).Q,
                  "Q_1": oc.uniform_flow(oc.Trap(0.8, theta="60 deg"), math.tan(math.radians(1.0)), 0.030, y=0.52).Q},
         {"Q_03": 0.60, "Q_1": 1.1}, 0.01),
    Case("Ex 13-3", 13, "example", "normal depth, rectangular (US units)", "OCE.uniform_flow",
         lambda: {"y_002": to(oc.uniform_flow(oc.Rect("4 ft"), 0.002, 0.014, Q="51 ft3/s").y, "ft"),
                  "y_001": to(oc.uniform_flow(oc.Rect("4 ft"), 0.001, 0.014, Q="51 ft3/s").y, "ft")},
         {"y_002": 2.5, "y_001": 3.3}, 0.01),
    Case("Ex 13-4", 13, "example", "compound channel (divided conveyance)", "OCE.Natural/UEE", _ex134,
         {"Q": 84.8, "n_eff": 0.035}, 0.015, note="book rounds n_eff to two significant figures"),
    Case("Ex 13-5", 13, "example", "best hydraulic cross section", "OCE.best_section",
         lambda: {"b_rect": oc.best_section("rect", 2, 0.001, 0.016).b,
                  "b_trap": oc.best_section("trap", 2, 0.001, 0.016).b,
                  "y_trap": oc.best_section("trap", 2, 0.001, 0.016).y}, {"b_rect": 1.84, "b_trap": 1.12,
                                                                            "y_trap": 0.973}, 0.005),
    Case("Ex 13-6", 13, "example", "channel slope classification", "OCE.uniform_flow/critical_depth",
         lambda: (lambda Q: {"Q": Q, "yc": oc.critical_depth(oc.Rect(6), Q).yc})(
             oc.uniform_flow(oc.Rect(6), 0.004, 0.014, y=2).Q), {"Q": 61.2, "yc": 2.2}, 0.005),
    Case("Ex 13-7", 13, "example", "hydraulic jump", "OCE.hydraulic_jump",
         lambda: (lambda r: {"y2": r.y2, "Fr2": r.Fr2, "hL": r.hL, "ratio": r.dissipation_ratio,
                             "P_kW": r.P_diss / 1e3})(oc.hydraulic_jump(oc.Rect(10), 56, 0.8)),
         {"y2": 2.46, "Fr2": 0.464, "hL": 0.572, "ratio": 0.173, "P_kW": 314}, 0.012,
         note="book rounds y2 to 2.46 before computing hL; exact momentum solution gives hL 0.577 m"),
    Case("Ex 13-8", 13, "example", "sluice gate, drowned outflow", "OCE.sluice_gate",
         lambda: {"Q": oc.sluice_gate(3, 0.25, 6, y3=1.5).Q}, {"Q": 5.41}, 0.04,
         note="engine solves energy+momentum (Henderson) with Cc=0.61 → Cd=0.486; book reads Cd=0.47 "
              "from Fig. 13-38 (chart). Difference 3.5% is the chart-reading uncertainty."),
    Case("Ex 13-9", 13, "example", "subcritical flow over a bump", "OCE.bump",
         lambda: (lambda r: {"y2": r.y2, "depression": r.depression})(oc.bump(0.8, V1=1.2, dz=0.15)),
         {"y2": 0.59, "depression": 0.06}, 0.06),
    Case("Ex 13-10", 13, "example", "sharp-crested rectangular weir", "OCE.weir",
         lambda: {"Q": oc.weir("sharp_rect", y1=1.5, Pw=0.6, b=5).Q}, {"Q": 9.24}, 0.003),
    Case("Prob 13-16", 13, "problem", "flow regime from Froude", "UEE.specific_energy_rect",
         lambda: {"Fr": run("specific_energy_rect", {"Q": 4 * 2 * 0.08, "b": 2, "y": 0.08})["Fr"]}, {"Fr": 4.52}, 0.005,
         note="book answer: supercritical (Fr = 4.52 > 1)"),
    Case("Prob 13-34", 13, "problem", "critical & alternate depth", "OCE.specific_energy",
         lambda: (lambda r: {"yc": r.yc, "y_alt": r.y_alt, "Fr": r.Fr})(oc.specific_energy(oc.Rect(6), 12, y=0.55)),
         {"yc": 0.742, "y_alt": 1.03, "Fr": 1.565}, 0.01),
    Case("Prob 13-37", 13, "problem", "critical flow rate", "UEE.user-equations",
         lambda: {"Q": solve(["V = sqrt(g*y)", "Q = V*b*y"], {"V": 5, "b": 4, "g": 9.81})["Q"]}, {"Q": 51.0}, 0.003),
    Case("Prob 13-54", 13, "problem", "slope of trapezoidal channel", "OCE.uniform_flow (inverse via UEE)",
         lambda: {"drop_m_per_km": 1000 * solve(["Q = (1/n)*A*R**(2/3)*sqrt(S)", "A = (b + T)/2*y",
                                                 "P = b + 2*sqrt(y**2 + ((T - b)/2)**2)", "R = A/P"],
                                                {"Q": 120, "n": 0.016, "b": 5, "T": 10, "y": 2.2})["S"]},
         {"drop_m_per_km": 8.52}, 0.005),
    Case("Prob 13-65", 13, "problem", "junction of half-full circular drains", "OCE.uniform_flow",
         lambda: {"D3": solve(["Q3 = 2*Q12", "Q3 = (1/n)*(pi*D**2/8)*(D/4)**(2/3)*sqrt(S)"],
                              {"Q12": oc.uniform_flow(oc.Circle(1.2), 0.0015, 0.012, y=0.6).Q, "n": 0.012,
                               "S": 0.0015})["D"]}, {"D3": 1.56}, 0.005),
    Case("Prob 13-82", 13, "problem", "slope classification, V-channel", "OCE.uniform_flow/critical_depth",
         lambda: (lambda s: {"slope": "mild" if oc.uniform_flow(s, 0.002, 0.013, Q=3).y > oc.critical_depth(s, 3).yc
                             else "steep"})(oc.Triangle(z=1.0)), {"slope": "mild"}),
    Case("Prob 13-86", 13, "problem", "power wasted in a jump (given depths)", "UEE.user-equations",
         lambda: {"P_MW": solve(["E1 = y1 + (Q/(b*y1))**2/(2*g)", "E2 = y2 + (Q/(b*y2))**2/(2*g)",
                                 "P = rho*g*Q*(E1 - E2)"], {"y1": 0.5, "y2": 4, "Q": 70, "b": 10, "g": 9.81,
                                                            "rho": 1000})["P"] / 1e6}, {"P_MW": 4.35}, 0.005),
    Case("Prob 13-98", 13, "problem", "sharp-crested weir", "OCE.weir",
         lambda: {"Q": oc.weir("sharp_rect", y1=2.2, Pw=0.75, b=4).Q}, {"Q": 15.9}, 0.005),
    Case("Prob 13-103", 13, "problem", "critical flow over a bump in uniform flow", "UEE.user-equations",
         lambda: (lambda r: {"q": r["q"], "yc": r["yc"]})(_p13103()), {"q": 20.3, "yc": 3.48}, 0.01),
    Case("Prob 13-109", 13, "problem", "V-notch weir", "OCE.weir",
         lambda: {"Q": oc.weir("vnotch", y1=1.5, Pw=0.5, theta="60 deg", Cwd=0.60).Q}, {"Q": 0.818}, 0.003),
    Case("Prob 13-121", 13, "problem", "trapezoidal brick channel", "OCE.uniform_flow",
         lambda: {"Q": oc.uniform_flow(oc.Trap(4, theta="30 deg"), 0.001, MANNING_N["brickwork"], y=2).Q},
         {"Q": 36.4}, 0.005),
    Case("Prob 13-124E", 13, "problem", "best rectangular section (US)", "OCE.best_section",
         lambda: {"b_a": to(oc.best_section("rect", "200 ft3/s", 8 / 5280, 0.014).b, "ft"),
                  "b_b": to(oc.best_section("rect", "200 ft3/s", 10 / 5280, 0.014).b, "ft")},
         {"b_a": 7.86, "b_b": 7.54}, 0.005),
    Case("Prob 13-135", 13, "problem", "jump energy dissipation (wide channel)", "OCE.hydraulic_jump",
         lambda: {"ratio": oc.hydraulic_jump(oc.Rect(1), 8 * 0.45, 0.45).dissipation_ratio}, {"ratio": 0.368}, 0.005),
    Case("Prob 13-141E", 13, "problem", "sharp vs broad-crested weir (US)", "OCE.weir",
         lambda: {"Q_sharp": to(oc.weir("sharp_rect", y1="5 ft", Pw="2 ft", b="12 ft", g=9.81).Q, "ft3/s"),
                  "Q_broad": to(oc.weir("broad", y1="5 ft", Pw="2 ft", b="12 ft", g=9.81).Q, "ft3/s")},
         {"Q_sharp": 244, "Q_broad": 79.2}, 0.005),
    # ------------------------------------------------------------ Chapter 14
    Case("Ex 14-1", 14, "example", "fan operating point", "TME.operating_point", status="RFI",
         note="duct geometry and Table 14-1 fan data only partially legible in supplied PDF"),
    Case("Ex 14-2", 14, "example", "impeller selection from performance curves", "TME", status="RFI",
         note="requires manufacturer curves of Fig. 14-15 (graphical data)"),
    Case("Ex 14-3", 14, "example", "cavitation-limited flow", "TME.npsh", status="RFI",
         note="requires NPSH_required curve from Fig. 14-21 (graphical data)"),
    Case("Ex 14-5", 14, "example", "Euler equation: idealised blower", "TME.euler_centrifugal",
         lambda: (lambda r: {"H": r.H, "H_mmH2O": r.H * 1.20 / 998 * 1000, "bhp": r.bhp})(
             tm.euler_centrifugal("1750 rpm", 0.13, "4 cm", "5.2 cm", "8 cm", "2.3 cm", alpha1=0,
                                  alpha2="40 deg", rho=1.20)), {"H": 14.1, "H_mmH2O": 17.0, "bhp": 21.6}, 0.01),
    Case("Ex 14-6", 14, "example", "centrifugal pump blade design", "TME.blade_design_centrifugal",
         lambda: (lambda r: {"beta1": r.beta1, "beta2": r.beta2})(
             tm.blade_design_centrifugal("1720 rpm", 0.25, 14.5, "100 mm", "50 mm", "180 mm", "30 mm", rho=1226)),
         {"beta1": 24, "beta2": 15}, 0.03, note="book quotes rounded angles 24° and 15°"),
    Case("Ex 14-7", 14, "example", "propeller blade pitch (root & tip)", "TME.propeller_pitch",
         lambda: {"root": tm.propeller_pitch(13.4, "1700 rpm", 0.0275, "14 deg"),
                  "tip": tm.propeller_pitch(13.4, "1700 rpm", 0.17, "14 deg")}, {"root": 83.9, "tip": 37.9}, 0.003),
    Case("Ex 14-9", 14, "example", "pump specific speed", "TME.specific_speed_pump",
         lambda: (lambda r: {"NSp_US": r.NSp_US, "NSp": r.NSp, "kind": r.kind})(
             tm.specific_speed_pump("1170 rpm", "320 gpm", "23.5 ft")),
         {"NSp_US": 1960, "NSp": 0.717, "kind": "centrifugal"}, 0.003),
    Case("Ex 14-10", 14, "example", "affinity laws: doubling speed", "TME.affinity",
         lambda: (lambda r: {"P_ratio": r["PB"], "H_ratio": r["HB"]})(tm.affinity(QA=1, HA=1, PA=1, nA=1, nB=2)),
         {"P_ratio": 8, "H_ratio": 4}, 1e-9),
    Case("Ex 14-11", 14, "example", "scaled pump from table data", "TME.Curve/affinity", status="RFI",
         note="Table 14-2 values truncated in supplied PDF text"),
    Case("Ex 14-12", 14, "example", "Francis turbine runner design", "TME", status="RFI",
         note="runner dimensions and flow data partially illegible in supplied PDF text"),
    Case("Ex 14-13", 14, "example", "turbine scaling & Moody efficiency", "TME.turbine_scaling",
         lambda: (lambda r: {"DB": r.DB, "QB": r.QB, "bhpB_MW": r.bhpB / 1e6, "etaB": r.etaB})(
             tm.turbine_scaling(2.05, "120 rpm", 350, 75.0, "242 MW", 0.942, 104)),
         {"DB": 2.41, "QB": 572, "bhpB_MW": 548, "etaB": 0.944}, 0.005),
    Case("Ex 14-14", 14, "example", "turbine specific speed", "TME.specific_speed_turbine",
         lambda: (lambda r: {"NSt": r.NSt, "NSt_US": r.NSt_US})(
             tm.specific_speed_turbine("120 rpm", "242 MW", 75.0, rho=998.0)), {"NSt": 1.615, "NSt_US": 70.2}, 0.005),
]
