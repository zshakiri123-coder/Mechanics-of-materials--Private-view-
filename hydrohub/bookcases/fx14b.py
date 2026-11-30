"""Computer-application problems 14-117…14-121 (test inputs printed in the statements) and 2-78; these were
catalogued as design/essay items, but each has a unique numeric answer."""
import math
from . import P
from ..engines import turbomachinery as tm
from ..engines import viscous as vd
from ..engines.equation_engine import solve

g = 9.81


def _pump(DA, HA, QA, nA, eta, rB, HB, QB, eng=True):
    if eng:
        s = solve(["QB/(nB*DB**3) = QA/(nA*DA**3)", "HB/(nB**2*DB**2) = HA/(nA**2*DA**2)", "bhpB = rB*g*QB*HB/eta"],
                  {"QA": QA, "HA": HA, "DA": DA, "nA": nA, "QB": QB, "HB": HB, "rB": rB, "g": g, "eta": eta})
        DB, nB, bhpB = s["DB"], s["nB"], s["bhpB"]
        NSp = tm.specific_speed_pump(f"{nB} rpm", QB, HB).NSp
    else:
        DB = DA * (HA / HB) ** 0.25 * (QB / QA) ** 0.5
        nB = nA * (QB / QA) * (DA / DB) ** 3
        bhpB = rB * g * QB * HB / eta
        NSp = nB * math.pi / 30 * math.sqrt(QB) / (g * HB) ** 0.75
    return {"DB_cm": DB * 100, "nB_rpm": nB, "bhpB_W": bhpB, "NSp": NSp}


def _turb(DA, HA, QA, nA, bhpA, HB, nB, eng=True):
    etaA = bhpA / (998 * g * QA * HA)
    if eng:
        r = tm.turbine_scaling(DA, f"{nA} rpm", QA, HA, bhpA, etaA, HB, nB=f"{nB} rpm")
        DB, QB, bhpB, etaB = r.DB, r.QB, r.bhpB, r.etaB
        NSt = tm.specific_speed_turbine(f"{nB} rpm", bhpB, HB).NSt
    else:
        DB = DA * (nA / nB) * math.sqrt(HB / HA)
        QB = QA * (nB / nA) * (DB / DA) ** 3
        bhpB = bhpA * (nB / nA) ** 3 * (DB / DA) ** 5
        etaB = 1 - (1 - etaA) * (DA / DB) ** 0.2
        NSt = nB * math.pi / 30 * math.sqrt(bhpB / 998) / (g * HB) ** 1.25
    return {"DB_m": DB, "QB": QB, "bhpB_MW": bhpB / 1e6, "etaA": etaA, "etaB_moody": etaB, "NSt": NSt}


def _p2_78(eng=True):
    w = 500 * math.pi / 30
    out = {}
    for lab, mu in (("initial", 0.1), ("steady", 0.008)):
        out[f"T_{lab}"] = (vd.cylinder_torque(0.04, 0.30, 0.0008, w, mu=mu).T if eng
                           else 2 * math.pi * 0.04 ** 3 * w * 0.30 * mu / 0.0008)
    return out


P117 = (0.050, 1.20, 400e-6, 1725, 0.81, 1226.0, 4.50, 2400e-6)
P118 = (0.100, 2.10, 1350e-6, 1500, 0.87, 998.0, 5.70, 3670e-6)
T119 = (1.40, 80.0, 162.0, 150, 118e6, 95.0, 120)
T120 = (0.86, 22.0, 69.5, 240, 11.4e6, 95.0, 210)

CASES = [
    P("2-78", "journal bearing friction torque, initial and steady oil viscosity", "VDE.cylinder_torque", _p2_78,
      ref=lambda: _p2_78(False), note="classified as design/essay in the inventory; it has a unique numeric answer"),
    P("14-117", "affinity-law design of pump B (test inputs of the statement)", "UEE (affinity laws) + specific speed",
      lambda: _pump(*P117), {"DB_cm": 8.80, "nB_rpm": 1898, "bhpB_W": 160}, ref=lambda: _pump(*P117, eng=False), tol=0.005),
    P("14-118", "affinity-law design of pump B from BEP data", "UEE (affinity laws) + specific speed",
      lambda: _pump(*P118), ref=lambda: _pump(*P118, eng=False)),
    P("14-119", "affinity-law design of turbine B (test inputs of the statement)", "TME.turbine_scaling",
      lambda: _turb(*T119), {"DB_m": 1.91, "QB": 328, "bhpB_MW": 283}, ref=lambda: _turb(*T119, eng=False), tol=0.005),
    P("14-120", "scaled turbine B: D, Q, bhp and specific speed", "TME.turbine_scaling + specific_speed_turbine",
      lambda: _turb(*T120), ref=lambda: _turb(*T120, eng=False)),
    P("14-121", "efficiencies of turbines A and B of 14-120 (Moody)", "TME.turbine_scaling",
      lambda: {k: v for k, v in _turb(*T120).items() if k.startswith("eta")},
      ref=lambda: {k: v for k, v in _turb(*T120, eng=False).items() if k.startswith("eta")}),
]
