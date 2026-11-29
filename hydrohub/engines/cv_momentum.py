"""CVE — Control-Volume Momentum Engine (Chapter 6, Module 02).

General fixed or uniformly moving control volume with any number of inlets
and outlets in 3-D.  Solves the linear-momentum equation for the unknown
anchoring force and the angular-momentum equation for the unknown moment
about a point:

  Σ F = Σ_out β ṁ V − Σ_in β ṁ V        (steady)
  Σ M_O = Σ_out r × ṁ V − Σ_in r × ṁ V

Pressure forces use gage pressure (atmosphere cancels) and act along −n_out·P·A.
Mass conservation Σṁ_in = Σṁ_out is verified.
"""
from __future__ import annotations
import math
import numpy as np

from ..core.units import si
from ..core.report import Report, Result, fmt


def _vec(v):
    if v is None:
        return np.zeros(3)
    v = [si(c) for c in v]
    v = list(v) + [0.0] * (3 - len(v))
    return np.array(v, float)


def _unit(v):
    v = _vec(v)
    n = np.linalg.norm(v)
    return v / n if n else v


def port(kind, direction, mdot=None, V=None, A=None, D=None, rho=1000.0, P_gage=0.0,
         beta=1.0, r=None, normal=None):
    """Define an inlet ('in') or outlet ('out').

    direction : flow direction vector of the fluid velocity at the port.
    normal    : outward normal of the CV surface (default = ±direction).
    Provide mdot or V (with A or D).
    """
    rho = si(rho)
    if D is not None:
        A = math.pi * si(D) ** 2 / 4
    A = si(A) if A is not None else None
    if mdot is None:
        mdot = rho * si(V) * A
    mdot = si(mdot)
    if V is None and A is not None:
        V = mdot / (rho * A)
    d = _unit(direction)
    n_out = _unit(normal) if normal is not None else (d if kind == "out" else -d)
    return {"kind": kind, "dir": d, "mdot": mdot, "V": si(V) if V is not None else None, "A": A,
            "P": si(P_gage), "beta": float(beta), "r": _vec(r), "n": n_out}


def solve_cv(ports, body_forces=(), moment_point=(0, 0, 0), V_cv=None, unsteady_dmdt_V=None):
    """Return reaction force F_R (force on CV from supports) and moment M_R.

    body_forces : list of (force_vector, application_point)  e.g. weight (0,0,-W).
    V_cv        : velocity of a CV translating uniformly (relative velocities used).
    """
    O = _vec(moment_point)
    mom = np.zeros(3); ang = np.zeros(3); Fp = np.zeros(3); Mp = np.zeros(3)
    m_in = m_out = 0.0
    Vcv = _vec(V_cv)
    rep = Report(problem="Control-volume momentum analysis")
    for i, p in enumerate(ports):
        Vvec = p["V"] * p["dir"] - Vcv if p["V"] is not None else np.zeros(3)
        flux = p["beta"] * p["mdot"] * Vvec
        sgn = 1.0 if p["kind"] == "out" else -1.0
        mom += sgn * flux
        ang += sgn * np.cross(p["r"] - O, p["mdot"] * Vvec)
        if p["A"]:
            f = -p["P"] * p["A"] * p["n"]
            Fp += f
            Mp += np.cross(p["r"] - O, f)
        if p["kind"] == "in":
            m_in += p["mdot"]
        else:
            m_out += p["mdot"]
        rep.step(f"Port {i + 1} ({p['kind']})", "β ṁ V⃗ ; −P_gage A n⃗",
                 f"ṁ = {fmt(p['mdot'])} kg/s, V = {fmt(p['V'])} m/s, P = {fmt(p['P'])} Pa",
                 f"momentum flux = {np.round(flux, 4).tolist()} N")
    Fb = np.zeros(3); Mb = np.zeros(3)
    for f, pt in body_forces:
        f = _vec(f); Fb += f; Mb += np.cross(_vec(pt) - O, f)
    FR = mom - Fp - Fb
    MR = ang - Mp - Mb
    rep.step("Linear momentum", "F⃗_R = Σ_out βṁV⃗ − Σ_in βṁV⃗ − ΣF⃗_pressure − ΣF⃗_body", "",
             f"F_R = ({fmt(FR[0])}, {fmt(FR[1])}, {fmt(FR[2])}) N")
    rep.step("Angular momentum about O", "M⃗_R = Σ r⃗×ṁV⃗ (out−in) − Σ r⃗×F⃗", "",
             f"M_R = ({fmt(MR[0])}, {fmt(MR[1])}, {fmt(MR[2])}) N·m")
    rep.check("mass conservation Σṁ_in = Σṁ_out", abs(m_in - m_out) <= 1e-9 * max(m_in, 1e-12),
              f"{fmt(m_in)} vs {fmt(m_out)} kg/s")
    rep.results = {"FRx": FR[0], "FRy": FR[1], "FRz": FR[2], "|FR|": float(np.linalg.norm(FR)),
                   "MRx": MR[0], "MRy": MR[1], "MRz": MR[2]}
    return Result(FR=FR, MR=MR, FRx=FR[0], FRy=FR[1], FRz=FR[2], F=float(np.linalg.norm(FR)),
                  M=MR, report=rep)
