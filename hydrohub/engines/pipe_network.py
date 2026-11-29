"""PNE — Pipe Network Engine (Modules 03/04, Chapter 8 + Chapter 14 systems).

One engine for single pipes, series, parallel, branched (three-reservoir),
looped networks, pumps, valves and free outlets.

Formulation: Global-Gradient / full Newton on unknown link flows Q and
junction heads H (Todini & Pilati).  Link head loss h(Q) = H_from - H_to:

* pipe   : Darcy–Weisbach with laminar 64/Re or Colebrook (Darcy f, NOT
           Fanning), or Hazen–Williams; plus Σ K_L minor losses.
* pump   : head gain H_p(Q) = a + b Q + c Q² (curve), or tabulated curve
           (quadratic least-squares fit), or constant useful power W/(ρ g Q),
           or constant head.
* valve  : K_L·V²/2g with given diameter.
* outlet : a junction may discharge to atmosphere -> add a link to a
           reservoir at the outlet elevation with K=1 (exit kinetic energy).

Closure report: max nodal mass imbalance (m³/s) and max link energy residual (m).
"""
from __future__ import annotations
import math
import numpy as np

from ..core.units import si
from ..core.report import Report, Result, fmt
from .equation_engine import _fD


class Network:
    def __init__(self, rho=998.0, mu=1.002e-3, g=9.81, friction="darcy"):
        self.rho = si(rho); self.mu = si(mu); self.g = si(g)
        self.nodes = {}      # name -> dict(kind, z, demand, head)
        self.links = []      # dicts
        self.friction = friction

    # --------------------------------------------------------------- build API
    def reservoir(self, name, head, P_gage=0.0):
        """Fixed-head node; head = elevation of free surface (+ P/ρg if pressurised)."""
        self.nodes[name] = {"kind": "res", "H": si(head) + si(P_gage) / (self.rho * self.g), "z": si(head)}
        return self

    def junction(self, name, z=0.0, demand=0.0):
        self.nodes[name] = {"kind": "jn", "z": si(z), "demand": si(demand)}
        return self

    def pipe(self, name, a, b, L, D, eps=0.0, K=0.0, C_hw=None):
        self.links.append({"name": name, "type": "pipe", "a": a, "b": b, "L": si(L), "D": si(D),
                           "eps": si(eps), "K": float(K), "C": C_hw})
        return self

    def pump(self, name, a, b, curve=None, table=None, power=None, head=None, eff=1.0):
        """curve=(a0,a1,a2) -> H = a0 + a1 Q + a2 Q² (SI); table=[(Q,H),...];
        power = useful (water) power in W (or shaft power with eff)."""
        if table is not None:
            Q = np.array([si(q) for q, _ in table]); H = np.array([si(h) for _, h in table])
            c2, c1, c0 = np.polyfit(Q, H, 2)
            curve = (c0, c1, c2)
        self.links.append({"name": name, "type": "pump", "a": a, "b": b, "curve": curve,
                           "power": None if power is None else si(power) * eff,
                           "head": None if head is None else si(head)})
        return self

    def valve(self, name, a, b, D, K):
        self.links.append({"name": name, "type": "valve", "a": a, "b": b, "D": si(D), "K": float(K)})
        return self

    # --------------------------------------------------------------- physics
    def _hloss(self, lk, Q):
        g = self.g
        if lk["type"] in ("pipe", "valve"):
            D = lk["D"]; A = math.pi * D * D / 4
            V = Q / A
            if lk["type"] == "valve":
                return lk["K"] * V * abs(V) / (2 * g)
            if lk.get("C"):
                hf = 10.67 * lk["L"] * abs(Q) ** 1.852 / (lk["C"] ** 1.852 * D ** 4.8704) * (1 if Q >= 0 else -1)
            else:
                Re = self.rho * abs(V) * D / self.mu
                f = _fD(max(Re, 1e-6), lk["eps"] / D) if Re > 1e-6 else 0.0
                if Re < 2300:
                    hf = 32 * self.mu * lk["L"] * V / (self.rho * g * D * D)  # exact laminar, linear in V
                else:
                    hf = f * lk["L"] / D * V * abs(V) / (2 * g)
            return hf + lk["K"] * V * abs(V) / (2 * g)
        if lk["type"] == "pump":
            if lk["power"] is not None:
                q = max(Q, 1e-9)
                return -lk["power"] / (self.rho * g * q)
            if lk["head"] is not None:
                return -lk["head"]
            a0, a1, a2 = lk["curve"]
            return -(a0 + a1 * Q + a2 * Q * abs(Q))
        raise ValueError(lk["type"])

    # --------------------------------------------------------------- solver
    def solve(self, Q0=0.01, tol=1e-10, maxit=200) -> Result:
        jn = [n for n, d in self.nodes.items() if d["kind"] == "jn"]
        jidx = {n: i for i, n in enumerate(jn)}
        nl, nj = len(self.links), len(jn)
        Q = np.full(nl, si(Q0))
        H = np.array([max((d["H"] for d in self.nodes.values() if d["kind"] == "res"), default=0.0)] * nj, float)

        def head(name, Hv):
            d = self.nodes[name]
            return d["H"] if d["kind"] == "res" else Hv[jidx[name]]

        def F(x):
            Qv, Hv = x[:nl], x[nl:]
            r = np.zeros(nl + nj)
            for k, lk in enumerate(self.links):
                r[k] = head(lk["a"], Hv) - head(lk["b"], Hv) - self._hloss(lk, Qv[k])
            for k, lk in enumerate(self.links):
                if lk["a"] in jidx:
                    r[nl + jidx[lk["a"]]] -= Qv[k]
                if lk["b"] in jidx:
                    r[nl + jidx[lk["b"]]] += Qv[k]
            for n in jn:
                r[nl + jidx[n]] -= self.nodes[n]["demand"]
            return r
        x = np.concatenate([Q, H])
        it = 0
        for it in range(maxit):
            r = F(x)
            if np.max(np.abs(r)) < tol:
                break
            J = np.zeros((nl + nj, nl + nj))
            for c in range(nl + nj):
                h = 1e-7 * max(1e-4, abs(x[c]))
                xp = x.copy(); xp[c] += h
                J[:, c] = (F(xp) - r) / h
            try:
                dx = np.linalg.solve(J, -r)
            except np.linalg.LinAlgError:
                dx = np.linalg.lstsq(J, -r, rcond=None)[0]
            lam = 1.0
            n0 = np.linalg.norm(r)
            while lam > 1e-4:
                xn = x + lam * dx
                if np.all(np.isfinite(F(xn))) and np.linalg.norm(F(xn)) < n0:
                    break
                lam /= 2
            x = x + lam * dx
        Qv, Hv = x[:nl], x[nl:]
        r = F(x)
        rep = Report(problem="Pipe network (Newton / Global Gradient)")
        rep.assumptions = ["steady incompressible flow", "Darcy friction factor (Colebrook / 64/Re)"]
        out = Result(report=rep)
        out["iterations"] = it
        links = {}
        for k, lk in enumerate(self.links):
            q = float(Qv[k])
            d = {"Q": q, "hL": float(self._hloss(lk, q))}
            if lk["type"] in ("pipe", "valve"):
                A = math.pi * lk["D"] ** 2 / 4
                d["V"] = q / A
                d["Re"] = self.rho * abs(q / A) * lk["D"] / self.mu
                if lk["type"] == "pipe" and not lk.get("C"):
                    d["f"] = 64 / d["Re"] if d["Re"] < 2300 else _fD(d["Re"], lk["eps"] / lk["D"])
                rep.step(f"Link {lk['name']}", "h = (fL/D + ΣK)V²/2g", f"Re = {fmt(d['Re'])}, f = {fmt(d.get('f'))}",
                         f"Q = {fmt(q)} m³/s, V = {fmt(d['V'])} m/s, h_L = {fmt(d['hL'])} m")
            else:
                d["H_pump"] = -d["hL"]
                d["W_useful"] = self.rho * self.g * q * d["H_pump"]
                rep.step(f"Pump {lk['name']}", "H_p(Q) operating point", "",
                         f"Q = {fmt(q)} m³/s, H_p = {fmt(d['H_pump'])} m")
            links[lk["name"]] = d
        heads = {n: float(head(n, Hv)) for n in self.nodes}
        out["links"] = links
        out["heads"] = heads
        out["pressure"] = {n: (heads[n] - self.nodes[n]["z"]) * self.rho * self.g for n in jn}
        mass = float(np.max(np.abs(r[nl:]))) if nj else 0.0
        energy = float(np.max(np.abs(r[:nl]))) if nl else 0.0
        out["mass_residual"] = mass; out["energy_residual"] = energy
        rep.check("nodal mass balance", mass < 1e-8, f"max |ΣQ| = {mass:.2e} m³/s")
        rep.check("link energy closure", energy < 1e-6, f"max residual = {energy:.2e} m")
        rep.results = {f"Q_{k}": v["Q"] for k, v in links.items()}
        rep.drawing = {"type": "network", "nodes": {n: d["kind"] for n, d in self.nodes.items()},
                       "links": [(l["name"], l["a"], l["b"], l["type"]) for l in self.links], "heads": heads}
        return out


def solve_inverse(build, target, lo, hi):
    """Find scalar parameter p in [lo, hi] such that target(build(p).solve()) == 0."""
    from scipy.optimize import brentq
    p = brentq(lambda p: target(build(p).solve()), lo, hi, xtol=1e-12)
    return p, build(p).solve()


# ------------------------------------------------------------- pump/system curves
def operating_point(pump_curve, static_head, k_sys=None, sys_curve=None, Qmax=10.0):
    """Intersection of H_pump(Q) with H_sys(Q) = Hs + k Q² (or user callable)."""
    from scipy.optimize import brentq
    hp = pump_curve if callable(pump_curve) else (lambda q, c=pump_curve: c[0] + c[1] * q + c[2] * q * q)
    hs = sys_curve if sys_curve else (lambda q: si(static_head) + k_sys * q * q)
    Q = brentq(lambda q: hp(q) - hs(q), 0.0, Qmax)
    rep = Report(problem="Pump operating point")
    rep.step("Intersection", "H_pump(Q) = H_sys(Q)", "Brent root", f"Q = {fmt(Q)} m³/s, H = {fmt(hp(Q))} m")
    rep.results = {"Q": Q, "H": hp(Q)}
    return Result(Q=Q, H=hp(Q), report=rep)


def combine_pumps(curves, mode="series"):
    """Return combined curve callable for identical or different pumps."""
    from scipy.optimize import brentq
    fs = [(lambda q, c=c: c[0] + c[1] * q + c[2] * q * q) for c in curves]
    if mode == "series":
        return lambda q: sum(f(q) for f in fs)

    def par(Hh):  # total Q at head H
        tot = 0.0
        for c, f in zip(curves, fs):
            if f(0) <= Hh:
                continue
            tot += brentq(lambda q: f(q) - Hh, 0.0, 1e3)
        return tot
    return par
