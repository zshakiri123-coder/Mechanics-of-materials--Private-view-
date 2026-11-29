"""OCE — Open-Channel Engine (Module 06/07, Chapter 13).

One engine, any cross-section:
  Rect, Trap, Triangle, Circle, Parabolic, Natural/compound polygon with
  per-segment Manning n (divided-channel conveyance method).

Problem families
  geometry (A, P, Rh, T, Dh) · uniform flow (Q or normal depth or slope or n)
  · critical depth / Froude / specific energy / alternate depths
  · hydraulic jump (any section, momentum function) · GVF profile
  classification + integration (RK4 and direct-step, cross-checked)
  · sluice gate free & drowned (energy + momentum, Henderson) · bump / step
  and width transitions with choking check · weirs · best hydraulic section.
"""
from __future__ import annotations
import math
import numpy as np
from scipy import optimize, integrate

from ..core.units import si
from ..core.report import Report, Result, fmt

G = 9.81


# =================================================================== sections
class Section:
    n = None

    def A(self, y): raise NotImplementedError
    def P(self, y): raise NotImplementedError
    def T(self, y): raise NotImplementedError

    def Rh(self, y): return self.A(y) / self.P(y)
    def Dh(self, y): return self.A(y) / self.T(y)

    def ybar(self, y):
        """Depth of centroid below free surface (numerical)."""
        return integrate.quad(lambda s: (y - s) * self.T(s), 0, y, limit=200)[0] / self.A(y)

    def conveyance(self, y, n=None, kn=1.0):
        n = n or self.n
        return kn / n * self.A(y) * self.Rh(y) ** (2 / 3)

    def ymax(self):
        return 1e3


class Rect(Section):
    def __init__(self, b, n=None):
        self.b = si(b); self.n = n
    def A(self, y): return self.b * y
    def P(self, y): return self.b + 2 * y
    def T(self, y): return self.b
    def ybar(self, y): return y / 2


class Trap(Section):
    """bottom width b, side slope z (H:V) or side angle theta from horizontal."""
    def __init__(self, b, z=None, theta=None, n=None):
        self.b = si(b); self.n = n
        self.z = z if z is not None else 1 / math.tan(si(theta))
    def A(self, y): return (self.b + self.z * y) * y
    def P(self, y): return self.b + 2 * y * math.sqrt(1 + self.z ** 2)
    def T(self, y): return self.b + 2 * self.z * y
    def ybar(self, y): return y * (3 * self.b + 2 * self.z * y) / (6 * (self.b + self.z * y))


class Triangle(Trap):
    def __init__(self, z=None, theta=None, n=None):
        super().__init__(0.0, z=z, theta=theta, n=n)


class Circle(Section):
    def __init__(self, D, n=None):
        self.D = si(D); self.n = n
    def _th(self, y):
        y = min(max(y, 0.0), self.D)
        return 2 * math.acos(1 - 2 * y / self.D)
    def A(self, y):
        t = self._th(y); return self.D ** 2 / 8 * (t - math.sin(t))
    def P(self, y): return self.D * self._th(y) / 2
    def T(self, y):
        return max(self.D * math.sin(self._th(y) / 2), 1e-12)
    def ymax(self): return self.D * 0.9999


class Parabolic(Section):
    """y = x² / (4 f) -> top width T = 2·sqrt(4 f y); given via top width Ts at depth ys."""
    def __init__(self, Ts, ys, n=None):
        self.k = si(Ts) / (2 * math.sqrt(si(ys)))  # half-width = k sqrt(y)
        self.n = n
    def T(self, y): return 2 * self.k * math.sqrt(max(y, 0))
    def A(self, y): return 4 / 3 * self.k * y ** 1.5
    def P(self, y):
        return integrate.quad(lambda s: 2 * math.sqrt(1 + (self.k / (2 * math.sqrt(s))) ** 2) if s > 0 else 0,
                              0, y, limit=200)[0]


class Natural(Section):
    """Irregular / compound section from survey points (x, z) with Manning n per segment.

    Conveyance is computed by the divided-channel method: the wetted area is split by
    vertical lines through the `split_x` stations, each subsection has its own n
    (wetted-perimeter weighted if several n are in it), K = Σ K_i, n_eff from K.
    """
    def __init__(self, pts, n_seg=None, split_x=()):
        self.pts = [(si(x), si(z)) for x, z in pts]
        self.zmin = min(z for _, z in self.pts)
        self.n_seg = n_seg or [0.03] * (len(self.pts) - 1)
        self.split = sorted(si(s) for s in split_x)
        self.n = None

    def _wet(self, y, x_lo=-1e18, x_hi=1e18):
        wl = self.zmin + y
        A = P = Tw = 0.0
        nP = 0.0
        for i, ((x0, z0), (x1, z1)) in enumerate(zip(self.pts[:-1], self.pts[1:])):
            # clip segment to [x_lo, x_hi]
            if max(x0, x1) <= x_lo or min(x0, x1) >= x_hi or x0 == x1 and not (x_lo <= x0 <= x_hi):
                continue
            xa, za, xb, zb = x0, z0, x1, z1
            if x1 != x0:
                def zat(x): return z0 + (z1 - z0) * (x - x0) / (x1 - x0)
                if xa < x_lo: xa, za = x_lo, zat(x_lo)
                if xb > x_hi: xb, zb = x_hi, zat(x_hi)
                if xb < x_lo: xb, zb = x_lo, zat(x_lo)
                if xa > x_hi: xa, za = x_hi, zat(x_hi)
            # wet portion of segment
            da, db = wl - za, wl - zb
            if da <= 0 and db <= 0:
                continue
            if da < 0 or db < 0:
                t = da / (da - db)
                xm = xa + t * (xb - xa)
                if da < 0:
                    xa, za, da = xm, wl, 0.0
                else:
                    xb, zb, db = xm, wl, 0.0
            dx = xb - xa
            A += 0.5 * (da + db) * abs(dx)
            L = math.hypot(dx, zb - za)
            P += L; Tw += abs(dx)
            nP += L * self.n_seg[i] ** 1.5
        n_eq = (nP / P) ** (2 / 3) if P > 0 else 0.03
        return A, P, Tw, n_eq

    def A(self, y): return self._wet(y)[0]
    def P(self, y): return self._wet(y)[1]
    def T(self, y): return max(self._wet(y)[2], 1e-12)

    def subsections(self, y):
        edges = [-1e18] + self.split + [1e18]
        out = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            A, P, Tw, n = self._wet(y, lo, hi)
            if A > 0:
                out.append({"A": A, "P": P, "T": Tw, "n": n, "Rh": A / P})
        return out

    def conveyance(self, y, n=None, kn=1.0):
        return sum(kn / s["n"] * s["A"] * s["Rh"] ** (2 / 3) for s in self.subsections(y))


def make_section(kind, **p):
    return {"rect": Rect, "trap": Trap, "triangle": Triangle, "circle": Circle,
            "parabolic": Parabolic, "natural": Natural}[kind](**p)


# =================================================================== core functions
def _root(f, lo, hi, n=400):
    xs = np.logspace(math.log10(lo), math.log10(hi), n)
    vals = [f(x) for x in xs]
    roots = []
    for a, b, fa, fb in zip(xs[:-1], xs[1:], vals[:-1], vals[1:]):
        if np.isfinite(fa) and np.isfinite(fb) and fa * fb < 0:
            roots.append(optimize.brentq(f, a, b, xtol=1e-14))
    return roots


def uniform_flow(sec, S0, n=None, y=None, Q=None, kn=1.0):
    """Manning uniform flow. Give y -> Q, or Q -> normal depth yn."""
    S0 = si(S0)
    n = n if n is not None else sec.n
    rep = Report(problem="Uniform flow (Manning)")
    if sec.__class__.__name__ != "Natural" and n is None:
        raise ValueError("Manning n required")
    if y is not None:
        y = si(y)
        K = sec.conveyance(y, n, kn)
        Q = K * math.sqrt(S0)
        rep.step("Geometry", "A(y), P(y), R_h = A/P", "",
                 f"A = {fmt(sec.A(y))} m², P = {fmt(sec.P(y))} m, R_h = {fmt(sec.Rh(y))} m")
        rep.step("Manning", "Q = (a/n) A R_h^{2/3} S0^{1/2}", f"K = {fmt(K)}", f"Q = {fmt(Q)} m³/s")
    else:
        Q = si(Q)
        roots = _root(lambda yy: sec.conveyance(yy, n, kn) * math.sqrt(S0) - Q, 1e-6, sec.ymax())
        if not roots:
            raise ValueError("No normal depth found (flow exceeds capacity?)")
        y = roots[0]
        rep.step("Normal depth", "Q = (a/n) A(y_n) R_h(y_n)^{2/3} S0^{1/2}", "Brent root", f"y_n = {fmt(y)} m")
        if len(roots) > 1:
            rep.warnings.append(f"Multiple normal depths (closed conduit): {[round(r, 4) for r in roots]}")
    A = sec.A(y)
    V = Q / A
    Fr = V / math.sqrt(G * sec.Dh(y))
    n_eff = kn * A * sec.Rh(y) ** (2 / 3) * math.sqrt(S0) / Q
    rep.results = {"Q": Q, "y": y, "V": V, "Fr": Fr, "n_eff": n_eff}
    return Result(Q=Q, y=y, A=A, V=V, Fr=Fr, Rh=sec.Rh(y), n_eff=n_eff, report=rep)


def critical_depth(sec, Q, g=G):
    Q = si(Q)
    yc = _root(lambda y: Q * Q * sec.T(y) / (g * sec.A(y) ** 3) - 1, 1e-6, sec.ymax())[0]
    Vc = Q / sec.A(yc)
    Ec = yc + Vc ** 2 / (2 * g)
    rep = Report(problem="Critical depth")
    rep.step("Critical condition", "Q² T / (g A³) = 1  (Fr = 1)", "Brent root", f"y_c = {fmt(yc)} m")
    rep.results = {"yc": yc, "Vc": Vc, "Ec": Ec}
    return Result(yc=yc, Vc=Vc, Ec=Ec, report=rep)


def specific_energy(sec, Q, y=None, E=None, g=G):
    """Specific energy at y, Froude, and alternate depth(s) for the same E."""
    Q = si(Q)
    rep = Report(problem="Specific energy & alternate depths")
    yc = critical_depth(sec, Q, g).yc
    if y is not None:
        y = si(y)
        E = y + (Q / sec.A(y)) ** 2 / (2 * g)
    E = si(E)
    f = lambda yy: yy + (Q / sec.A(yy)) ** 2 / (2 * g) - E
    roots = _root(f, 1e-6, min(sec.ymax(), E * 1.0001)) if E >= yc else []
    V = Q / sec.A(y) if y else None
    Fr = V / math.sqrt(g * sec.Dh(y)) if y else None
    alt = None
    if y is not None and roots:
        others = [r for r in roots if abs(r - y) > 1e-6 * y]
        alt = others[0] if others else None
    rep.step("Specific energy", "E_s = y + V²/2g", "", f"E_s = {fmt(E)} m")
    if y is not None:
        rep.step("Froude number", "Fr = V/√(g D_h)", "", f"Fr = {fmt(Fr)} ({'super' if Fr > 1 else 'sub'}critical)")
    rep.step("Alternate depths", "y + Q²/(2gA²) = E_s", "", ", ".join(fmt(r) for r in roots))
    rep.results = {"E": E, "Fr": Fr, "yc": yc, "y_alt": alt}
    return Result(E=E, V=V, Fr=Fr, yc=yc, roots=roots, y_alt=alt, report=rep)


def momentum_function(sec, Q, y, g=G):
    return si(Q) ** 2 / (g * sec.A(y)) + sec.A(y) * sec.ybar(y)


def hydraulic_jump(sec, Q, y1, g=G, rho=1000.0):
    """Conjugate depth from momentum function M(y1) = M(y2) — any section."""
    Q, y1 = si(Q), si(y1)
    M1 = momentum_function(sec, Q, y1, g)
    yc = critical_depth(sec, Q, g).yc
    sup = y1 < yc
    if sup:
        y2 = optimize.brentq(lambda y: momentum_function(sec, Q, y, g) - M1, yc, min(sec.ymax(), 1e3))
    else:
        y2 = optimize.brentq(lambda y: momentum_function(sec, Q, y, g) - M1, 1e-9, yc)
    V1, V2 = Q / sec.A(y1), Q / sec.A(y2)
    E1 = y1 + V1 ** 2 / (2 * g); E2 = y2 + V2 ** 2 / (2 * g)
    hL = E1 - E2
    Fr1 = V1 / math.sqrt(g * sec.Dh(y1)); Fr2 = V2 / math.sqrt(g * sec.Dh(y2))
    rep = Report(problem="Hydraulic jump (momentum function)")
    rep.step("Momentum function", "M = Q²/(gA) + A ȳ", f"M1 = {fmt(M1)}", f"y2 = {fmt(y2)} m")
    rep.step("Head loss", "h_L = E1 − E2", f"{fmt(E1)} − {fmt(E2)}", f"h_L = {fmt(hL)} m")
    rep.check("momentum balance M1 = M2", abs(momentum_function(sec, Q, y2, g) - M1) < 1e-8 * M1)
    rep.check("energy dissipated ≥ 0 (2nd law)", hL >= -1e-12)
    if isinstance(sec, Rect):
        y2a = y1 * 0.5 * (-1 + math.sqrt(1 + 8 * Fr1 ** 2))
        rep.check("Bélanger closed form (rect.)", abs(y2a - y2) < 1e-6 * y2, f"{fmt(y2a)}")
    P = rho * g * Q * hL
    rep.results = {"y2": y2, "Fr1": Fr1, "Fr2": Fr2, "hL": hL, "dissipation_ratio": hL / E1, "P_diss": P}
    return Result(y2=y2, V2=V2, Fr1=Fr1, Fr2=Fr2, hL=hL, E1=E1, dissipation_ratio=hL / E1,
                  P_diss=P, report=rep)


# =================================================================== GVF
def classify_profile(yn, yc, y, S0):
    if S0 < 0:
        letter = "A"
    elif S0 == 0:
        letter = "H"
    elif abs(yn - yc) < 1e-9 * yc:
        letter = "C"
    elif yn > yc:
        letter = "M"
    else:
        letter = "S"
    hi, lo = (max(yn, yc), min(yn, yc)) if letter in "MSC" else (yc, 0)
    if letter in "HA":
        zone = 2 if y > yc else 3
    else:
        zone = 1 if y > hi else (2 if y > lo else 3)
    return f"{letter}{zone}"


def gvf_profile(sec, Q, S0, n, y_start, x_length, steps=200, kn=1.0, g=G, direction=None):
    """Integrate dy/dx = (S0 − Sf)/(1 − Fr²) from a control depth.

    Subcritical profiles are integrated upstream (x negative) and supercritical
    downstream automatically unless `direction` (+1/−1) is given.  An independent
    direct-step computation is run between the same end depths for verification.
    """
    Q, S0, y0, Lx = si(Q), si(S0), si(y_start), si(x_length)

    def Sf(y):
        return (Q / sec.conveyance(y, n, kn)) ** 2

    def dydx(x, y):
        yy = max(y[0] if hasattr(y, "__len__") else y, 1e-9)
        Fr2 = Q * Q * sec.T(yy) / (g * sec.A(yy) ** 3)
        return (S0 - Sf(yy)) / (1 - Fr2)
    yc = critical_depth(sec, Q, g).yc
    yn = uniform_flow(sec, S0, n, Q=Q, kn=kn).y if S0 > 0 else math.inf
    ptype = classify_profile(yn if math.isfinite(yn) else 1e9, yc, y0, S0)
    if direction is None:
        direction = -1 if y0 > yc else 1
    xs = np.linspace(0, direction * Lx, steps + 1)
    sol = integrate.solve_ivp(lambda x, y: [dydx(x, y)], (0, direction * Lx), [y0], t_eval=xs,
                              rtol=1e-9, atol=1e-11, method="RK45")
    ys = sol.y[0]
    # direct step between y0 and y_end (independent check)
    yend = ys[-1]
    N = 400
    yy = np.linspace(y0, yend, N + 1)
    dist = 0.0
    for a, b in zip(yy[:-1], yy[1:]):
        Ea = a + (Q / sec.A(a)) ** 2 / (2 * g); Eb = b + (Q / sec.A(b)) ** 2 / (2 * g)
        Sfm = 0.5 * (Sf(a) + Sf(b))
        dist += (Eb - Ea) / (S0 - Sfm)
    rep = Report(problem="Gradually varied flow profile")
    rep.step("Control depths", "y_n (Manning), y_c (Fr = 1)", "", f"y_n = {fmt(yn)} m, y_c = {fmt(yc)} m")
    rep.step("Profile type", "zone by y vs y_n, y_c", "", ptype)
    rep.step("Integration", "dy/dx = (S0 − Sf)/(1 − Fr²)", "RK45 adaptive",
             f"y({fmt(direction * Lx)} m) = {fmt(yend)} m")
    ok = abs(abs(dist) - Lx) < 0.01 * Lx
    rep.check("direct-step distance agrees with RK integration (1%)", ok, f"{fmt(abs(dist))} vs {fmt(Lx)} m")
    rep.results = {"yn": yn, "yc": yc, "y_end": yend, "type": ptype}
    rep.drawing = {"type": "gvf", "x": xs.tolist(), "y": ys.tolist(), "yn": yn, "yc": yc, "S0": S0}
    return Result(x=xs, y=ys, yn=yn, yc=yc, y_end=yend, type=ptype, direct_step_L=abs(dist), report=rep)


def direct_step(sec, Q, S0, n, y1, y2, N=200, kn=1.0, g=G):
    """Distance between depths y1 and y2 by the direct step method."""
    Q, S0 = si(Q), si(S0)
    yy = np.linspace(si(y1), si(y2), N + 1)
    Sf = lambda y: (Q / sec.conveyance(y, n, kn)) ** 2
    x = 0.0
    for a, b in zip(yy[:-1], yy[1:]):
        Ea = a + (Q / sec.A(a)) ** 2 / (2 * g); Eb = b + (Q / sec.A(b)) ** 2 / (2 * g)
        x += (Eb - Ea) / (S0 - 0.5 * (Sf(a) + Sf(b)))
    rep = Report(problem="Direct step")
    rep.step("Σ Δx", "Δx = ΔE_s / (S0 − S̄f)", f"N = {N}", f"L = {fmt(x)} m")
    rep.results = {"L": x}
    return Result(L=x, report=rep)


# =================================================================== structures
def sluice_gate(y1, a, b=1.0, y3=None, Cc=0.61, g=G):
    """Sluice gate: free outflow (energy, contraction Cc) or drowned outflow
    (energy upstream→vena + momentum vena→downstream, Henderson 1966)."""
    y1, a, b = si(y1), si(a), si(b)
    y2 = Cc * a
    rep = Report(problem="Sluice gate")
    q_free = y2 * math.sqrt(2 * g * (y1 - y2) / (1 - (y2 / y1) ** 2))
    if y3 is None:
        q, mode, yv = q_free, "free", y2
        y3c = y2 * 0.5 * (-1 + math.sqrt(1 + 8 * q * q / (g * y2 ** 3)))
        rep.step("Free outflow (energy)", "y1 + q²/(2g y1²) = y2 + q²/(2g y2²), y2 = Cc a", "",
                 f"q = {fmt(q)} m²/s")
    else:
        y3 = si(y3)
        y3c = y2 * 0.5 * (-1 + math.sqrt(1 + 8 * q_free ** 2 / (g * y2 ** 3)))
        if y3 <= y3c:
            q, mode, yv = q_free, "free (tailwater below conjugate depth)", y2
        else:
            def eqs(x):
                q, y = x
                e1 = y1 + q * q / (2 * g * y1 * y1) - y - q * q / (2 * g * y2 * y2)
                e2 = y * y / 2 + q * q / (g * y2) - y3 * y3 / 2 - q * q / (g * y3)
                return [e1, e2]
            q, yv = optimize.fsolve(eqs, [0.5 * q_free, 0.5 * (y1 + y3)], xtol=1e-12)
            mode = "drowned"
            rep.step("Drowned outflow", "energy 1→vena; momentum vena→3", "Newton",
                     f"q = {fmt(q)} m²/s, y_vena = {fmt(yv)} m")
    Q = q * b
    Cd = Q / (b * a * math.sqrt(2 * g * y1))
    rep.step("Discharge coefficient", "Q = C_d b a √(2 g y1)", "", f"C_d = {fmt(Cd)}, Q = {fmt(Q)} m³/s")
    rep.results = {"Q": Q, "Cd": Cd, "mode": mode}
    return Result(Q=Q, q=q, Cd=Cd, mode=mode, y_conj_free=y3c, report=rep)


def bump(y1, V1=None, Q=None, dz=0.0, b1=1.0, b2=None, g=G):
    """Flow over a bump (dz>0) / drop and/or width change in a rectangular channel."""
    y1 = si(y1); b1 = si(b1); b2 = si(b2) if b2 is not None else b1; dz = si(dz)
    Q = si(Q) if Q is not None else si(V1) * y1 * b1
    q2 = Q / b2
    V1 = Q / (b1 * y1)
    E1 = y1 + V1 ** 2 / (2 * g)
    Fr1 = V1 / math.sqrt(g * y1)
    yc2 = (q2 ** 2 / g) ** (1 / 3)
    Ec2 = 1.5 * yc2
    E2 = E1 - dz
    rep = Report(problem="Bump / transition (rectangular)")
    rep.step("Upstream energy", "E1 = y1 + V1²/2g", "", f"E1 = {fmt(E1)} m, Fr1 = {fmt(Fr1)}")
    if E2 < Ec2:
        rep.warnings.append("Choked flow: bump exceeds critical height; upstream depth will rise.")
        return Result(choked=True, E1=E1, dz_max=E1 - Ec2, report=rep)
    roots = _root(lambda y: y + q2 ** 2 / (2 * g * y * y) - E2, 1e-6, E2 * 1.0001)
    y2 = max(roots) if Fr1 < 1 else min(roots)
    rep.step("Energy over bump", "E2 = E1 − Δz = y2 + q²/(2g y2²)", "", f"y2 = {fmt(y2)} m (roots {', '.join(fmt(r) for r in roots)})")
    surf = y2 + dz
    rep.results = {"y2": y2, "surface_change": surf - y1}
    return Result(y2=y2, choked=False, E1=E1, surface_change=surf - y1, depression=y1 - surf,
                  dz_max=E1 - Ec2, roots=roots, report=rep)


def weir(kind, H=None, b=1.0, Pw=None, theta=None, y1=None, Cwd=None, g=G):
    """Discharge over sharp-crested rectangular / V-notch, broad-crested weirs."""
    b = si(b)
    Pw = si(Pw) if Pw is not None else None
    H = si(H) if H is not None else si(y1) - Pw
    rep = Report(problem=f"Weir ({kind})")
    if kind == "sharp_rect":
        Cwd = Cwd or 0.598 + 0.0897 * H / Pw
        Q = Cwd * 2 / 3 * b * math.sqrt(2 * g) * H ** 1.5
        f = "Q = C_wd (2/3) b √(2g) H^{3/2},  C_wd = 0.598 + 0.0897 H/P_w"
    elif kind == "vnotch":
        th = si(theta)
        Cwd = Cwd or 0.58
        Q = Cwd * 8 / 15 * math.tan(th / 2) * math.sqrt(2 * g) * H ** 2.5
        f = "Q = C_wd (8/15) tan(θ/2) √(2g) H^{5/2}"
    elif kind == "broad":
        Cwd = Cwd or 0.65 / math.sqrt(1 + H / Pw)
        Q = Cwd * b * math.sqrt(g) * (2 / 3) ** 1.5 * H ** 1.5
        f = "Q = C_wd b √g (2/3)^{3/2} H^{3/2},  C_wd = 0.65/√(1+H/P_w)"
    else:
        raise ValueError(kind)
    rep.step("Weir equation", f, f"H = {fmt(H)} m, C_wd = {fmt(Cwd)}", f"Q = {fmt(Q)} m³/s")
    rep.results = {"Q": Q, "Cwd": Cwd, "H": H}
    return Result(Q=Q, Cwd=Cwd, H=H, report=rep)


def best_section(kind, Q, S0, n, kn=1.0):
    """Best hydraulic cross section (minimum wetted perimeter)."""
    Q, S0 = si(Q), si(S0)
    rep = Report(problem=f"Best hydraulic section ({kind})")
    if kind == "rect":
        # y = b/2 -> A = b²/2, R = b/4
        b = (Q * n / (kn * 0.5 * (0.25) ** (2 / 3) * math.sqrt(S0))) ** (3 / 8)
        y = b / 2
        sec = Rect(b)
    elif kind == "trap":
        # theta = 60°, y = b√3/2
        th = math.radians(60)
        f = lambda b: kn / n * Trap(b, theta=th).A(b * math.sqrt(3) / 2) * \
            Trap(b, theta=th).Rh(b * math.sqrt(3) / 2) ** (2 / 3) * math.sqrt(S0) - Q
        b = optimize.brentq(f, 1e-6, 1e3)
        y = b * math.sqrt(3) / 2
        sec = Trap(b, theta=th)
    elif kind == "circle":
        # half-full semicircle: A = πD²/8, R = D/4  (b returned as the diameter D)
        b = (Q * n / (kn * math.pi / 8 * 0.25 ** (2 / 3) * math.sqrt(S0))) ** (3 / 8)
        y = b / 2
        sec = Circle(b)
    else:
        raise ValueError(kind)
    rep.step("Optimum proportions", "rect: y=b/2; trap: θ=60°, y=√3 b/2; circle: half-full (y=D/2)", "", f"b = {fmt(b)} m, y = {fmt(y)} m")
    rep.results = {"b": b, "y": y, "A": sec.A(y), "P": sec.P(y)}
    return Result(b=b, y=y, A=sec.A(y), P=sec.P(y), report=rep)
