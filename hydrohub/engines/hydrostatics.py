"""HSE — Hydrostatics Engine (Module 01 / Chapter 3).

One engine, many geometries:
* plane_surface   : any polygonal plate (rectangle, triangle, circle, trapezoid,
                    user polygon) at any inclination, with stratified liquid
                    layers and an arbitrary surface pressure; resultant force,
                    centre of pressure, moment about any hinge line.
* curved_surface  : any 2-D curve (polyline / circular arc helper) with liquid
                    on either side; horizontal & vertical components, resultant,
                    line of action, moment about a point.
* manometer       : arbitrary chain of fluid columns between two points.
* floating_body   : draft from weight, metacentric height and stability for
                    box / vertical cylinder / user waterplane.
* pressure_profile: P(z) for layered or variable-density fluids (numeric integral).
"""
from __future__ import annotations
import math
import numpy as np
from scipy import integrate, optimize

from ..core.units import si
from ..core.report import Report, Result, fmt


# ------------------------------------------------------------------ helpers
def _layers(layers, g):
    """layers: list of (thickness, rho) from the free surface down; last
    thickness may be None (= infinite).  Returns callable P(depth)."""
    tops, rhos = [], []
    d = 0.0
    for th, rho in layers:
        tops.append(d)
        rhos.append(si(rho))
        d = d + (si(th) if th is not None else math.inf)

    def P(depth):
        p, d0 = 0.0, 0.0
        for i, (top, rho) in enumerate(zip(tops, rhos)):
            bot = tops[i + 1] if i + 1 < len(tops) else math.inf
            if depth <= bot:
                return p + rho * g * (depth - top)
            p += rho * g * (bot - top)
        return p
    return P


def polygon_shape(kind, **dim):
    """Return polygon vertices (x across, s down-slope from top) for standard shapes."""
    if kind == "rectangle":
        b, h = si(dim["b"]), si(dim["h"])
        return [(0, 0), (b, 0), (b, h), (0, h)]
    if kind == "triangle_apex_up":
        b, h = si(dim["b"]), si(dim["h"])
        return [(b / 2, 0), (b, h), (0, h)]
    if kind == "triangle_apex_down":
        b, h = si(dim["b"]), si(dim["h"])
        return [(0, 0), (b, 0), (b / 2, h)]
    if kind == "circle":
        R = si(dim["D"]) / 2 if "D" in dim else si(dim["R"])
        n = 720
        return [(R + R * math.sin(t), R - R * math.cos(t)) for t in np.linspace(0, 2 * math.pi, n, endpoint=False)]
    if kind == "semicircle_flat_top":
        R = si(dim["R"])
        n = 720
        return [(R - R * math.cos(t), R * math.sin(t)) for t in np.linspace(0, math.pi, n)]
    if kind == "trapezoid":
        bt, bb, h = si(dim["b_top"]), si(dim["b_bottom"]), si(dim["h"])
        off = (bb - bt) / 2
        return [(off, 0), (off + bt, 0), (bb, h), (0, h)]
    raise ValueError(kind)


def _poly_props(poly):
    """Area, centroid and second moments via Green's theorem (exact)."""
    A = cx = cy = Ixx = Iyy = Ixy = 0.0
    n = len(poly)
    for i in range(n):
        x0, y0 = poly[i]; x1, y1 = poly[(i + 1) % n]
        c = x0 * y1 - x1 * y0
        A += c; cx += (x0 + x1) * c; cy += (y0 + y1) * c
        Ixx += (y0 * y0 + y0 * y1 + y1 * y1) * c
        Iyy += (x0 * x0 + x0 * x1 + x1 * x1) * c
        Ixy += (x0 * y1 + 2 * x0 * y0 + 2 * x1 * y1 + x1 * y0) * c
    A /= 2.0
    cx /= 6.0 * A; cy /= 6.0 * A
    return abs(A), cx, cy, abs(Ixx / 12.0), abs(Iyy / 12.0), Ixy / 24.0 * (1 if A > 0 else -1)


def _width_at(poly, s):
    """Chord intervals of the polygon at slant coordinate s; returns (width, x_mid*width)."""
    xs = []
    n = len(poly)
    for i in range(n):
        (x0, y0), (x1, y1) = poly[i], poly[(i + 1) % n]
        if (y0 <= s < y1) or (y1 <= s < y0):
            xs.append(x0 + (s - y0) * (x1 - x0) / (y1 - y0))
    xs.sort()
    w = mx = 0.0
    for a, b in zip(xs[0::2], xs[1::2]):
        w += b - a
        mx += (b * b - a * a) / 2
    return w, mx


# ------------------------------------------------------------------ plane surface
def plane_surface(poly=None, shape=None, dims=None, theta="90 deg", s_top=0.0, P0=0.0,
                  layers=None, rho=1000.0, g=9.81, hinge_s=None, n=20000, back_pressure_atm=True):
    """Hydrostatic force on a plane surface.

    poly    : list of (x, s) vertices; s measured down the plate from its top edge.
    theta   : angle of plate with the horizontal (90 deg = vertical wall).
    s_top   : slant distance along the plate plane from the free surface to the top edge
              (vertical depth of top edge = s_top*sin(theta)).
    P0      : gage pressure on the free surface (Pa or string).
    layers  : [(thickness, rho), ...] stratified liquids; default one liquid of density rho.
    hinge_s : optional slant coordinate (from the top edge) of a horizontal hinge line;
              returns the moment of the pressure force about it.
    """
    th = si(theta); g = si(g); P0 = si(P0); s_top = si(s_top)
    if poly is None:
        poly = polygon_shape(shape, **(dims or {}))
    poly = [(si(x), si(s)) for x, s in poly]
    layers = layers or [(None, rho)]
    Pz = _layers(layers, g)
    smin = min(p[1] for p in poly); smax = max(p[1] for p in poly)
    A, xc, sc, Ixx_o, Iyy_o, Ixy_o = _poly_props(poly)
    # Gauss–Legendre on many sub-intervals (exact for piecewise-linear width*pressure)
    edges = sorted(set([p[1] for p in poly] + [smin, smax]))
    # add layer interfaces
    dep = 0.0
    for t_, _r in layers[:-1]:
        dep += si(t_)
        s_int = dep / math.sin(th) - s_top
        if smin < s_int < smax:
            edges.append(s_int)
    if smin < -s_top < smax:            # waterline crosses the plate (partially submerged)
        edges.append(-s_top)
    edges = sorted(set(edges))
    F = Ms = Mx = 0.0
    xg, wg = np.polynomial.legendre.leggauss(8)
    for a, b in zip(edges[:-1], edges[1:]):
        m = max(1, int(n * (b - a) / (smax - smin + 1e-30)) // 8)
        for k in range(m):
            lo = a + (b - a) * k / m; hi = a + (b - a) * (k + 1) / m
            for xi, wi in zip(xg, wg):
                s = (lo + hi) / 2 + (hi - lo) / 2 * xi
                w, mx = _width_at(poly, s)
                dep = (s + s_top) * math.sin(th)
                p = P0 + (Pz(dep) if dep > 0 else 0.0)   # dry part above the free surface: gauge P0 only
                dF = p * w * wi * (hi - lo) / 2
                F += dF; Ms += dF * s; Mx += p * mx * wi * (hi - lo) / 2
    sp_ = Ms / F if F else float("nan")
    xp = Mx / F if F else float("nan")
    hc = (s_top + sc) * math.sin(th)
    rep = Report(problem="Hydrostatic force on a plane surface")
    rep.given = {"area A": A, "theta (deg)": math.degrees(th), "s_top": s_top, "P0": P0}
    rho1 = si(layers[0][1])
    rep.step("Area & centroid", "A, s_C (Green's theorem)", "", f"A = {fmt(A)} m², s_C = {fmt(sc)} m")
    rep.step("Pressure at centroid (single layer form)", "P_C = P0 + ρ g h_C",
             f"{fmt(P0)} + {fmt(rho1)}·{g}·{fmt(hc)}", f"P_C = {fmt(P0 + Pz(hc))} Pa")
    rep.step("Resultant force", "F_R = ∫ P dA", "numerical (Gauss–Legendre)", f"F_R = {fmt(F)} N")
    rep.step("Centre of pressure (along plate, from top edge)", "s_P = ∫ s P dA / F_R", "", f"s_P = {fmt(sp_)} m")
    res = Result(F=F, A=A, s_c=sc, x_c=xc, s_p=sp_, x_p=xp, y_p=s_top + sp_,
                 depth_p=(s_top + sp_) * math.sin(th), h_c=hc, P_c=P0 + Pz(hc), report=rep)
    # independent analytic check (single fluid): F = P_C A ; y_P = y_C + I/(y_C A) (+P0 term)
    if len(layers) == 1 and s_top >= 0:
        yc = s_top + sc
        Fa = (P0 + rho1 * g * hc) * A
        Ixx_c = Ixx_o - A * sc * sc
        ypa = yc + Ixx_c / (A * (yc + P0 / (rho1 * g * math.sin(th))))
        rep.check("analytic F = P_C·A", abs(Fa - F) <= 1e-5 * abs(F), f"{fmt(Fa)} vs {fmt(F)}")
        rep.check("analytic y_P = y_C + I_xx,C/[(y_C + P0/ρg sinθ)A]", abs(ypa - (s_top + sp_)) < 1e-4 * max(1, ypa),
                  f"{fmt(ypa)} vs {fmt(s_top + sp_)}")
    if hinge_s is not None:
        hs = si(hinge_s)
        res["M_hinge"] = F * (sp_ - hs)
        rep.step("Moment about hinge line", "M = F_R (s_P − s_hinge)", f"{fmt(F)}·({fmt(sp_)}−{fmt(hs)})",
                 f"M = {fmt(res['M_hinge'])} N·m")
    rep.results = {k: v for k, v in res.items() if isinstance(v, float)}
    rep.drawing = {"type": "plane_gate", "poly": poly, "theta": th, "s_top": s_top, "s_p": sp_, "F": F}
    return res


# ------------------------------------------------------------------ curved surface
def arc(xc, zc, R, a0_deg, a1_deg, n=400):
    """Circular arc points (x, z) with angles measured from +x, counter-clockwise."""
    a = np.radians(np.linspace(a0_deg, a1_deg, n))
    return [(xc + R * math.cos(t), zc + R * math.sin(t)) for t in a]


def curved_surface(curve, z_surface, rho=1000.0, g=9.81, P0=0.0, width=1.0,
                   liquid_side="left", moment_about=None, layers=None):
    """Pressure force on a 2-D curved surface (per `width`).

    curve       : list of (x, z) points (z upward).  The liquid lies on the
                  `liquid_side` ('left' or 'right') when walking along the curve.
    z_surface   : elevation of the free surface.
    Returns FH (+x), FV (+z), resultant, angle, and moment about a point.
    The force is the force *exerted by the liquid on the surface*.
    """
    g = si(g); P0 = si(P0); width = si(width); zs = si(z_surface)
    pts = np.array([(si(x), si(z)) for x, z in curve], float)
    Pz = _layers(layers or [(None, rho)], g)
    Fx = Fz = M = 0.0
    mx, mz = (0.0, 0.0) if moment_about is None else (si(moment_about[0]), si(moment_about[1]))
    xg, wg = np.polynomial.legendre.leggauss(4)
    for (x0, z0), (x1, z1) in zip(pts[:-1], pts[1:]):
        dx, dz = x1 - x0, z1 - z0
        L = math.hypot(dx, dz)
        if L == 0:
            continue
        # normal pointing from liquid into the surface
        nx, nz = (dz / L, -dx / L) if liquid_side == "left" else (-dz / L, dx / L)
        for xi, wi in zip(xg, wg):
            t = 0.5 + 0.5 * xi
            x = x0 + t * dx; z = z0 + t * dz
            depth = zs - z
            p = P0 + (Pz(depth) if depth > 0 else 0.0)
            dF = p * L * wi * 0.5 * width
            fx, fz = dF * nx, dF * nz
            Fx += fx; Fz += fz
            M += (x - mx) * fz - (z - mz) * fx
    FR = math.hypot(Fx, Fz)
    ang = math.degrees(math.atan2(abs(Fz), abs(Fx)))
    rep = Report(problem="Hydrostatic force on a curved surface")
    rep.step("Horizontal component", "F_H = ∫ P n_x dA (= force on vertical projection)", "", f"F_H = {fmt(Fx)} N")
    rep.step("Vertical component", "F_V = ∫ P n_z dA (= weight of liquid above/below)", "", f"F_V = {fmt(Fz)} N")
    rep.step("Resultant", "F_R = √(F_H² + F_V²); tanθ = F_V/F_H", "", f"F_R = {fmt(FR)} N, θ = {fmt(ang)}°")
    res = Result(FH=Fx, FV=Fz, FR=FR, angle=ang, M=M, report=rep)
    rep.results = dict(res)
    rep.drawing = {"type": "curved_gate", "curve": pts.tolist(), "z_surface": zs}
    return res


# ------------------------------------------------------------------ manometer
def manometer(P_start, segments, g=9.81):
    """segments: list of (rho_or_SG_tuple, dz_down) traversed from the start point.
    dz_down > 0 when moving downward (pressure increases)."""
    g = si(g)
    P = si(P_start)
    rep = Report(problem="Manometer chain")
    terms = []
    for rho, dz in segments:
        r = si(rho); d = si(dz)
        P += r * g * d
        terms.append(f"{'+' if d >= 0 else '−'} {fmt(r)}·{g}·{fmt(abs(d))}")
    rep.step("Pressure chain", "P_end = P_start + Σ ρ_i g Δz_i(down)", f"{fmt(si(P_start))} " + " ".join(terms),
             f"P_end = {fmt(P)} Pa")
    rep.results = {"P_end": P}
    return Result(P_end=P, report=rep)


def manometer_solve_start(P_end, segments, g=9.81):
    """Inverse: start pressure given end pressure."""
    g = si(g)
    P = si(P_end) - sum(si(r) * g * si(d) for r, d in segments)
    rep = Report(problem="Manometer chain (inverse)")
    rep.step("Inverse chain", "P_start = P_end − Σ ρ g Δz", "", f"P_start = {fmt(P)} Pa")
    rep.results = {"P_start": P}
    return Result(P_start=P, report=rep)


# ------------------------------------------------------------------ pressure profile
def pressure_profile(rho_of_z, z_bottom, P_top=0.0, g=9.81):
    """P(z) for density varying with depth z (downward) — numerical integral."""
    g = si(g); zb = si(z_bottom)
    val, err = integrate.quad(lambda z: rho_of_z(z) * g, 0.0, zb, epsabs=1e-10, limit=200)
    P = si(P_top) + val
    rep = Report(problem="Variable-density hydrostatic pressure")
    rep.step("Integrate", "P = P_top + ∫ ρ(z) g dz", f"quad error ≈ {fmt(err)}", f"P = {fmt(P)} Pa")
    rep.results = {"P": P}
    return Result(P=P, report=rep)


# ------------------------------------------------------------------ floating body
def floating_body(shape, weight=None, mass=None, rho_f=1000.0, zG=None, g=9.81, **dim):
    """Draft and metacentric stability of a floating body.

    shape 'box' (L, B, H) or 'vcylinder' (D, H) or 'hcylinder' (D, L).
    zG : height of centre of gravity above the keel (default H/2 homogeneous).
    """
    g = si(g); rho_f = si(rho_f)
    W = si(weight) if weight is not None else si(mass) * g
    rep = Report(problem=f"Floating body ({shape}) — draft & stability")
    if shape == "box":
        L, B, H = si(dim["L"]), si(dim["B"]), si(dim["H"])
        d = W / (rho_f * g * L * B)
        Vsub = L * B * d
        I = L * B ** 3 / 12.0
        zB = d / 2
    elif shape == "vcylinder":
        D, H = si(dim["D"]), si(dim["H"])
        A = math.pi * D ** 2 / 4
        d = W / (rho_f * g * A)
        Vsub = A * d
        I = math.pi * D ** 4 / 64
        zB = d / 2
    elif shape == "hcylinder":
        D, L = si(dim["D"]), si(dim["L"])
        R = D / 2
        H = D

        def seg(dd):  # submerged area for draft dd
            a = math.acos((R - dd) / R)
            return R * R * (a - math.sin(a) * math.cos(a))
        d = optimize.brentq(lambda dd: seg(dd) * L * rho_f * g - W, 1e-12, D - 1e-12)
        Vsub = seg(d) * L
        c = 2 * math.sqrt(max(0.0, R * R - (R - d) ** 2))
        I = L * c ** 3 / 12
        a = math.acos((R - d) / R)
        ybar = 4 * R * math.sin(a) ** 3 / (3 * (2 * a - math.sin(2 * a)))  # centroid below centre
        zB = R - ybar
    else:
        raise ValueError(shape)
    if d > H:
        rep.warnings.append("Body sinks (draft exceeds height).")
    zG = si(zG) if zG is not None else H / 2
    BM = I / Vsub
    GM = zB + BM - zG
    rep.step("Draft from equilibrium", "W = ρ_f g V_sub", f"{fmt(W)} = {fmt(rho_f)}·{g}·V_sub", f"draft = {fmt(d)} m")
    rep.step("Metacentric radius", "BM = I_waterplane / V_sub", f"{fmt(I)}/{fmt(Vsub)}", f"BM = {fmt(BM)} m")
    rep.step("Metacentric height", "GM = z_B + BM − z_G", f"{fmt(zB)} + {fmt(BM)} − {fmt(zG)}", f"GM = {fmt(GM)} m")
    stab = "stable" if GM > 0 else ("neutral" if GM == 0 else "unstable")
    rep.results = {"draft": d, "Vsub": Vsub, "BM": BM, "GM": GM}
    return Result(draft=d, Vsub=Vsub, BM=BM, GM=GM, zB=zB, stability=stab, report=rep)
