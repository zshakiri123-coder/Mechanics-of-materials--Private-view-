"""VDE — Viscous Devices Engine (Chapter 2 extension, added for book problems 2-45..2-51).

Rheology: Newtonian τ = μγ̇, Bingham τ = τy + μγ̇, Herschel–Bulkley τ = τy + K γ̇^m,
power-law τ = K γ̇^m.  Linear velocity profile across thin gaps (γ̇ = ΔV/h).

* disk_torque      : parallel-disk clutch / damper, N driving disks (2N wetted faces) or any face count,
                     relative angular speed; numerical quadrature of ∫ τ(ωr/h) 2π r² dr.
* cylinder_torque  : concentric-cylinder viscometer / journal (thin gap), solves torque or viscosity.
* film_drag        : plate dragged through one or more oil films (layered Couette), force per layer.
"""
from __future__ import annotations
import math
from scipy import integrate, optimize

from ..core.units import si
from ..core.report import Report, Result, fmt


def tau_model(model="newtonian", mu=None, tau_y=0.0, K=None, m=1.0):
    mu = si(mu) if mu is not None else None
    tau_y = si(tau_y); K = si(K) if K is not None else None
    if model == "newtonian":
        return lambda g: mu * g
    if model == "bingham":
        return lambda g: tau_y + mu * g
    if model in ("herschel_bulkley", "hb"):
        return lambda g: tau_y + K * g ** m
    if model == "power_law":
        return lambda g: K * g ** m
    raise ValueError(model)


def disk_torque(R1, R2, h, omega, faces=2, model="newtonian", mu=None, tau_y=0.0, K=None, m=1.0):
    R1, R2, h, w = si(R1), si(R2), si(h), si(omega)
    tau = tau_model(model, mu, tau_y, K, m)
    T1, err = integrate.quad(lambda r: tau(w * r / h) * 2 * math.pi * r * r, R1, R2, limit=200, epsabs=1e-12)
    T = faces * T1
    rep = Report(problem=f"Viscous disk torque ({model})")
    rep.step("Shear rate", "γ̇ = ω r / h (linear profile in gap)", f"ω = {fmt(w)} rad/s, h = {fmt(h)} m", "")
    rep.step("Torque per wetted face", "T₁ = ∫ τ(γ̇) 2π r² dr, R1→R2", f"quad err {err:.1e}", f"T₁ = {fmt(T1)} N·m")
    rep.step("Total", "T = n_faces · T₁", f"{faces}·{fmt(T1)}", f"T = {fmt(T)} N·m")
    rep.results = {"T": T, "T_face": T1, "P": T * w}
    return Result(T=T, T_face=T1, P=T * w, report=rep)


def cylinder_torque(R, L, gap, omega, mu=None, T=None):
    """Thin-gap concentric cylinders: T = 2π R³ ω L μ / gap. Give mu -> T or T -> mu."""
    R, L, gap, w = si(R), si(L), si(gap), si(omega)
    k = 2 * math.pi * R ** 3 * w * L / gap
    rep = Report(problem="Concentric-cylinder viscometer")
    if mu is not None:
        T = k * si(mu); rep.step("Torque", "T = 2πR³ωLμ/ℓ", "", f"T = {fmt(T)} N·m")
    else:
        mu = si(T) / k; T = si(T); rep.step("Viscosity", "μ = Tℓ/(2πR³ωL)", "", f"μ = {fmt(mu)} Pa·s")
    rep.results = {"T": T, "mu": float(si(mu))}
    return Result(T=T, mu=float(si(mu)), report=rep)


def film_drag(A, V_plate, layers, mu=None):
    """layers: list of (h, V_wall, mu_layer) for each film touching the plate; force = Σ μ A |V−Vw|/h."""
    A, V = si(A), si(V_plate)
    F = 0.0
    rep = Report(problem="Plate dragged through oil films")
    for h, Vw, mul in layers:
        f = si(mul if mul is not None else mu) * A * (V - si(Vw)) / si(h)
        F += f
        rep.step("Film", "F_i = μ A (V − V_w)/h", f"h = {fmt(si(h))}", f"F_i = {fmt(f)} N")
    rep.results = {"F": F}
    return Result(F=F, report=rep)


def slipper_bearing(h_of_x, L, V, mu, P0=0.0, N=2000):
    """2-D slider (slipper-pad) bearing: steady Reynolds equation d/dx(h³ dP/dx) = 6 μ V dh/dx,
    P(0) = P(L) = P0, solved by second-order finite volumes for any gap shape h(x).
    Returns pressure distribution, peak pressure and load per unit width."""
    import numpy as np
    L, V, mu, P0 = si(L), si(V), si(mu), si(P0)
    xs = np.linspace(0, L, N + 1)
    dx = L / N
    h = np.array([si(h_of_x(xx)) for xx in xs])
    hf = 0.5 * (h[:-1] + h[1:])                      # face values
    A = np.zeros((N + 1, N + 1)); b = np.zeros(N + 1)
    A[0, 0] = A[N, N] = 1.0; b[0] = b[N] = P0
    for i in range(1, N):
        kw, ke = hf[i - 1] ** 3, hf[i] ** 3
        A[i, i - 1], A[i, i], A[i, i + 1] = kw, -(kw + ke), ke
        b[i] = 6 * mu * V * (hf[i] - hf[i - 1]) * dx
    P = np.linalg.solve(A, b)
    load = float(np.trapezoid(P - P0, xs))
    rep = Report(problem="Slipper-pad bearing (Reynolds lubrication equation)")
    rep.step("Reynolds equation", "d/dx(h³ dP/dx) = 6μV dh/dx, P(0) = P(L) = P0", f"N = {N} cells",
             f"P_max − P0 = {fmt(float(P.max() - P0))} Pa")
    rep.step("Load per unit width", "W/b = ∫(P − P0) dx", "", f"{fmt(load)} N/m")
    rep.results = {"Pmax": float(P.max()), "load_per_width": load}
    return Result(x=xs, P=P, Pmax=float(P.max()), load=load, report=rep)


def body_torque(r_of_z, L, gap, omega, mu, end_radii=(), n=4000):
    """Viscous torque on an axisymmetric body of any profile r(z), 0 ≤ z ≤ L, rotating at ω inside a casing
    with a uniform film `gap` (linear velocity profile): side dT = (μωr/gap)·r·2πr·ds, plus flat end disks
    of the given radii (πμωR⁴/(2·gap) each). Numerical quadrature along the meridian."""
    import numpy as np
    L, gap, omega, mu = si(L), si(gap), si(omega), si(mu)
    z = np.linspace(0, L, n + 1)
    r = np.array([si(r_of_z(zz)) for zz in z])
    drdz = np.gradient(r, z)
    side = np.trapezoid(2 * np.pi * mu * omega / gap * r ** 3 * np.sqrt(1 + drdz ** 2), z)
    ends = sum(np.pi * mu * omega * si(R) ** 4 / (2 * gap) for R in end_radii)
    T = float(side + ends)
    rep = Report(problem="Viscous torque on a rotating body")
    rep.step("Side surface", "T_side = ∫ 2πμω r³/h · ds", f"h = {fmt(gap)} m", f"T_side = {fmt(float(side))} N·m")
    rep.step("End disks", "T_end = πμωR⁴/(2h)", "", f"T_end = {fmt(float(ends))} N·m")
    rep.step("Power", "W = Tω", "", f"T = {fmt(T)} N·m, W = {fmt(T * omega)} W")
    rep.results = {"T": T, "W": T * omega}
    return Result(T=T, W=T * omega, report=rep)
