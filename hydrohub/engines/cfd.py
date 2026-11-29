"""CFDE — Introductory CFD engine (Chapter 15, Module 10).

Real discretised solvers (not schematic pictures):
1. `channel_fv`  : finite-volume solution of fully developed laminar flow
   (plane Poiseuille / Couette–Poiseuille) with grid-convergence study and
   observed order of accuracy vs. the exact solution.
2. `lid_cavity`  : 2-D incompressible lid-driven cavity, stream-function /
   vorticity formulation, second-order central differences, SOR Poisson
   solver, compared with Ghia, Ghia & Shin (1982) Re = 100 centre-line data.
3. `gci`         : Roache grid-convergence index from three grid solutions.

Status is reported honestly: these are verified benchmark solvers, not a
general-purpose industrial CFD code.
"""
from __future__ import annotations
import math
import numpy as np

from ..core.report import Report, Result, fmt

# Ghia et al. (1982), Re=100: u along vertical centre-line (y, u)
GHIA_RE100_U = [(1.0, 1.0), (0.9766, 0.84123), (0.9688, 0.78871), (0.9609, 0.73722), (0.9531, 0.68717),
                (0.8516, 0.23151), (0.7344, 0.00332), (0.6172, -0.13641), (0.5, -0.20581),
                (0.4531, -0.21090), (0.2813, -0.15662), (0.1719, -0.10150), (0.1016, -0.06434),
                (0.0703, -0.04775), (0.0625, -0.04192), (0.0547, -0.03717), (0.0, 0.0)]


def channel_fv(N, h=1.0, dpdx=-1.0, mu=1.0, U_top=0.0):
    """Cell-centred FV for μ d²u/dy² = dP/dx on 0<y<h; u(0)=0, u(h)=U_top."""
    dy = h / N
    yc = (np.arange(N) + 0.5) * dy
    A = np.zeros((N, N)); b = np.full(N, dpdx * dy * dy / mu)
    for i in range(N):
        A[i, i] = -2.0
        if i > 0:
            A[i, i - 1] = 1.0
        else:
            A[i, i] -= 1.0          # wall at y=0 (ghost u=-u0)
        if i < N - 1:
            A[i, i + 1] = 1.0
        else:
            A[i, i] -= 1.0
            b[i] -= 2 * U_top
    u = np.linalg.solve(A, b)
    exact = -dpdx / (2 * mu) * yc * (h - yc) + U_top * yc / h
    err = float(np.sqrt(np.mean((u - exact) ** 2)))
    Q = float(np.sum(u) * dy)
    return {"y": yc, "u": u, "exact": exact, "err": err, "Q": Q}


def grid_study(levels=(10, 20, 40, 80), **kw):
    errs = [channel_fv(N, **kw)["err"] for N in levels]
    orders = [math.log(errs[i] / errs[i + 1]) / math.log(levels[i + 1] / levels[i]) for i in range(len(errs) - 1)]
    rep = Report(problem="Grid-convergence study (FV channel flow)")
    for N, e in zip(levels, errs):
        rep.step(f"N = {N}", "RMS error vs exact", "", fmt(e))
    rep.step("Observed order", "p = ln(e_i/e_{i+1}) / ln r", "", ", ".join(fmt(p) for p in orders))
    rep.check("second-order convergence (p ≈ 2)", abs(orders[-1] - 2) < 0.15, fmt(orders[-1]))
    rep.results = {"order": orders[-1]}
    return Result(errors=errs, orders=orders, report=rep)


def gci(f1, f2, f3, r=2.0, Fs=1.25):
    """f1 finest. Returns observed order p, extrapolated value and GCI_fine."""
    p = math.log(abs((f3 - f2) / (f2 - f1))) / math.log(r)
    fext = f1 + (f1 - f2) / (r ** p - 1)
    e21 = abs((f1 - f2) / f1)
    G = Fs * e21 / (r ** p - 1)
    return {"p": p, "f_extrap": fext, "GCI_fine": G}


def lid_cavity(N=41, Re=100.0, tol=1e-6, maxit=200000, omega_sor=1.7):
    """Steady lid-driven cavity by pseudo-time marching of the vorticity equation."""
    h = 1.0 / (N - 1)
    psi = np.zeros((N, N)); w = np.zeros((N, N))   # [j (y), i (x)]
    nu = 1.0 / Re
    dt = min(0.25 * h * h / nu, h) * 0.8
    for it in range(maxit):
        w_old = w.copy()
        # boundary vorticity (Thom)
        w[-1, :] = -2 * psi[-2, :] / h ** 2 - 2 * 1.0 / h
        w[0, :] = -2 * psi[1, :] / h ** 2
        w[:, 0] = -2 * psi[:, 1] / h ** 2
        w[:, -1] = -2 * psi[:, -2] / h ** 2
        u = (psi[2:, 1:-1] - psi[:-2, 1:-1]) / (2 * h)
        v = -(psi[1:-1, 2:] - psi[1:-1, :-2]) / (2 * h)
        wx = (w[1:-1, 2:] - w[1:-1, :-2]) / (2 * h); wy = (w[2:, 1:-1] - w[:-2, 1:-1]) / (2 * h)
        lap = (w[1:-1, 2:] + w[1:-1, :-2] + w[2:, 1:-1] + w[:-2, 1:-1] - 4 * w[1:-1, 1:-1]) / h ** 2
        w[1:-1, 1:-1] += dt * (-u * wx - v * wy + nu * lap)
        # Poisson ∇²ψ = −ω (a few SOR sweeps, vectorised red-black)
        for _ in range(3):
            for parity in (0, 1):
                jj, ii = np.meshgrid(np.arange(1, N - 1), np.arange(1, N - 1), indexing="ij")
                mask = ((ii + jj) % 2) == parity
                new = 0.25 * (psi[1:-1, 2:] + psi[1:-1, :-2] + psi[2:, 1:-1] + psi[:-2, 1:-1] + h * h * w[1:-1, 1:-1])
                core = psi[1:-1, 1:-1]
                core[mask] = (1 - omega_sor) * core[mask] + omega_sor * new[mask]
        if it % 50 == 0 and it > 0:
            if np.max(np.abs(w - w_old)) / dt < tol:
                break
    ys = np.linspace(0, 1, N)
    uc = np.zeros(N)
    mid = N // 2
    uc[1:-1] = (psi[2:, mid] - psi[:-2, mid]) / (2 * h); uc[-1] = 1.0
    err = max(abs(np.interp(yg, ys, uc) - ug) for yg, ug in GHIA_RE100_U)
    rep = Report(problem=f"Lid-driven cavity Re={Re}, {N}×{N}")
    rep.step("Solver", "ψ–ω, central differences, explicit pseudo-time + SOR", f"iterations {it}", "")
    rep.step("ψ_min", "", "", fmt(float(psi.min())))
    rep.step("u(0.5,0.5)", "Ghia: −0.20581", "", fmt(float(np.interp(0.5, ys, uc))))
    if Re == 100:
        rep.check("max |u − u_Ghia| on centre-line < 0.03", err < 0.03, fmt(err))
    rep.results = {"psi_min": float(psi.min()), "u_center": float(np.interp(0.5, ys, uc)), "max_err_ghia": err}
    return Result(psi=psi, omega=w, y=ys, u_centerline=uc, psi_min=float(psi.min()),
                  max_err_ghia=err, iterations=it, report=rep)
