"""FFE — Flow-Field Engine (Chapters 4, 9, 10: kinematics, differential analysis,
potential flow).  Symbolic (sympy) — exact, not numerical approximations.

Input any velocity field (Cartesian u,v,w or cylindrical u_r,u_θ,u_z, steady or
unsteady), or a stream function ψ, or a velocity potential φ.  Outputs:
material acceleration, vorticity / rotation, strain-rate tensor, volumetric
strain (continuity / incompressibility), stream function, velocity potential,
streamline equation, missing velocity component from continuity, pressure
field from Navier–Stokes / Euler (with integrability check), circulation,
flow rate between streamlines, stagnation points.
"""
from __future__ import annotations
import sympy as sp

from ..core.report import Report, Result

x, y, z, t = sp.symbols("x y z t", real=True)
r, th = sp.symbols("r theta", positive=True)


def _p(e, extra=None):
    loc = {"x": x, "y": y, "z": z, "t": t, "r": r, "theta": th, "pi": sp.pi}
    if extra:
        loc.update(extra)
    if isinstance(e, str):
        from sympy.parsing.sympy_parser import parse_expr, standard_transformations, convert_xor, \
            implicit_multiplication_application
        return parse_expr(e, local_dict=loc,
                          transformations=standard_transformations + (convert_xor, implicit_multiplication_application))
    return sp.sympify(e)


def _syms(*exprs, params=None):
    params = params or {}
    loc = {}
    for e in exprs:
        if isinstance(e, str):
            import re
            for n in re.findall(r"[A-Za-z_]\w*", e):
                if n not in ("x", "y", "z", "t", "r", "theta", "pi", "sin", "cos", "exp", "log", "sqrt",
                             "tan", "atan", "sinh", "cosh", "ln"):
                    loc[n] = sp.Symbol(n, real=True)
    return loc


class Field:
    def __init__(self, u="0", v="0", w="0", coords="cartesian", params=None):
        loc = _syms(u, v, w)
        self.loc = loc
        self.coords = coords
        self.u, self.v, self.w = (sp.simplify(_p(c, loc)) for c in (u, v, w))
        self.params = params or {}

    @classmethod
    def from_stream_function(cls, psi, coords="cartesian"):
        loc = _syms(psi)
        P = _p(psi, loc)
        if coords == "cartesian":
            f = cls(str(sp.diff(P, y)), str(-sp.diff(P, x)))
        else:
            f = cls(str(sp.diff(P, th) / r), str(-sp.diff(P, r)), coords="cylindrical")
        f.loc.update(loc)
        f.psi = P
        return f

    @classmethod
    def from_potential(cls, phi, coords="cartesian"):
        loc = _syms(phi)
        P = _p(phi, loc)
        if coords == "cartesian":
            f = cls(str(sp.diff(P, x)), str(sp.diff(P, y)), str(sp.diff(P, z)))
        else:
            f = cls(str(sp.diff(P, r)), str(sp.diff(P, th) / r), coords="cylindrical")
        f.phi = P
        return f

    # ------------------------------------------------------------- kinematics
    def acceleration(self):
        u, v, w = self.u, self.v, self.w
        if self.coords == "cartesian":
            a = [sp.diff(c, t) + u * sp.diff(c, x) + v * sp.diff(c, y) + w * sp.diff(c, z) for c in (u, v, w)]
        else:
            ur, ut, uz = u, v, w
            D = lambda c: sp.diff(c, t) + ur * sp.diff(c, r) + ut / r * sp.diff(c, th) + uz * sp.diff(c, z)
            a = [D(ur) - ut ** 2 / r, D(ut) + ur * ut / r, D(uz)]
        return [sp.simplify(c) for c in a]

    def divergence(self):
        if self.coords == "cartesian":
            d = sp.diff(self.u, x) + sp.diff(self.v, y) + sp.diff(self.w, z)
        else:
            d = sp.diff(r * self.u, r) / r + sp.diff(self.v, th) / r + sp.diff(self.w, z)
        return sp.simplify(d)

    def vorticity(self):
        u, v, w = self.u, self.v, self.w
        if self.coords == "cartesian":
            return [sp.simplify(sp.diff(w, y) - sp.diff(v, z)), sp.simplify(sp.diff(u, z) - sp.diff(w, x)),
                    sp.simplify(sp.diff(v, x) - sp.diff(u, y))]
        return [sp.simplify(sp.diff(w, th) / r - sp.diff(v, z)), sp.simplify(sp.diff(u, z) - sp.diff(w, r)),
                sp.simplify((sp.diff(r * v, r) - sp.diff(u, th)) / r)]

    def strain_rate(self):
        X = [x, y, z]; U = [self.u, self.v, self.w]
        if self.coords != "cartesian":
            ur, ut, uz = U
            e = {
                "rr": sp.diff(ur, r), "tt": sp.diff(ut, th) / r + ur / r, "zz": sp.diff(uz, z),
                "rt": (r * sp.diff(ut / r, r) + sp.diff(ur, th) / r) / 2,
                "rz": (sp.diff(ur, z) + sp.diff(uz, r)) / 2,
                "tz": (sp.diff(ut, z) + sp.diff(uz, th) / r) / 2,
            }
            return sp.Matrix([[e["rr"], e["rt"], e["rz"]], [e["rt"], e["tt"], e["tz"]],
                              [e["rz"], e["tz"], e["zz"]]]).applyfunc(sp.simplify)
        return sp.Matrix(3, 3, lambda i, j: sp.simplify((sp.diff(U[i], X[j]) + sp.diff(U[j], X[i])) / 2))

    def is_incompressible(self):
        return sp.simplify(self.divergence()) == 0

    def is_irrotational(self):
        return all(sp.simplify(c) == 0 for c in self.vorticity())

    def stream_function(self):
        """2-D ψ with u = ∂ψ/∂y, v = −∂ψ/∂x (requires incompressible)."""
        if not self.is_incompressible():
            raise ValueError("Field is not incompressible: no stream function")
        if self.coords == "cartesian":
            P = sp.integrate(self.u, y)
            g = sp.integrate(sp.simplify(-self.v - sp.diff(P, x)), x)
        else:
            P = sp.integrate(r * self.u, th)
            g = sp.integrate(sp.simplify(-self.v - sp.diff(P, r)), r)
        return sp.simplify(P + g)

    def potential(self):
        if not self.is_irrotational():
            raise ValueError("Field is rotational: no velocity potential")
        if self.coords == "cartesian":
            P = sp.integrate(self.u, x)
            P += sp.integrate(sp.simplify(self.v - sp.diff(P, y)), y)
            P += sp.integrate(sp.simplify(self.w - sp.diff(P, z)), z)
        else:
            P = sp.integrate(self.u, r)
            P += sp.integrate(sp.simplify(r * self.v - sp.diff(P, th)), th)
        return sp.simplify(P)

    def streamline(self, through=None):
        """Steady 2-D streamline: dy/dx = v/u -> y(x) or implicit ψ = C."""
        try:
            psi = self.stream_function()
            if through is not None:
                C = psi.subs({x: through[0], y: through[1]})
                return sp.Eq(psi, C)
            return sp.Eq(psi, sp.Symbol("C"))
        except ValueError:
            Y = sp.Function("Y")
            ode = sp.Eq(Y(x).diff(x), (self.v / self.u).subs(y, Y(x)))
            return sp.dsolve(ode)

    def missing_component(self, which="v"):
        """Return the most general missing component making the field incompressible."""
        f = sp.Function("f")
        if which == "v":
            return sp.simplify(-sp.integrate(sp.diff(self.u, x) + sp.diff(self.w, z), y))
        if which == "w":
            return sp.simplify(-sp.integrate(sp.diff(self.u, x) + sp.diff(self.v, y), z))
        return sp.simplify(-sp.integrate(sp.diff(self.v, y) + sp.diff(self.w, z), x))

    def pressure_field(self, rho="rho", mu="mu", g_vec=(0, 0, 0)):
        """Integrate ∇P = −ρ a + μ∇²V + ρ g (Cartesian, 2-D or 3-D).
        Returns P(x,y,z) + C, or raises if the field is not a valid NS solution."""
        rho = sp.Symbol(rho, positive=True) if isinstance(rho, str) else rho
        mu = sp.Symbol(mu, positive=True) if isinstance(mu, str) else mu
        a = self.acceleration()
        lap = lambda c: sp.diff(c, x, 2) + sp.diff(c, y, 2) + sp.diff(c, z, 2)
        U = [self.u, self.v, self.w]
        grad = [sp.simplify(-rho * a[i] + mu * lap(U[i]) + rho * sp.sympify(g_vec[i])) for i in range(3)]
        # integrability: mixed partials equal
        X = [x, y, z]
        for i in range(3):
            for j in range(i + 1, 3):
                if sp.simplify(sp.diff(grad[i], X[j]) - sp.diff(grad[j], X[i])) != 0:
                    raise ValueError("∇P not integrable: velocity field is not a Navier–Stokes solution")
        P = sp.integrate(grad[0], x)
        P += sp.integrate(sp.simplify(grad[1] - sp.diff(P, y)), y)
        P += sp.integrate(sp.simplify(grad[2] - sp.diff(P, z)), z)
        return sp.simplify(P)

    def stagnation_points(self):
        sols = sp.solve([self.u, self.v], [x, y], dict=True)
        return sols

    def circulation_rect(self, x0, x1, y0, y1):
        """Γ around a rectangle (counter-clockwise) = ∬ ζ dA."""
        G = (sp.integrate(self.u.subs(y, y0), (x, x0, x1)) + sp.integrate(self.v.subs(x, x1), (y, y0, y1))
             - sp.integrate(self.u.subs(y, y1), (x, x0, x1)) - sp.integrate(self.v.subs(x, x0), (y, y0, y1)))
        return sp.simplify(G)

    def report(self):
        rep = Report(problem="Flow-field analysis (symbolic)")
        rep.step("Velocity field", "V⃗ = (u, v, w)", "", f"({self.u}, {self.v}, {self.w})")
        rep.step("Material acceleration", "a⃗ = ∂V⃗/∂t + (V⃗·∇)V⃗", "", str(self.acceleration()))
        rep.step("Volumetric strain rate", "∇·V⃗", "", str(self.divergence()))
        rep.step("Vorticity", "ζ⃗ = ∇×V⃗", "", str(self.vorticity()))
        rep.results = {"incompressible": bool(self.is_incompressible()),
                       "irrotational": bool(self.is_irrotational())}
        return rep

    def at(self, expr, **pt):
        sub = {x: pt.get("x", 0), y: pt.get("y", 0), z: pt.get("z", 0), t: pt.get("t", 0)}
        sub.update({self.loc[k]: v for k, v in pt.items() if k in self.loc})
        if "r" in pt:
            sub[r] = pt["r"]
        if "theta" in pt:
            sub[th] = pt["theta"]
        if isinstance(expr, (list, tuple)):
            return [float(sp.N(e.subs(sub))) for e in expr]
        return float(sp.N(expr.subs(sub)))


# ------------------------------------------------- potential-flow superposition (Ch.10)
def superpose(*elements):
    """Elements: ('uniform', V, alpha) ('source', m, x0, y0) ('vortex', Gamma, x0, y0)
    ('doublet', K, x0, y0).  m = volume flow per unit depth (V̇/L).
    Returns complex potential F(Z) and helpers."""
    Z = sp.Symbol("Z")
    F = 0
    for e in elements:
        k = e[0]
        if k == "uniform":
            V, a = e[1], e[2] if len(e) > 2 else 0
            F += V * sp.exp(-sp.I * a) * Z
        elif k == "source":
            m, x0, y0 = e[1], e[2], e[3]
            F += m / (2 * sp.pi) * sp.log(Z - (x0 + sp.I * y0))
        elif k == "vortex":
            G, x0, y0 = e[1], e[2], e[3]
            F += -sp.I * G / (2 * sp.pi) * sp.log(Z - (x0 + sp.I * y0))
        elif k == "doublet":
            K, x0, y0 = e[1], e[2], e[3]
            F += K / (2 * sp.pi) / (Z - (x0 + sp.I * y0))
    W = sp.diff(F, Z)

    def velocity(xp, yp):
        wv = complex(sp.N(W.subs(Z, xp + 1j * yp)))
        return wv.real, -wv.imag

    def psi(xp, yp):
        return float(sp.im(sp.N(F.subs(Z, xp + 1j * yp))))
    return {"F": F, "W": W, "velocity": velocity, "psi": psi}
