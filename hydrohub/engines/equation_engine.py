"""UEE — Universal Equation Engine (one engine for many chapters).

An EES-like declarative solver.  The user (or a template) supplies a set of
equations as plain text plus any set of known values (with units).  The
engine finds every remaining unknown:

1. Structural analysis: equations with exactly one unknown are solved first
   (explicit symbolic inversion when sympy can do it, else robust numeric
   root bracketing).
2. Coupled blocks are solved by *tearing*: one (or two) tear variables are
   chosen such that the rest of the block becomes sequentially solvable; the
   remaining residual equation(s) are then driven to zero (1-D: bracketing +
   Brent; 2-D: Newton/least-squares multi-start).
3. Equations that end up with no unknowns are reported as consistency checks
   (over-determined systems are verified, not silently ignored).

Every solved equation produces a report step:  general formula -> numerical
substitution -> result, so the Detailed Book / Quick modes come for free.

Because the user can type *any* equations, the engine is not limited to the
templates shipped in `hydrohub.engines.relations`; templates only save typing.
"""
from __future__ import annotations
import itertools
import math
import warnings
from functools import lru_cache

import numpy as np
import sympy as sp
from scipy import optimize

from ..core.units import si
from ..core.report import Report, Result, fmt

warnings.filterwarnings("ignore", category=RuntimeWarning)


# ---------------------------------------------------------------------------
# Custom numeric functions usable inside equations
# ---------------------------------------------------------------------------
def _fD(Re, rr):
    """Darcy friction factor: laminar 64/Re (Re<2300) else Colebrook (iterated)."""
    Re = float(Re); rr = float(rr)
    if Re <= 0:
        return float("nan")
    if Re < 2300.0:
        return 64.0 / Re
    f = 0.25 / math.log10(rr / 3.7 + 5.74 / Re ** 0.9) ** 2  # Swamee-Jain start
    for _ in range(50):
        fn = (-2.0 * math.log10(rr / 3.7 + 2.51 / (Re * math.sqrt(f)))) ** -2
        if abs(fn - f) < 1e-13:
            break
        f = fn
    return fn


def _fturb(Re, rr):
    """Colebrook only (turbulent assumed even at low Re)."""
    Re = float(Re)
    f = 0.02
    for _ in range(60):
        f = (-2.0 * math.log10(rr / 3.7 + 2.51 / (Re * math.sqrt(f)))) ** -2
    return f


def _haaland(Re, rr):
    return (-1.8 * math.log10((rr / 3.7) ** 1.11 + 6.9 / Re)) ** -2


fD = sp.Function("fD")
fturb = sp.Function("fturb")
fHaaland = sp.Function("fHaaland")
CUSTOM_NUMERIC = {"fD": _fD, "fturb": _fturb, "fHaaland": _haaland}
LOCALS = {
    "fD": fD, "fturb": fturb, "fHaaland": fHaaland,
    "log10": lambda x: sp.log(x, 10), "ln": sp.log, "log": sp.log, "cot": sp.cot, "sec": sp.sec, "atan2": sp.atan2, "pi": sp.pi, "e": sp.E,
    "sqrt": sp.sqrt, "exp": sp.exp, "sin": sp.sin, "cos": sp.cos, "tan": sp.tan,
    "asin": sp.asin, "acos": sp.acos, "atan": sp.atan, "sinh": sp.sinh, "cosh": sp.cosh,
    "tanh": sp.tanh, "asinh": sp.asinh, "Abs": sp.Abs, "abs": sp.Abs,
}
_RESERVED = {"E", "I", "S", "N", "O", "Q", "beta", "gamma", "lambda", "zeta"}


def _symbols_for(text: str):
    """Create plain real symbols for every identifier (avoids sympy specials)."""
    import re
    names = set(re.findall(r"[A-Za-z_][A-Za-z_0-9]*", text))
    loc = dict(LOCALS)
    for n in names:
        if n in LOCALS:
            continue
        loc[n] = sp.Symbol(n, real=True)
    return loc


def parse_equation(text: str):
    """'a + b = c' -> sympy expression a + b - c (== 0)."""
    if "=" not in text:
        raise ValueError(f"Equation needs '=': {text}")
    lhs, rhs = text.split("=", 1)
    loc = _symbols_for(text)
    from sympy.parsing.sympy_parser import parse_expr, standard_transformations, \
        implicit_multiplication_application, convert_xor
    tr = standard_transformations + (convert_xor,)
    L = parse_expr(lhs, local_dict=loc, transformations=tr)
    R = parse_expr(rhs, local_dict=loc, transformations=tr)
    return sp.sympify(L - R)


def _lambdify(expr, syms):
    return sp.lambdify(syms, expr, modules=[CUSTOM_NUMERIC, "math"])


@lru_cache(maxsize=4096)
def _explicit(expr, var):
    """Try to obtain explicit solutions var = g(...).  Returns tuple or None."""
    if expr.has(fD, fturb, fHaaland):
        # custom functions: only explicit if var appears outside them linearly
        pass
    try:
        sols = sp.solve(expr, var, dict=False, rational=False, check=False)
    except Exception:
        return None
    if not sols:
        return None
    good = []
    for s in sols:
        if s.has(sp.LambertW, sp.RootOf, sp.Piecewise, sp.I) or s.has(sp.Integral):
            return None
        good.append(s)
    return tuple(good) if good else None


class _Eq:
    def __init__(self, text_or_expr, label=None):
        if isinstance(text_or_expr, str):
            self.text = text_or_expr.strip()
            self.expr = parse_equation(self.text)
        else:
            self.expr = sp.sympify(text_or_expr)
            self.text = f"{self.expr} = 0"
        self.label = label or self.text
        self.syms = frozenset(s for s in self.expr.free_symbols)
        self.names = frozenset(s.name for s in self.syms)
        self._f = {}

    def residual_fn(self):
        if "r" not in self._f:
            syms = sorted(self.syms, key=lambda s: s.name)
            self._f["r"] = (syms, _lambdify(self.expr, syms))
        return self._f["r"]

    def residual(self, vals: dict):
        syms, f = self.residual_fn()
        return f(*[vals[s.name] for s in syms])


def _safe(f, x):
    try:
        y = f(x)
        if isinstance(y, complex):
            if abs(y.imag) > 1e-9 * max(1.0, abs(y.real)):
                return float("nan")
            y = y.real
        y = float(y)
        return y if math.isfinite(y) else float("nan")
    except (ValueError, ZeroDivisionError, OverflowError, TypeError):
        return float("nan")


def find_roots(f, lo=None, hi=None, guess=None, n=500, allow_negative=True):
    """All real roots of scalar f found by grid bracketing + Brent."""
    grids = []
    if lo is not None and hi is not None:
        if lo > 0 and hi / lo > 50:
            grids.append(np.logspace(math.log10(lo), math.log10(hi), n))
        else:
            grids.append(np.linspace(lo, hi, n))
    else:
        pos = np.logspace(-9, 9, n)
        grids.append(pos)
        if allow_negative:
            grids.append(-pos[::-1])
        grids.append(np.linspace(-1, 1, 101))
    roots = []
    for xs in grids:
        ys = np.array([_safe(f, x) for x in xs])
        for i in range(len(xs) - 1):
            a, b, fa, fb = xs[i], xs[i + 1], ys[i], ys[i + 1]
            if not (math.isfinite(fa) and math.isfinite(fb)):
                continue
            if fa == 0.0:
                roots.append(a)
                continue
            if fa * fb < 0:
                try:
                    r = optimize.brentq(lambda x: _safe(f, x), a, b, xtol=1e-14, rtol=1e-13, maxiter=200)
                except Exception:
                    continue
                # reject poles: residual must be small compared with neighbours
                fr = abs(_safe(f, r))
                if fr <= 1e-6 * max(1.0, abs(fa), abs(fb)):
                    roots.append(r)
    # deduplicate
    out = []
    for r in sorted(roots):
        if not out or abs(r - out[-1]) > 1e-9 * max(1.0, abs(r)):
            out.append(r)
    return out


def _choose(roots, guess=None, pick=None, positive_first=True):
    if not roots:
        return None
    if pick == "min":
        return min(roots)
    if pick == "max":
        return max(roots)
    if guess is not None:
        return min(roots, key=lambda r: abs(r - guess))
    if positive_first:
        pos = [r for r in roots if r > 0]
        if pos:
            return min(pos) if pick == "minpos" else (pos[0] if len(pos) == 1 else pos[0])
    return roots[0]


class EquationSystem:
    """A solvable set of equations with known values, guesses and bounds."""

    def __init__(self, equations, known=None, guesses=None, bounds=None, pick=None,
                 title="", units=None, descriptions=None):
        self.eqs = [e if isinstance(e, _Eq) else _Eq(e) for e in equations]
        self.known_in = dict(known or {})
        self.guesses = dict(guesses or {})
        self.bounds = dict(bounds or {})
        self.pick = dict(pick or {})
        self.title = title
        self.units = units or {}
        self.desc = descriptions or {}

    # ------------------------------------------------------------------
    def solve(self, max_block=6) -> Result:
        rep = Report(problem=self.title)
        vals = {k: si(v) for k, v in self.known_in.items()}
        rep.given = {k: self.known_in[k] for k in self.known_in}
        all_names = set().union(*[e.names for e in self.eqs]) if self.eqs else set()
        unknown_names = sorted(all_names - set(vals))
        rep.find = unknown_names
        pending = list(range(len(self.eqs)))
        progress = True
        while pending and progress:
            progress = False
            # (a) single-unknown equations
            for i in list(pending):
                e = self.eqs[i]
                unk = [n for n in e.names if n not in vals]
                if len(unk) == 0:
                    pending.remove(i)
                    self._consistency(e, vals, rep)
                    progress = True
                elif len(unk) == 1:
                    x = self._solve_single(e, unk[0], vals, rep)
                    if x is None:
                        continue
                    vals[unk[0]] = x
                    pending.remove(i)
                    progress = True
            if progress:
                continue
            # (b) coupled blocks
            blk = self._find_block(pending, vals, max_block)
            if blk is None:
                break
            ids, names = blk
            sol = self._solve_block(ids, names, vals, rep)
            if sol is None:
                rep.warnings.append(f"Block {names} could not be solved.")
                break
            vals.update(sol)
            for i in ids:
                pending.remove(i)
            progress = True
        missing = sorted(all_names - set(vals))
        if missing:
            rep.warnings.append("Under-determined or unsolved variables: " + ", ".join(missing))
        res = Result({k: v for k, v in vals.items()}, report=rep)
        rep.results = {k: vals[k] for k in unknown_names if k in vals}
        res["_unsolved"] = missing
        return res

    # ------------------------------------------------------------------
    def _consistency(self, e, vals, rep):
        r = e.residual(vals)
        scale = 1e-12
        for t in sp.Add.make_args(e.expr):
            fs = sorted(t.free_symbols, key=lambda s: s.name)
            v = _safe(lambda _: _lambdify(t, fs)(*[vals[s.name] for s in fs]), 0)
            if math.isfinite(v):
                scale = max(scale, abs(v))
        ok = abs(r) <= 1e-6 * scale
        rep.check(f"consistency: {e.text}", ok, f"residual={fmt(r)}")

    def _subst_text(self, e, vals, skip=None, explicit=None):
        import re

        def rep_(txt):
            def r(m):
                n = m.group(0)
                if n in vals and n != skip and n not in LOCALS:
                    return f"({fmt(vals[n])})"
                return n
            return re.sub(r"[A-Za-z_][A-Za-z_0-9]*", r, txt)
        if explicit is not None:
            return f"{skip} = " + rep_(str(explicit))
        return rep_(e.text)

    def _solve_single(self, e, name, vals, rep, record=True, warm=None):
        sym = next(s for s in e.syms if s.name == name)
        cand = []
        used = None
        ex = _explicit(e.expr, sym) if not e.expr.has(fD, fturb, fHaaland) or not \
            any(a.has(sym) for a in e.expr.atoms(fD, fturb, fHaaland)) else None
        if ex:
            for s in ex:
                fs = [x for x in s.free_symbols]
                try:
                    f = _lambdify(s, fs)
                    v = f(*[vals[x.name] for x in fs])
                    if isinstance(v, complex):
                        if abs(v.imag) > 1e-9 * max(1, abs(v.real)):
                            continue
                        v = v.real
                    v = float(v)
                    if math.isfinite(v):
                        cand.append(v)
                        used = used if used is not None else s
                except Exception:
                    continue
        if not cand:
            syms, f = e.residual_fn()
            idx = [s.name for s in syms].index(name)
            args = [vals.get(s.name, 0.0) for s in syms]

            def g(x):
                a = list(args); a[idx] = x
                return f(*a)
            lo, hi = self.bounds.get(name, (None, None))
            guess = warm if warm is not None else self.guesses.get(name)
            if warm is not None and lo is None:
                try:
                    r = optimize.newton(lambda x: _safe(g, x), warm, tol=1e-12, maxiter=60)
                    if math.isfinite(r) and abs(_safe(g, r)) < 1e-8 * max(1, abs(_safe(g, warm))):
                        cand = [float(r)]
                except Exception:
                    pass
            if not cand:
                cand = find_roots(g, lo, hi, guess)
        lo, hi = self.bounds.get(name, (None, None))
        if lo is not None:
            cand = [c for c in cand if lo <= c <= hi]
        x = _choose(cand, self.guesses.get(name) if warm is None else warm, self.pick.get(name))
        if x is None:
            return None
        if record:
            others = [c for c in cand if abs(c - x) > 1e-9 * max(1, abs(x))]
            rep.step(f"Solve for {name}", e.text, self._subst_text(e, vals, skip=name, explicit=used),
                     f"{name} = {fmt(x)}" + (f" {self.units[name]}" if name in self.units else ""),
                     note=("other roots: " + ", ".join(fmt(c) for c in others)) if others else "")
        return x

    def _find_block(self, pending, vals, max_block):
        unk_of = {i: frozenset(n for n in self.eqs[i].names if n not in vals) for i in pending}
        for k in range(2, min(max_block, len(pending)) + 1):
            for combo in itertools.combinations(pending, k):
                u = frozenset().union(*[unk_of[i] for i in combo])
                if len(u) == k:
                    return list(combo), sorted(u)
        return None

    def _sequential(self, ids, tear_vals, vals, warm):
        """Given tear values, solve remaining block equations one by one.
        Returns (local values, residual equation ids) or None."""
        loc = dict(vals); loc.update(tear_vals)
        rem = list(ids)
        changed = True
        while changed:
            changed = False
            for i in list(rem):
                e = self.eqs[i]
                unk = [n for n in e.names if n not in loc]
                if len(unk) == 1:
                    x = self._solve_single(e, unk[0], loc, None, record=False, warm=warm.get(unk[0]))
                    if x is None:
                        return None
                    loc[unk[0]] = x
                    rem.remove(i)
                    changed = True
        if any(n not in loc for i in rem for n in self.eqs[i].names):
            return None
        return loc, rem

    def _solve_block(self, ids, names, vals, rep):
        warm = {}
        # try 1 tear variable
        for t in names:
            trial = self._sequential(ids, {t: 1.0}, vals, {})
            if trial is None or len(trial[1]) != 1:
                continue
            res_id = trial[1][0]

            def F(x, t=t, res_id=res_id):
                tr = self._sequential(ids, {t: x}, vals, warm)
                if tr is None:
                    return float("nan")
                loc, _ = tr
                for k in names:
                    warm[k] = loc[k]
                return self.eqs[res_id].residual(loc)
            lo, hi = self.bounds.get(t, (None, None))
            if lo is None:
                lo, hi = (1e-8, 1e8)
                pos_only = True
            else:
                pos_only = False
            roots = find_roots(lambda x: _safe(F, x), lo, hi, n=300)
            if not roots and lo == 1e-8 and pos_only:
                roots = find_roots(lambda x: _safe(F, x), -1e8, -1e-8, n=300)
            x = _choose(roots, self.guesses.get(t), self.pick.get(t))
            if x is None:
                continue
            warm.clear()
            loc, _ = self._sequential(ids, {t: x}, vals, {})
            rep.step(f"Coupled block {names} (tear: {t})",
                     " ; ".join(self.eqs[i].text for i in ids), "iterative (Brent on tear variable)",
                     ", ".join(f"{n} = {fmt(loc[n])}" for n in names),
                     note=("other roots of tear variable: " + ", ".join(fmt(r) for r in roots if r != x))
                     if len(roots) > 1 else "")
            return {n: loc[n] for n in names}
        # general Newton multi-start
        eqs = [self.eqs[i] for i in ids]

        def G(xv):
            loc = dict(vals); loc.update(dict(zip(names, xv)))
            return [_safe(lambda _: e.residual(loc), 0) for e in eqs]
        starts = [[self.guesses.get(n, 1.0) for n in names]]
        rng = np.random.default_rng(0)
        for _ in range(40):
            starts.append(list(10 ** rng.uniform(-3, 3, len(names))))
        for x0 in starts:
            try:
                sol, info, ier, _ = optimize.fsolve(G, x0, full_output=True, xtol=1e-12)
            except Exception:
                continue
            if ier == 1 and max(abs(r) for r in G(sol)) < 1e-6:
                d = dict(zip(names, map(float, sol)))
                rep.step(f"Coupled block {names} (Newton)", " ; ".join(e.text for e in eqs),
                         "simultaneous solution", ", ".join(f"{n} = {fmt(v)}" for n, v in d.items()))
                return d
        return None


def solve(equations, known=None, **kw) -> Result:
    """Convenience wrapper: solve(['V = Q/A', ...], {'Q': '0.2 ft3/s', ...})."""
    return EquationSystem(equations, known, **kw).solve()
