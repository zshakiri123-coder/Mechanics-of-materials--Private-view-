"""DAE — Dimensional Analysis Engine (Chapter 7, Module 10).

* Buckingham Pi theorem for any list of variables (dimension exponents in
  M, L, t, T, I, N, J or a unit string); repeating variables chosen by the
  user or automatically; Pi groups returned as exponent dictionaries and as
  printable products; rank of the dimensional matrix j and k = n − j.
* Similarity solver: given model / prototype data and the governing Pi groups,
  solves for any one unknown so all Pi groups match (complete similarity).
"""
from __future__ import annotations
import itertools
import sympy as sp

from ..core.units import parse_unit, si
from ..core.report import Report, Result, fmt

PRIM = ("M", "L", "t", "T", "I", "N", "J")   # mass, length, time, temperature, current, amount, luminous


def dims(x):
    """Dimension vector (7 SI primaries) from a unit string, a tuple, or a dict like {"M":1,"L":2,"t":-2}."""
    if isinstance(x, dict):
        return tuple(sp.Rational(x.get(k, 0)) for k in PRIM)
    if isinstance(x, (tuple, list)):
        return tuple(sp.Rational(v) for v in x) + (0,) * (7 - len(x))
    return tuple(sp.Rational(v) for v in parse_unit(x)[1]) + (0, 0, 0)


def dmul(*terms):
    """Dimensions of a product: dmul(("Pa",1), ("m3",1), ({"N":1},-1)) -> tuple."""
    out = [sp.Rational(0)] * 7
    for x, p in terms:
        for i, v in enumerate(dims(x)):
            out[i] += sp.Rational(p) * v
    return tuple(out)


def dimstr(d):
    return " ".join(f"{k}^{v}" if v != 1 else k for k, v in zip(PRIM, d) if v != 0) or "1"


def is_dimensionless(*terms):
    return all(v == 0 for v in dmul(*terms))


def buckingham_pi(variables: dict, repeating=None, dependent=None):
    """variables: {'dP': 'Pa', 'R': 'm', 'sigma': 'N/m'}; returns Pi groups."""
    names = list(variables)
    D = sp.Matrix([[sp.Rational(dims(variables[n])[i]) for n in names] for i in range(7)])
    # remove all-zero rows
    D = sp.Matrix([list(D.row(i)) for i in range(D.rows) if any(D.row(i))])
    j = D.rank()
    k = len(names) - j
    dependent = dependent or names[0]
    if repeating is None:
        cands = [n for n in names if n != dependent]
        for combo in itertools.combinations(cands, j):
            sub = D[:, [names.index(c) for c in combo]]
            if sub.rank() == j:
                repeating = list(combo)
                break
    rep_idx = [names.index(c) for c in repeating]
    Rm = D[:, rep_idx]
    if Rm.rank() != j:
        raise ValueError("Repeating variables are not dimensionally independent")
    pis = []
    for n in names:
        if n in repeating:
            continue
        b = -D[:, names.index(n)]
        sol = Rm.solve_least_squares(b) if Rm.rows != Rm.cols else Rm.solve(b)
        group = {n: 1}
        for c, e in zip(repeating, sol):
            if e != 0:
                group[c] = sp.nsimplify(e)
        pis.append(group)
    # put dependent group first
    pis.sort(key=lambda g: 0 if dependent in g and g[dependent] == 1 and dependent not in repeating else 1)
    txt = [" · ".join(f"{v}^{e}" if e != 1 else v for v, e in g.items()) for g in pis]
    rep = Report(problem="Buckingham Pi analysis")
    rep.step("Dimensional matrix rank", "j = rank[D]", "", f"n = {len(names)}, j = {j}, k = n − j = {k}")
    rep.step("Repeating variables", "", "", ", ".join(repeating))
    for i, s in enumerate(txt, 1):
        rep.step(f"Π{i}", "", "", s)
    # verification: each group dimensionless
    ok = all(all(sum(sp.Rational(dims(variables[v])[i]) * e for v, e in g.items()) == 0 for i in range(7))
             for g in pis)
    rep.check("all Π groups dimensionless", ok)
    rep.results = {"k": k, "j": j}
    return Result(pis=pis, text=txt, k=k, j=j, repeating=repeating, report=rep)


def pi_value(group, values):
    v = 1.0
    for n, e in group.items():
        v *= si(values[n]) ** float(e)
    return v


def similarity(groups, model, prototype, unknown, where="prototype"):
    """Match every Π group between model and prototype; solve one unknown.

    groups : list of exponent dicts (e.g. from buckingham_pi or user written).
    Dependent quantities: put them in their own group; the unknown must appear
    in exactly one group whose other members are known on both sides.
    """
    target = prototype if where == "prototype" else model
    other = model if where == "prototype" else prototype
    for g in groups:
        if unknown in g and all(n in other for n in g) and all(n in target for n in g if n != unknown):
            pv = pi_value(g, other)
            rest = 1.0
            for n, e in g.items():
                if n != unknown:
                    rest *= si(target[n]) ** float(e)
            val = (pv / rest) ** (1.0 / float(g[unknown]))
            rep = Report(problem="Model–prototype similarity")
            rep.step("Match Π", " = ".join([" · ".join(f"{a}^{b}" for a, b in g.items())] * 1) + " (model = prototype)",
                     f"Π = {fmt(pv)}", f"{unknown} = {fmt(val)}")
            rep.results = {unknown: val}
            return Result({unknown: val, "Pi": pv}, report=rep)
    raise ValueError("No Π group isolates the unknown with known data")
