"""Textbook verification corpus.

Every case reproduces a worked EXAMPLE (solved in the book) or an end-of-chapter
PROBLEM whose answer is printed in the book (Çengel & Cimbala, Fluid Mechanics:
Fundamentals and Applications — edition text supplied by the user).  Inputs are
typed exactly as stated in the book; expected values are the book's printed
answers; tolerances reflect the book's 3-significant-figure rounding and chart
readings.  Cases whose data live only in figures/tables that are not legible in
the supplied PDF are catalogued with status RFI and are NOT counted as passed.
"""
from dataclasses import dataclass, field
from typing import Callable, Optional


@dataclass
class Case:
    id: str
    chapter: int
    kind: str            # 'example' | 'problem'
    family: str          # problem family
    engine: str          # engine id
    run: Optional[Callable] = None
    expect: dict = field(default_factory=dict)   # name -> book value
    tol: float = 0.02    # relative tolerance
    note: str = ""
    status: str = "TEST"  # TEST | RFI | CONCEPTUAL | DESIGN | ARTEFACT
    ref: Optional[Callable] = None   # independent hand calculation (no engine), used when no book answer


def all_cases():
    import importlib, pkgutil, os
    out, pos = [], {}
    pkg = os.path.dirname(__file__)
    for info in sorted(pkgutil.iter_modules([pkg]), key=lambda i: i.name):
        if not info.name.startswith(("ch", "pr", "fx")):
            continue
        m = importlib.import_module(f"{__name__}.{info.name}")
        for c in getattr(m, "CASES", []):
            if c.id not in pos:
                pos[c.id] = len(out); out.append(c)
            elif (out[pos[c.id]].status != "TEST" and c.status == "TEST") or (out[pos[c.id]].status == "RFI" and c.status != "RFI"):
                out[pos[c.id]] = c          # a solved case (figure data read) supersedes an earlier RFI entry
    return out


def P(pid, family, engine, run=None, expect=None, ref=None, tol=0.02, note="", status="TEST", kind="problem"):
    """Compact constructor for end-of-chapter problems: P("3-45", ...)."""
    if pid.startswith("Ex "):
        return Case(pid, int(pid[3:].split("-")[0]), "example", family, engine, run, expect or {}, tol, note, status, ref)
    ch = int(pid.split("-")[0])
    return Case(f"Prob {pid}", ch, kind, family, engine, run, expect or {}, tol, note, status, ref)


def RFI(pid, family, reason, engine="—"):
    return P(pid, family, engine, status="RFI", note=reason)


def CON(pid, family, reason, kind="problem"):
    """Qualitative item (explain / sketch / discuss / open plot) — no numeric outcome to verify."""
    return P(pid, family, "—", status="CONCEPTUAL", note=reason, kind=kind)


def ART(pid, family, reason):
    """Inventory entry that is not a question (chapter text, a caption or a table number captured as a problem id)."""
    return P(pid, family, "—", status="ARTEFACT", note=reason)


def DES(pid, family, reason, kind="problem"):
    """Open-ended design / software exercise (no unique numeric answer in the book)."""
    return P(pid, family, "—", status="DESIGN", note=reason, kind=kind)
