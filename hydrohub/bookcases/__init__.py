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
    status: str = "TEST"  # TEST | RFI | DERIVATION


def all_cases():
    from . import ch02_03, ch05_06, ch07_08, ch04_09_10_11, ch12, ch13_14
    out = []
    for m in (ch02_03, ch05_06, ch07_08, ch04_09_10_11, ch12, ch13_14):
        out.extend(m.CASES)
    return out
