"""Step-by-step solution report shared by Detailed Book / Quick / Graphic modes."""
from __future__ import annotations
from dataclasses import dataclass, field
import math


def fmt(x, sig=4):
    if x is None:
        return "—"
    if isinstance(x, str):
        return x
    if isinstance(x, complex):
        return str(x)
    if x == 0 or not math.isfinite(x):
        return f"{x}"
    a = abs(x)
    if 1e-3 <= a < 1e6:
        d = max(0, sig - 1 - int(math.floor(math.log10(a))))
        return f"{x:.{d}f}"
    return f"{x:.{sig - 1}e}"


@dataclass
class Step:
    title: str
    formula: str = ""
    substitution: str = ""
    result: str = ""
    note: str = ""


@dataclass
class Report:
    problem: str = ""
    given: dict = field(default_factory=dict)
    find: list = field(default_factory=list)
    assumptions: list = field(default_factory=list)
    steps: list = field(default_factory=list)
    results: dict = field(default_factory=dict)
    checks: list = field(default_factory=list)   # (name, passed:bool, detail)
    warnings: list = field(default_factory=list)
    drawing: dict = field(default_factory=dict)  # engine-specific drawing payload

    def step(self, title, formula="", substitution="", result="", note=""):
        self.steps.append(Step(title, formula, substitution, result, note))
        return self

    def check(self, name, passed, detail=""):
        self.checks.append((name, bool(passed), detail))
        return self

    # ---- renderers -------------------------------------------------------
    def quick(self) -> str:
        lines = [f"{k} = {fmt(v)}" for k, v in self.results.items() if isinstance(v, (int, float))]
        return "\n".join(lines)

    def markdown(self) -> str:
        out = []
        if self.problem:
            out += [f"**Problem.** {self.problem}", ""]
        if self.given:
            out.append("**Given:** " + ", ".join(f"{k} = {fmt(v) if not isinstance(v, str) else v}"
                                                for k, v in self.given.items()))
        if self.find:
            out.append("**Find:** " + ", ".join(self.find))
        if self.assumptions:
            out.append("**Assumptions:** " + "; ".join(self.assumptions))
        out.append("")
        out.append("| # | Step | General formula | Substitution | Result |")
        out.append("|---|---|---|---|---|")
        for i, s in enumerate(self.steps, 1):
            out.append(f"| {i} | {s.title} | {s.formula} | {s.substitution} | {s.result} |")
        if self.checks:
            out.append("")
            out.append("**Verification:**")
            for n, p, d in self.checks:
                out.append(f"- [{'PASS' if p else 'FAIL'}] {n} {d}")
        if self.warnings:
            out.append("")
            out += [f"> ⚠ {w}" for w in self.warnings]
        return "\n".join(out)

    def to_dict(self):
        return {
            "problem": self.problem, "given": {k: (v if isinstance(v, (int, float, str)) else str(v))
                                                for k, v in self.given.items()},
            "find": self.find, "assumptions": self.assumptions,
            "steps": [s.__dict__ for s in self.steps],
            "results": {k: v for k, v in self.results.items()
                        if isinstance(v, (int, float, str, list, dict, bool))},
            "checks": [{"name": n, "passed": p, "detail": d} for n, p, d in self.checks],
            "warnings": self.warnings, "drawing": self.drawing,
        }


class Result(dict):
    """dict of SI results + attached .report"""

    def __init__(self, *a, report: Report | None = None, **k):
        super().__init__(*a, **k)
        self.report = report or Report()

    def __getattr__(self, item):
        try:
            return self[item]
        except KeyError as e:
            raise AttributeError(item) from e
