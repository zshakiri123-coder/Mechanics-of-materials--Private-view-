"""Chapter 15 (CFD). The book's problems are FlowLab template runs or user-built grids/sketches with no
printed numeric answers; they are catalogued as DESIGN (software exercise) or CONCEPTUAL. The one fully
specified physical check (Mach angle vs Mach number, Prob. 15-88) is solved with the compressible engine."""
import math
from . import P, CON, DES
from ..engines import compressible as c
from ..core.units import si

FLOWLAB = "FlowLab template / user-generated CFD grid exercise — no unique printed answer to compare against"
SKETCH = "grid / block sketching exercise — no numeric outcome"

_ids = [f"15-{n}" for n in range(15, 105)]
_sketch = {"15-15", "15-16", "15-19", "15-20", "15-22", "15-25"}
_concept = {"15-17", "15-18", "15-21", "15-23", "15-24", "15-62", "15-64", "15-100"}

CASES = [
    P("15-88", "Mach angle vs Mach number (samples 1.1 and 3.0)", "CFE.oblique_shock (θ → 0 limit)",
      lambda: {f"mu_{M}": c.oblique_shock(M, "0.0001 deg").beta for M in (1.1, 3.0)},
      ref=lambda: {f"mu_{M}": math.degrees(math.asin(1 / M)) for M in (1.1, 3.0)}, tol=0.002,
      note="weak oblique shock of vanishing deflection → Mach wave, μ = asin(1/Ma)"),
    *[CON(i, "CFD grid sketch", SKETCH) for i in sorted(_sketch)],
    *[CON(i, "CFD set-up discussion", "boundary-condition / domain discussion — no numeric outcome") for i in sorted(_concept)],
    *[DES(i, "CFD software exercise", FLOWLAB) for i in _ids if i not in _sketch | _concept | {"15-88"}],
]
