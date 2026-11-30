"""Fig. P3-68E re-read at 150 dpi: vertical gate 15 ft high hinged at its top A, horizontal arm 5 ft carrying W,
gate width 5 ft."""
from . import P
from ..core.units import si
from ..engines import hydrostatics as hs

RHO = si("62.4 lbm/ft3")
LBM = si("1 lbm")


def _gate(h_ft, eng=True):
    h, H, b, arm, g = si(f"{h_ft} ft"), si("15 ft"), si("5 ft"), si("5 ft"), 9.80665
    if eng:
        r = hs.plane_surface(shape="rectangle", dims={"b": b, "h": h}, theta="90 deg", s_top=0, rho=RHO, g=g,
                             hinge_s=-(H - h))
        M = abs(r.M_hinge)
    else:
        F = RHO * g * h / 2 * h * b
        M = F * (H - h / 3)
    return {"W_lbm": M / arm / g / LBM}


CASES = [
    P("3-68E", "L-shaped gate: counter-weight for opening at 12 ft", "HSE.plane_surface (moment about hinge)",
      lambda: _gate(12), {"W_lbm": 30900}, ref=lambda: _gate(12, False), tol=0.01,
      note="ENGINE ≠ BOOK: with the 5-ft arm drawn in Fig. P3-68E the moment balance gives W = 49,400 lbm; the "
           "printed 30,900 lbm corresponds exactly to an 8-ft arm (247,100 ft·lbf / 8 ft)"),
    P("3-69E", "same for a water height of 8 ft", "HSE.plane_surface (moment about hinge)", lambda: _gate(8),
      ref=lambda: _gate(8, False), note="5-ft arm as drawn in Fig. P3-68E"),
]
