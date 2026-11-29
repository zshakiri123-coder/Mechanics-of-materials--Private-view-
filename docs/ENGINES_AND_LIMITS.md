# Engines — mathematical scope, limits and acceptance criteria

All engines work in SI internally; any input may be given as `"value unit"` in SI or US
Customary. Every engine returns `Result` (dict of SI values) with `.report` (problem, given,
find, assumptions, steps = general formula / substitution / result, checks, warnings, drawing).

| Engine | Physical model & method | Validity limits / not covered | Acceptance criterion |
|---|---|---|---|
| UEE | algebraic/transcendental systems; block decomposition, sympy inversion, tearing (1 var) + Brent, Newton multi-start (≤6-eq blocks) | ODE/PDE not supported (use specialised engines); multiple roots reported in step notes — user chooses with `bounds`/`pick`/`guesses` | all book cases using UEE within stated tolerance; over-determined equations reported as consistency checks |
| HSE | hydrostatic p = p0 + Σρgh; exact polygon properties (Green), Gauss–Legendre integration, curved surfaces by ∫p n dA | rigid-body accelerations via UEE templates (linear, rotation); no compressible gas columns | analytic F = P_C·A and y_P formula agree to 1e-5 |
| PNE | Darcy–Weisbach (64/Re, Colebrook) or Hazen–Williams, ΣK; pumps H(Q) quadratic/table/power/head; Newton on Q,H | steady state only; transitional 2300<Re<4000 uses Colebrook (flagged by Re); no PRV/FCV logic yet | mass residual < 1e-8 m³/s, energy residual < 1e-6 m |
| CVE | steady linear & angular momentum, gage pressures, β factors, uniform CV translation | rotating CV handled via UEE sprinkler template | Σṁ_in = Σṁ_out check |
| OCE | Manning (any section, divided-channel conveyance), Fr = V/√(gD_h), momentum function jump, GVF dy/dx=(S0−Sf)/(1−Fr²) | rigidly prismatic channels; sluice Cc = 0.61 default (user may change); weir C_wd correlations from Çengel | Fr(y_c)=1, M1=M2, RK vs direct-step distance < 1 % |
| TME | similarity laws, Euler turbomachine equation, curve fits | idealised curves flagged as such; no cavitation curves embedded (user supplies NPSH_req) | affinity identities exact; book cases |
| CFE | ideal gas, constant k; isentropic, normal/oblique shock, P–M, Rayleigh, Fanno, nozzles | real-gas effects, variable cp (user may pass cp/k) | entropy increase across shocks; inverse functions round-trip |
| FFE | exact symbolic calculus (sympy) | closed-form fields only | NS pressure integrability check |
| DAE | rational nullspace of dimensional matrix | — | all Π dimensionless |
| EFE | Blasius / 1/7-power BL, C_f correlations, White C_D(Re) fits | C_D tables representative (Re > 1e4) | book cases |
| WHE | MOC (Courant 1), reservoir–pipe–valve, quasi-steady friction | no column separation, single pipe | frictionless instantaneous closure gives exactly aV0/g and 2L/a timing |
| HYE | explicit formulas, Muskingum, modified Puls | regional IDF/CN tables must be supplied by user | ΣC=1, volume balance |
| CFDE | FV 1-D channel; 2-D ψ–ω cavity | laminar, uniform grids; not a general CFD code → PRELIMINARY | observed order ≈ 2; Ghia u-centreline error < 0.05 (N=33) |

## Known gaps (not shown as complete)
1. Second reference book: not supplied → RFI.
2. 6 worked examples need data that exist only in figures/tables illegible in the PDF text (8-9, 14-1, 14-2, 14-3, 14-11, 14-12) → RFI.
3. 169 answered end-of-chapter problems are not yet encoded as tests (83/252 are). The engines already cover their families; encoding is data entry.
4. AUTO / HYBRID modes: UI placeholders; no AI connector in this build (HOLD).
5. Localisation: UI chrome in 10 languages; engine step texts and PDF labels EN/TR only.
6. Live drawings exist for channel section, plane gate, jump, GVF, water hammer; other engines display bar charts.
7. Pipe network: no pressure-reducing/flow-control valve logic, no extended-period simulation.
8. Standards (ASCE, AWWA, USACE, FHWA, USBR, EPA SWMM/EPANET, ISO, ASTM, local codes) were **not** researched in this session; no code criteria are embedded.

## Work hand-off
Source, tests and this documentation are the hand-off package. To continue:
* add a case: append a `Case(...)` to `hydrohub/bookcases/chXX.py` (inputs as in the book, expected value from the book);
* add a relation family: append `tpl(...)` in `engines/relations.py`;
* regenerate the matrix: `python tools/coverage_matrix.py`.
