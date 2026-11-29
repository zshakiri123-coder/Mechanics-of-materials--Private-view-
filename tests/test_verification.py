"""Independent engineering verification (REV.05 §22) — not textbook reproduction."""
import math
import numpy as np
import pytest

from hydrohub.core.units import si, to, Q
from hydrohub.engines.equation_engine import _fD, _haaland, solve
from hydrohub.engines.relations import run, T as TEMPLATES
from hydrohub.engines.pipe_network import Network
from hydrohub.engines import open_channel as oc, hydrostatics as hs, compressible as c
from hydrohub.engines import transients as tr, hydrology as hy, cfd, turbomachinery as tm
from hydrohub.engines import dimensional as da, flow_field as ff, cv_momentum as cv


# ----------------------------------------------------------------- units
@pytest.mark.parametrize("a,b", [("1 atm", "101.325 kPa"), ("1 ft3/s", "448.831 gpm"), ("1 hp", "745.7 W"),
                                 ("1 lbf", "4.44822 N"), ("1 slug", "32.174 lbm"), ("32 degF", "0 degC")])
def test_unit_equivalences(a, b):
    assert math.isclose(si(a), si(b), rel_tol=2e-5)


def test_unit_dimensions_and_roundtrip():
    assert Q("1 N*s/m2").dim == Q("1 kg/m*s").dim
    assert math.isclose(to(si("7.536e-4 lbm/ft*s"), "lbm/ft*s"), 7.536e-4)
    with pytest.raises(ValueError):
        si("3 m", expect_dim=(1, -1, -2, 0))


# ----------------------------------------------------------------- friction
def test_darcy_vs_fanning_and_laminar():
    Re = 1500
    assert math.isclose(_fD(Re, 0), 64 / Re)
    Cf_fanning = _fD(Re, 0) / 4
    assert math.isclose(Cf_fanning, 16 / Re)        # Fanning = Darcy/4, never mixed


@pytest.mark.parametrize("Re,rr", [(5e3, 0), (1e5, 1e-4), (1e6, 1e-3), (1e8, 0.05)])
def test_colebrook_converged_and_close_to_haaland(Re, rr):
    f = _fD(Re, rr)
    resid = 1 / math.sqrt(f) + 2 * math.log10(rr / 3.7 + 2.51 / (Re * math.sqrt(f)))
    assert abs(resid) < 1e-10
    assert abs(f - _haaland(Re, rr)) / f < 0.03       # Haaland within ~2 %


def test_pipe_types_123_are_mutually_consistent():
    base = {"rho": 998, "mu": 1.0e-3, "eps": 4.5e-5, "L": 120, "K": 3.2}
    r1 = run("pipe", {**base, "Q": 0.02, "D": 0.1})
    r2 = run("pipe", {**base, "hL": r1["hL"], "D": 0.1})
    r3 = run("pipe", {**base, "hL": r1["hL"], "Q": 0.02})
    assert math.isclose(r2["Q"], 0.02, rel_tol=1e-8) and math.isclose(r3["D"], 0.1, rel_tol=1e-8)


# ----------------------------------------------------------------- networks
def test_looped_network_mass_energy_closure_and_hardy_cross_agreement():
    n = Network()
    n.reservoir("R", 50).junction("A", 0, 0.0).junction("B", 0, 0.03).junction("C", 0, 0.02).junction("D", 0, 0.05)
    n.pipe("RA", "R", "A", 300, 0.3, eps=1e-4)
    for name, a, b, L, D in [("AB", "A", "B", 400, 0.2), ("BC", "B", "C", 300, 0.15), ("CD", "C", "D", 400, 0.15),
                             ("DA", "D", "A", 300, 0.2), ("BD", "B", "D", 500, 0.1)]:
        n.pipe(name, a, b, L, D, eps=1e-4)
    r = n.solve()
    assert r["mass_residual"] < 1e-9 and r["energy_residual"] < 1e-7
    H = r["heads"]; L = r["links"]
    # loop energy closure (sum of head losses around loop A-B-D-A = 0)
    assert abs((H["A"] - H["B"]) - L["AB"]["hL"]) < 1e-7
    assert abs(L["AB"]["hL"] + L["BD"]["hL"] + L["DA"]["hL"]) < 1e-6
    assert math.isclose(L["RA"]["Q"], 0.10, rel_tol=1e-9)


def test_pump_operating_point_consistent_with_network():
    curve = (40.0, 0.0, -2000.0)   # idealised curve (not manufacturer data)
    n = Network()
    n.reservoir("S", 0).reservoir("T", 15).junction("J", 0)
    n.pump("P", "S", "J", curve=curve).pipe("p", "J", "T", 200, 0.15, eps=4.5e-5, K=2)
    r = n.solve()
    q = r["links"]["P"]["Q"]
    assert math.isclose(r["links"]["P"]["H_pump"], 40 - 2000 * q * q, rel_tol=1e-9)
    assert math.isclose(r["links"]["P"]["H_pump"], 15 + r["links"]["p"]["hL"], rel_tol=1e-7)


# ----------------------------------------------------------------- open channel
@pytest.mark.parametrize("sec", [oc.Rect(3), oc.Trap(2, z=1.5), oc.Triangle(z=2), oc.Circle(1.5),
                                 oc.Parabolic(4, 1.5)])
def test_critical_depth_has_unit_froude(sec):
    Q = 2.0
    yc = oc.critical_depth(sec, Q).yc
    Fr = Q / sec.A(yc) / math.sqrt(9.81 * sec.Dh(yc))
    assert abs(Fr - 1) < 1e-8


def test_natural_section_reduces_to_rectangle():
    nat = oc.Natural([(0, 3), (0, 0), (4, 0), (4, 3)], n_seg=[0.02] * 3)
    r1 = oc.uniform_flow(nat, 0.001, y=1.2).Q
    r2 = oc.uniform_flow(oc.Rect(4), 0.001, 0.02, y=1.2).Q
    assert math.isclose(r1, r2, rel_tol=1e-9)


def test_jump_momentum_any_section_and_second_law():
    r = oc.hydraulic_jump(oc.Trap(2, z=1), 15, 0.4)
    assert all(p for _, p, _ in r.report.checks)


def test_gvf_rk_vs_direct_step():
    g = oc.gvf_profile(oc.Trap(4, z=2), 25, 0.0008, 0.02, 3.0, 3000)
    assert g.type == "M1" and all(p for _, p, _ in g.report.checks)


def test_specific_energy_alternate_depths_share_energy():
    r = oc.specific_energy(oc.Rect(5), 10, y=0.4)
    E2 = r.y_alt + (10 / (5 * r.y_alt)) ** 2 / 19.62
    assert math.isclose(E2, r.E, rel_tol=1e-9)


# ----------------------------------------------------------------- hydrostatics
def test_layered_plane_gate_equals_manual_integration():
    r = hs.plane_surface(shape="rectangle", dims={"b": 1, "h": 4}, layers=[(1.5, 850), (None, 1000)])
    P1 = 850 * 9.81 * 1.5
    F = 0.5 * P1 * 1.5 + (P1 * 2.5 + 0.5 * 1000 * 9.81 * 2.5 ** 2)
    assert math.isclose(r.F, F, rel_tol=1e-9)


def test_floating_box_stability_formula():
    r = hs.floating_body("box", mass=1000, L=4, B=2, H=1)
    d = 1000 / (1000 * 8)
    assert math.isclose(r.GM, d / 2 + (4 * 8 / 12) / (8 * d) - 0.5, rel_tol=1e-12)


# ----------------------------------------------------------------- compressible
def test_normal_shock_inverse_identity_and_entropy():
    for M in (1.2, 2, 3.5):
        ns = c.normal_shock(M)
        assert ns.ds_R > 0 and ns.M2 < 1
    assert math.isclose(c.M_from_A(c.A_Astar(2.5), supersonic=True), 2.5, rel_tol=1e-10)


def test_cd_nozzle_shock_location_continuous():
    r = c.cd_nozzle("1 MPa", 800, 20e-4, 33.75e-4, "700 kPa")
    assert c.cd_nozzle("1 MPa", 800, 20e-4, 33.75e-4, "500 kPa").regime.startswith("supersonic exit (over")
    assert r.regime.startswith("normal shock") and 20e-4 < r.A_shock < 33.75e-4


# ----------------------------------------------------------------- transients
def test_moc_reproduces_joukowsky_and_period():
    r = tr.moc_valve_closure(1200, 0.6, 1100, 0.0, 80, V0=1.5, t_close=0.0, N=24)
    assert math.isclose(r.Hmax_valve - 80, 1100 * 1.5 / 9.81, rel_tol=1e-9)
    H = np.array(r.history["H_valve"]); t = np.array(r.history["t"])
    first_drop = t[np.argmax(H < 80 - 1)]
    assert math.isclose(first_drop, 2 * 1200 / 1100, rel_tol=0.05)


def test_slow_closure_below_joukowsky():
    r = tr.moc_valve_closure(1200, 0.6, 1100, 0.02, 80, V0=1.5, t_close=20.0, N=24)
    assert r.Hmax_valve - 80 < r.dH_joukowsky


# ----------------------------------------------------------------- hydrology
def test_muskingum_mass_conservation():
    I = [10, 30, 68, 50, 40, 31, 23, 15, 10, 10, 10, 10, 10, 10, 10]
    r = hy.muskingum(I, K=2.0, X=0.15, dt=1.0)
    assert abs(sum(I) - sum(r.O)) / sum(I) < 0.03 and r.Opeak < max(I)


def test_level_pool_volume_balance():
    I = [0, 20, 60, 100, 80, 60, 40, 20, 10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    r = hy.level_pool(I, 3600, lambda h: 1e5 * h, lambda h: 1.7 * 10 * max(h, 0) ** 1.5)
    assert all(p for _, p, _ in r.report.checks) and r.Opeak < 100


# ----------------------------------------------------------------- dimensional / fields / CV
def test_buckingham_groups_dimensionless():
    b = da.buckingham_pi({"FD": "N", "V": "m/s", "D": "m", "rho": "kg/m3", "mu": "kg/m*s", "c": "m/s"},
                         repeating=["V", "D", "rho"], dependent="FD")
    assert b.k == 3 and all(p for _, p, _ in b.report.checks)


def test_potential_flow_superposition_vs_closed_form():
    pf = ff.superpose(("source", 2.0, 0, -1), ("source", -1.0, 1, -1), ("vortex", 1.5, 1, 1))
    u, v = pf["velocity"](0.0, 0.0)
    # closed form: source  V = m/(2π r) radial ; vortex V = Γ/(2π r) tangential (ccw)
    def src(m, x0, y0):
        dx, dy = -x0, -y0; r2 = dx * dx + dy * dy
        return m / (2 * math.pi) * dx / r2, m / (2 * math.pi) * dy / r2
    def vtx(G, x0, y0):
        dx, dy = -x0, -y0; r2 = dx * dx + dy * dy
        return -G / (2 * math.pi) * dy / r2, G / (2 * math.pi) * dx / r2
    parts = [src(2, 0, -1), src(-1, 1, -1), vtx(1.5, 1, 1)]
    assert math.isclose(u, sum(p[0] for p in parts), abs_tol=1e-12)
    assert math.isclose(v, sum(p[1] for p in parts), abs_tol=1e-12)


def test_cv_mass_imbalance_detected():
    r = cv.solve_cv([cv.port("in", (1, 0, 0), mdot=10, V=2, A=0.005), cv.port("out", (0, 1, 0), mdot=9, V=2, A=0.0045)])
    assert not r.report.checks[0][1]


def test_uee_reports_overdetermined_consistency():
    r = solve(["a = b + c", "d = 2*a", "d = 10"], {"b": 2, "c": 3})
    assert any(name.startswith("consistency") and ok for name, ok, _ in r.report.checks)


def test_all_templates_parse():
    from hydrohub.engines.equation_engine import parse_equation
    for t in TEMPLATES.values():
        for e in t["equations"]:
            parse_equation(e)


# ----------------------------------------------------------------- CFD
def test_fv_channel_second_order():
    g = cfd.grid_study()
    assert abs(g.orders[-1] - 2) < 0.05


@pytest.mark.slow
def test_lid_driven_cavity_vs_ghia():
    r = cfd.lid_cavity(N=33, Re=100)
    assert r.max_err_ghia < 0.05
