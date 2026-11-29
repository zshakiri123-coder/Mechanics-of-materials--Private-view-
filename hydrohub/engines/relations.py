"""Relation/template library for the Universal Equation Engine (UEE).

A template is only a *pre-typed* set of equations.  Any subset of its
variables may be given; the engine solves for the rest (forward or inverse
problems).  Users can append their own equations to any template (`extra`).

All equations are written in consistent SI form (g is a variable so US data
works after unit conversion).  Angles are radians internally ('30 deg' input
is converted automatically).
"""
from __future__ import annotations
from .equation_engine import EquationSystem

T = {}


def tpl(tid, chapter, title, eqs, units=None, desc=None, defaults=None):
    T[tid] = {"id": tid, "chapter": chapter, "title": title, "equations": eqs,
              "units": units or {}, "desc": desc or {}, "defaults": defaults or {}}


G = {"g": 9.81}
# ---------------------------------------------------------------- Chapter 1-2
tpl("weight", 1, "Weight / mass / gravity", ["W = m*g"], {"W": "N", "m": "kg"}, defaults=G)
tpl("density", 2, "Density, specific gravity, specific weight, mass",
    ["rho = SG*rho_w", "gamma = rho*g", "m = rho*Vol", "v_spec = 1/rho"],
    {"rho": "kg/m3", "gamma": "N/m3", "m": "kg", "Vol": "m3"}, defaults={**G, "rho_w": 1000.0})
tpl("ideal_gas", 2, "Ideal gas law", ["P = rho*R*T", "m = rho*Vol"],
    {"P": "Pa", "rho": "kg/m3", "T": "K"})
tpl("compressibility", 2, "Density change with T and P (beta, alpha)",
    ["drho = -beta*rho1*(T2 - T1) + alpha*rho1*(P2 - P1)", "rho2 = rho1 + drho"],
    {"rho2": "kg/m3"}, desc={"alpha": "isothermal compressibility 1/Pa", "beta": "volume expansion 1/K"})
tpl("bulk_modulus", 2, "Coefficient of compressibility / speed of sound",
    ["kappa = -dP/(dVol/Vol)", "c = sqrt(kappa/rho)"], {"kappa": "Pa", "c": "m/s"})
tpl("speed_of_sound", 2, "Speed of sound / Mach number (ideal gas)",
    ["c = sqrt(k*R*T)", "Ma = V/c"], {"c": "m/s"})
tpl("couette_plate", 2, "Newtonian shear: plate dragged over fluid film",
    ["tau = mu*V/h", "F = tau*A"], {"tau": "Pa", "F": "N"})
tpl("viscometer", 2, "Concentric-cylinder viscometer (linear gap profile)",
    ["Tq = 2*pi*R**3*omega*L*mu/gap"],
    {"Tq": "N*m"}, desc={"omega": "angular speed (enter e.g. 300 rpm)"})
tpl("capillary", 2, "Capillary rise in a tube", ["h = 2*sigma*cos(phi)/(rho*g*R)"], {"h": "m"}, defaults=G)
tpl("cavitation", 2, "Minimum pressure to avoid cavitation", ["Pmin = Psat"], {"Pmin": "Pa"})
tpl("droplet", 2, "Pressure inside droplet / bubble",
    ["dP_drop = 2*sigma/R", "dP_bubble = 4*sigma/R"], {"dP_drop": "Pa"})
# ---------------------------------------------------------------- Chapter 3
tpl("abs_gage", 3, "Absolute / gage / vacuum pressure",
    ["Pabs = Patm + Pgage", "Pvac = -Pgage"], {"Pabs": "Pa"})
tpl("hydrostatic", 3, "Hydrostatic pressure difference (constant density)",
    ["P2 = P1 + rho*g*h", "rho = SG*rho_w"], {"P2": "Pa"}, defaults={**G, "rho_w": 1000.0})
tpl("barometer", 3, "Barometer", ["Patm = rho*g*h"], {"Patm": "Pa"}, defaults=G)
tpl("piston", 3, "Piston–cylinder force balance", ["P*A = Patm*A + m*g"], {"P": "Pa"}, defaults=G)
tpl("hydraulic_lift", 3, "Pascal's law hydraulic lift", ["F1/A1 = F2/A2"], {"F1": "N"})
tpl("buoyancy", 3, "Buoyancy, weight and rope tension",
    ["FB = rho_f*g*Vsub", "W = rho_b*g*Vol", "Tn = W - FB"], {"FB": "N"}, defaults=G)
tpl("rigid_accel", 3, "Free surface in linear rigid-body acceleration",
    ["tan(theta) = ax/(g + az)", "dz = (b/2)*tan(theta)", "ax = dV/dt"], {"dz": "m"}, defaults={**G, "az": 0.0})
tpl("rigid_rotation", 3, "Free surface in rigid-body rotation (cylinder)",
    ["zmax = h0 + omega**2*R**2/(4*g)", "zmin = h0 - omega**2*R**2/(4*g)"], {"zmax": "m"}, defaults=G)
# ---------------------------------------------------------------- Chapter 5
tpl("continuity", 5, "Conservation of mass (incompressible, one inlet/outlet)",
    ["Q = V1*A1", "Q = V2*A2", "mdot = rho*Q", "A1 = pi*D1**2/4", "A2 = pi*D2**2/4"],
    {"Q": "m3/s", "mdot": "kg/s"})
tpl("fill_time", 5, "Volume flow from fill time", ["Q = Vol/t", "mdot = rho*Q"], {"Q": "m3/s"})
tpl("bernoulli", 5, "Bernoulli equation between two points on a streamline",
    ["P1/(rho*g) + V1**2/(2*g) + z1 = P2/(rho*g) + V2**2/(2*g) + z2"], {"P1": "Pa"}, defaults=G)
tpl("torricelli", 5, "Torricelli outlet velocity", ["V = sqrt(2*g*h)"], {"V": "m/s"}, defaults=G)
tpl("pitot", 5, "Pitot / Pitot-static velocity",
    ["V = sqrt(2*(P0 - P)/rho)"], {"V": "m/s"})
tpl("tank_drain", 5, "Draining time of a tank through a hole (quasi-steady)",
    ["t = (sqrt(h0) - sqrt(h2))/sqrt(g/2)*(Dtank/Djet)**2"], {"t": "s"}, defaults=G)
tpl("energy_eq", 5, "Energy equation with pump, turbine and losses (heads)",
    ["P1/(rho*g) + a1*V1**2/(2*g) + z1 + hpump = P2/(rho*g) + a2*V2**2/(2*g) + z2 + hturb + hL",
     "Wpump_u = rho*g*Q*hpump", "Wturb_e = rho*g*Q*hturb", "Wloss = rho*g*Q*hL"],
    {"hpump": "m", "hL": "m"}, defaults={**G, "a1": 1.0, "a2": 1.0})
tpl("machine_eff", 5, "Pump / turbine / motor / generator efficiencies",
    ["eta_pump = Wpump_u/Wshaft_pump", "eta_motor = Wshaft_pump/Welec_in",
     "eta_pm = eta_pump*eta_motor"], {"Wshaft_pump": "W"})
tpl("turbine_gen", 5, "Hydraulic turbine–generator chain",
    ["dEmech = mdot*g*h", "eta_overall = Welec/dEmech", "eta_overall = eta_turb*eta_gen",
     "Wshaft = eta_turb*dEmech"], {"Welec": "W"}, defaults=G)
tpl("frictional_heating", 5, "Temperature rise from mechanical losses", ["dT = Eloss/(mdot*c)"], {"dT": "K"})
# ---------------------------------------------------------------- Chapter 6
tpl("momentum_bend", 6, "Momentum: bend/nozzle in x–z plane, outlet at angle th",
    ["FRx + P1g*A1 - P2g*A2*cos(th) = beta*mdot*(V2*cos(th) - V1)",
     "FRz - P2g*A2*sin(th) - W = beta*mdot*V2*sin(th)",
     "mdot = rho*V1*A1", "mdot = rho*V2*A2", "FR = sqrt(FRx**2 + FRz**2)"],
    {"FRx": "N", "FRz": "N"}, defaults={"beta": 1.0, "W": 0.0, "P2g": 0.0})
tpl("jet_plate", 6, "Jet striking a plate (normal / inclined, stationary or moving)",
    ["FR = beta*rho*A*(Vj - Vp)**2*(1 - cos(th))"], {"FR": "N"}, defaults={"beta": 1.0, "Vp": 0.0})
tpl("wind_turbine", 6, "Wind turbine: power potential and thrust",
    ["mdot = rho*V1*pi*D**2/4", "Wmax = mdot*V1**2/2", "eta = Welec/Wmax", "FR = mdot*(V1 - V2)"],
    {"Wmax": "W"})
tpl("rocket", 6, "Thrust from mass discharge", ["Fth = mdot_f*Vf", "a = Fth/m", "dV = a*dt"], {"Fth": "N"})
tpl("sprinkler", 6, "Sprinkler / reaction turbine (angular momentum)",
    ["Vjet = Q/(nn*Aj)", "Vr = Vjet - omega*r", "Tq = rho*Q*r*Vr", "Wsh = omega*Tq"],
    {"Wsh": "W"})
# ---------------------------------------------------------------- Chapter 8
tpl("pipe", 8, "Single pipe: Darcy–Weisbach + Colebrook/laminar + minor losses (Types 1/2/3)",
    ["V = Q/(pi*D**2/4)", "Re = rho*V*D/mu", "f = fD(Re, eps/D)",
     "hL = (f*L/D + K)*V**2/(2*g)", "dP = rho*g*hL", "Wpump = Q*dP"],
    {"V": "m/s", "Q": "m3/s", "hL": "m", "dP": "Pa", "Wpump": "W"}, defaults={**G, "K": 0.0, "eps": 0.0})
tpl("duct", 8, "Non-circular duct: flow area A and hydraulic diameter Dh = 4A/P (Darcy–Colebrook)",
    ["V = Q/A", "Re = rho*V*Dh/mu", "f = fD(Re, eps/Dh)", "hL = (f*L/Dh + K)*V**2/(2*g)", "dP = rho*g*hL",
     "Wpump = Q*dP"], {"V": "m/s", "hL": "m", "dP": "Pa"}, defaults={**G, "K": 0.0, "eps": 0.0})
tpl("pipe_laminar_inclined", 8, "Hagen–Poiseuille flow in an inclined pipe",
    ["Q = (dP - rho*g*L*sin(th))*pi*D**4/(128*mu*L)", "V = Q/(pi*D**2/4)", "Re = rho*V*D/mu"],
    {"Q": "m3/s"}, defaults={**G, "th": 0.0})
tpl("pipe_reservoirs", 8, "Reservoir-to-reservoir pipe with pump (energy eq + Darcy)",
    ["z1 + hpump = z2 + hL", "V = Q/(pi*D**2/4)", "Re = rho*V*D/mu", "f = fD(Re, eps/D)",
     "hL = (f*L/D + K)*V**2/(2*g)", "Wpump_u = rho*g*Q*hpump"],
    {"z1": "m", "Q": "m3/s"}, defaults={**G, "hpump": 0.0, "eps": 0.0})
tpl("obstruction_meter", 8, "Orifice / nozzle / Venturi meter with differential manometer",
    ["Q = A0*Cd*sqrt(2*dP/(rho*(1 - bb**4)))", "bb = d/D", "A0 = pi*d**2/4",
     "dP = (rho_m - rho)*g*hm", "V = Q/(pi*D**2/4)"], {"Q": "m3/s"}, defaults=G)
tpl("gradual_expansion", 8, "Expansion: head loss + pressure recovery",
    ["V2 = V1*(D1/D2)**2", "hL = KL*V1**2/(2*g)",
     "P2 = P1 + rho*(a1*V1**2 - a2*V2**2)/2 - rho*g*hL"],
    {"P2": "Pa"}, defaults={**G, "a1": 1.0, "a2": 1.0})
# ---------------------------------------------------------------- Chapter 10-11
tpl("stokes", 10, "Creeping flow drag on a sphere and terminal velocity",
    ["FD = 3*pi*mu*V*D", "Wnet = (rho_p - rho)*g*pi*D**3/6", "Wnet = FD"], {"FD": "N"}, defaults=G)
tpl("drag_lift", 11, "Drag / lift force and power",
    ["FD = CD*A*rho*V**2/2", "FL = CL*A*rho*V**2/2", "Pw = FD*V"], {"FD": "N"})
tpl("flat_plate", 11, "Flat plate friction drag (laminar/turbulent, one side)",
    ["ReL = rho*V*L/mu", "FD = Cf*b*L*rho*V**2/2"], {"FD": "N"})
tpl("terminal_velocity", 11, "Terminal velocity with drag coefficient",
    ["(rho_p - rho)*g*Vol = CD*A*rho*V**2/2"], {"V": "m/s"}, defaults=G)
# ---------------------------------------------------------------- Chapter 12
tpl("isentropic", 12, "Isentropic ideal-gas flow relations",
    ["T0/T = 1 + (k - 1)/2*Ma**2", "P0/P = (T0/T)**(k/(k - 1))", "rho0/rho = (T0/T)**(1/(k - 1))",
     "c = sqrt(k*R*T)", "V = Ma*c",
     "AoAs = (1/Ma)*((2/(k + 1))*(1 + (k - 1)/2*Ma**2))**((k + 1)/(2*(k - 1)))"],
    {"T": "K", "P": "Pa"}, defaults={"k": 1.4, "R": 287.0})
tpl("stagnation", 12, "Stagnation properties (ideal gas, cp constant)",
    ["T0 = T + V**2/(2*cp)", "P0/P = (T0/T)**(k/(k - 1))"], {"T0": "K"},
    defaults={"k": 1.4, "cp": 1005.0})
# ---------------------------------------------------------------- Chapter 13
tpl("manning_rect", 13, "Uniform flow, rectangular channel (Manning)",
    ["Q = (kn/n)*A*Rh**(2/3)*sqrt(S0)", "A = b*y", "P = b + 2*y", "Rh = A/P", "V = Q/A"],
    {"Q": "m3/s", "y": "m"}, defaults={"kn": 1.0})
tpl("manning_trap", 13, "Uniform flow, trapezoidal channel (Manning; side angle th)",
    ["Q = (kn/n)*A*Rh**(2/3)*sqrt(S0)", "A = y*(b + y/tan(th))", "P = b + 2*y/sin(th)",
     "Rh = A/P", "V = Q/A"], {"Q": "m3/s"}, defaults={"kn": 1.0})
tpl("specific_energy_rect", 13, "Specific energy, Froude, alternate & critical depth (rectangular)",
    ["V = Q/(b*y)", "Es = y + V**2/(2*g)", "Fr = V/sqrt(g*y)", "yc = (Q**2/(g*b**2))**(1/3)"],
    {"Es": "m"}, defaults=G)
tpl("jump_rect", 13, "Hydraulic jump, rectangular horizontal channel",
    ["Fr1 = V1/sqrt(g*y1)", "y2 = y1*(-1 + sqrt(1 + 8*Fr1**2))/2", "V2 = V1*y1/y2",
     "hL = y1 - y2 + (V1**2 - V2**2)/(2*g)", "Es1 = y1 + V1**2/(2*g)", "dr = hL/Es1",
     "Fr2 = V2/sqrt(g*y2)", "Pdiss = rho*g*b*y1*V1*hL"], {"y2": "m", "hL": "m"},
    defaults={**G, "rho": 1000.0})
tpl("weir_rect_sharp", 13, "Sharp-crested rectangular weir (Rehbock-type Cwd)",
    ["H = y1 - Pw", "Cwd = 0.598 + 0.0897*H/Pw", "Q = Cwd*(2/3)*b*sqrt(2*g)*H**(3/2)"],
    {"Q": "m3/s"}, defaults=G)
tpl("weir_vnotch", 13, "Sharp-crested triangular (V-notch) weir",
    ["Q = Cwd*(8/15)*tan(th/2)*sqrt(2*g)*H**(5/2)"], {"Q": "m3/s"}, defaults={**G, "Cwd": 0.58})
tpl("weir_broad", 13, "Broad-crested weir",
    ["Cwd = 0.65/sqrt(1 + H/Pw)", "Q = Cwd*b*sqrt(g)*(2/3)**(3/2)*H**(3/2)"], {"Q": "m3/s"}, defaults=G)
tpl("sluice_cd", 13, "Sluice gate with known discharge coefficient",
    ["Q = Cd*b*a*sqrt(2*g*y1)"], {"Q": "m3/s"}, defaults=G)
# ---------------------------------------------------------------- Chapter 14
tpl("pump_power", 14, "Pump water horsepower / brake horsepower / efficiency",
    ["Wwhp = rho*g*Q*H", "bhp = Wwhp/eta"], {"bhp": "W"}, defaults=G)
tpl("affinity", 14, "Pump/turbine affinity laws (geometrically similar)",
    ["Q2/Q1 = (n2/n1)*(D2/D1)**3", "H2/H1 = (n2/n1)**2*(D2/D1)**2",
     "P2/P1 = (rho2/rho1)*(n2/n1)**3*(D2/D1)**5"], {}, defaults={"rho1": 1.0, "rho2": 1.0})
tpl("npsh", 14, "Net positive suction head available",
    ["NPSHa = (Patm/(rho*g) + zs - hLs) - Pv/(rho*g)"], {"NPSHa": "m"}, defaults=G)
tpl("specific_speed", 14, "Pump / turbine specific speed (dimensionless, rad/s units)",
    ["NSp = omega*sqrt(Q)/(g*H)**(3/4)", "NSt = omega*sqrt(bhp/rho)/(g*H)**(5/4)"], {}, defaults=G)
tpl("hydro_power", 12, "Hydroelectric power with head loss",
    ["hturb = z1 - hL", "Wturb = rho*g*Q*hturb", "Welec = eta*Wturb"], {"Welec": "W"},
    defaults={**G, "rho": 1000.0})
# ------------------------------------------------- Hydrology / urban drainage (modules 08, 11)
tpl("rational", 108, "Rational method peak discharge (SI: Q m3/s, i mm/h, A km2)",
    ["Q = C*i*A/3.6"], {"Q": "m3/s"}, desc={"i": "mm/h (enter as number)", "A": "km2 (number)"})
tpl("scs_cn", 108, "SCS/NRCS Curve Number runoff depth (mm)",
    ["S = 25400/CN - 254", "Ia = lam*S", "Qr = (P - Ia)**2/(P - Ia + S)"], {"Qr": "mm"},
    defaults={"lam": 0.2})
tpl("joukowsky", 109, "Water hammer: wave speed (elastic pipe) and Joukowsky surge",
    ["a = sqrt((Kf/rho)/(1 + Kf*D*cpipe/(Ep*e)))", "dH = a*dV/g", "dP = rho*a*dV", "tc = 2*L/a"],
    {"a": "m/s", "dP": "Pa"}, defaults={**G, "cpipe": 1.0})


def run(tid: str, known: dict, extra=None, **kw):
    """Solve template `tid` with known values (strings with units or SI numbers)."""
    t = T[tid]
    k = dict(t["defaults"]); k.update(known)
    for v in list(k):
        if k[v] is None:
            k.pop(v)
    eqs = list(t["equations"]) + list(extra or [])
    # drop equations that only involve variables nobody can determine? keep all —
    # engine reports unsolved ones.
    return EquationSystem(eqs, k, title=t["title"], units=t["units"], descriptions=t["desc"], **kw).solve()
