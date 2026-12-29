# -*- coding: utf-8 -*-
"""Generate blackbox minimal test INP drafts. Does not run solver."""
from pathlib import Path

OUT = Path(__file__).resolve().parent

# Shared constants (documented in README)
R = 0.001
RHO = 2500.0
DT = 1.0e-7
KN = 1.0e6
KT = 1.0e6
MU = 0.0
ZETA = 0.0
# MaterialParticle.v : mode flag, NOT particle velocity
V_NOBOND = 0.0          # v <= 0.5 : no PP bond
V_PPBOND = 1.0          # 0.5 < v <= 1.5 : PP bond only
SIG_T = 1.0e5
TAU_S = 1.0e5
CFL = 0.2

SCAFFOLD = """\
// FEM scaffold only: fixed cube far from DEM particles.
// Purpose: satisfy MultiFracS mesh requirement. Not a physical boundary for DEM tests.
// Cube center ~ (-5,-5,-5), size 0.1 m; DEM near origin => separation ~5 m >> r.
*NODE
1, -5.05, -5.05, -5.05
2, -4.95, -5.05, -5.05
3, -4.95, -4.95, -5.05
4, -5.05, -4.95, -5.05
5, -5.05, -5.05, -4.95
6, -4.95, -5.05, -4.95
7, -4.95, -4.95, -4.95
8, -5.05, -4.95, -4.95
*ELEMENT, type=C3D4, ELSET=scaffold
1, 1, 2, 3, 7
2, 1, 3, 4, 7
3, 1, 4, 8, 7
4, 1, 8, 5, 7
5, 1, 5, 6, 7
6, 1, 6, 2, 7
*ELSET,ELSET=scaffold
1, 2, 3, 4, 5, 6,
*NSET,NSET=scaffold
1, 2, 3, 4, 5, 6, 7, 8,
*Material=scaffold
11,7800,2e+09,0.3,1.5e+09,1.5e+09,0,-7,1e-12,1e-12,1e-12,0,0,0,-14,1.0,0.2,1.0,0,-19,3.0,3.0,3.0,0,0,0,-26,800,5e-6,1000,-30,3,3,3,0,0,0,-37,0.6e-6,-39,-40,-41,-42,-43,-44,
-10,200e6,30,100e6,1e15,200e9,200e9,2,10,-9,1e-4,0.1e-4,5e-4,-13,1000,-15,20000,0.001,-18,20000,10,-21,1000,0.001,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,
1,1.6666667e+09,7.6923077e+08,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,
"""

MAT_LINE = (
    "3,{rho},{vmode},-3,{dx},{kn},-6,{kt},{mu},-9,{zeta},"
    "{sig_t},{cfl},{tau_s},-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,"
    "-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
)


def mat(vmode: float) -> str:
    return MAT_LINE.format(
        rho=RHO, vmode=vmode, dx=2 * R, kn=KN, kt=KT, mu=MU,
        zeta=ZETA, sig_t=SIG_T, cfl=CFL, tau_s=TAU_S,
    )


def pe(x, y, z, r, matid, vx, vy, vz, ifix) -> str:
    return f"{x},{y},{z},{r},{matid},{vx},{vy},{vz},{ifix},-9,"


def common_tail(orf: int, nstep: int, full_contact: int, detect: int) -> str:
    # DampNode omitted: handbook 5.8 says default closed.
    # DampStrainRate explicitly closed (default would be on).
    # DampContact omitted: handbook says default closed.
    fc = ""
    if full_contact is not None:
        fc = f"*FullContact\n{full_contact}\n"
    return f"""\
*GravitAcc
0,0,0,
*AdaptConvertCriterion
0
*DamageCriticalValue
2
*FixBoundary=scaffold
1,0,-1,-2,-3,-4,-5,
*FixBoundary=scaffold
2,0,-1,-2,-3,-4,-5,
*FixBoundary=scaffold
3,0,-1,-2,-3,-4,-5,
*DampStrainRate
0,0,-2,-3,-4,-5,-6,
*CalulationType
1
*TotalOrIncrementMethod
1
*NumTHMpStep
0,0,1
*DectionContactForce
{detect}
*ContactDetectionAlgorithm
24
{fc}*MaxCellNum
1,0,-2,-3,-4,-5,-6,
*OutRestoreFileFrequency
1000000000
*OutResultFileFrequency
{orf}
*OutPostFormat
vtk
*OutContinuumStresFileFrequency
1000000000
*UpdateConsoleResultFrequency
1000
*TimeStepSize
0,0.00e+00,0.00e+00,-3,0.00e+00,0.00e+00,-6,{DT:.1e},-8,0.00e+00,-10,0.00e+00,-12,0.00e+00,0.00e+00,1.00e+15,{DT:.1e},-17,
*setAccuracy
1e-15
*Begin
*step {nstep}
*End
"""


def write(name: str, body: str) -> None:
    path = OUT / name
    path.write_text(body, encoding="utf-8", newline="\n")
    print("wrote", path.name)


def case01(orf: int) -> str:
    nstep = 10000
    header = f"""\
// DRAFT blackbox test — NOT a formal validation case.
// Case 1: single DEM free flight
// MaterialParticle.v = {V_NOBOND} (mode: no PP bond). Particle velocity is ParticleElement vx/vy/vz.
// Expectation (if no force/damp/constraint): v=v0, x=x0+v0*t
// OutResultFileFrequency={orf}
// GPU warning (handbook 5.8): OutResultFileFrequency too small slows GPU and may Copy_GPUdata2CPU.
"""
    parts = [
        header,
        SCAFFOLD,
        "*MaterialParticle\n",
        mat(V_NOBOND) + "\n",
        "*ParticleElement\n",
        pe(0.0, 0.0, 0.0, R, 0, 1.0, 0.0, 0.0, 0) + "\n",
        common_tail(orf, nstep, full_contact=0, detect=1),
    ]
    return "".join(parts)


def case03(orf: int = 100) -> str:
    nstep = 20000
    # gap = R; centers at +/- 1.5 R
    x1, x2 = -1.5 * R, 1.5 * R
    header = f"""\
// DRAFT blackbox test — NOT a formal validation case.
// Case 3: two DEM particles, ordinary contact, no PP bond
// MaterialParticle.v = {V_NOBOND} (mode <=0.5: no bond). Do NOT confuse with particle speed.
// Initial center distance = {abs(x2-x1)} m = 3r; gap = r = {R} m
// Approach speeds +/-0.5 m/s along x. No FEM near particles.
// Acceptance: total momentum; pre/post contact velocities; post-contact free flight.
// OutResultFileFrequency={orf}
"""
    parts = [
        header,
        SCAFFOLD,
        "*MaterialParticle\n",
        mat(V_NOBOND) + "\n",
        "*ParticleElement\n",
        pe(x1, 0.0, 0.0, R, 0, 0.5, 0.0, 0.0, 0) + "\n",
        pe(x2, 0.0, 0.0, R, 0, -0.5, 0.0, 0.0, 0) + "\n",
        common_tail(orf, nstep, full_contact=0, detect=1),
    ]
    return "".join(parts)


def case04a(orf: int) -> str:
    nstep = 20000
    # exactly touching: centers at +/- R
    x1, x2 = -R, R
    vsep = 0.05
    header = f"""\
// DRAFT blackbox test — NOT a formal validation case.
// Case 4A: two free DEM particles, single PP bond, stretch to break by relative velocity
// MaterialParticle.v = {V_PPBOND} (mode 0.5<v<=1.5: PP bond only; NOT particle velocity)
// Initial centers exactly 2r apart (touching). Separating speeds +/-{vsep} m/s.
// sig_t={SIG_T:g} Pa, tau_s={TAU_S:g} Pa, kn={KN:g}, zeta={ZETA}
// Do NOT assume kinetic energy must jump at break a priori.
// Acceptance: relative motion before break; delta-v around break frames; free flight after; total momentum.
// OutResultFileFrequency={orf}
// GPU warning (handbook 5.8): dense output may severely slow GPU / Copy_GPUdata2CPU.
"""
    parts = [
        header,
        SCAFFOLD,
        "*MaterialParticle\n",
        mat(V_PPBOND) + "\n",
        "*ParticleElement\n",
        pe(x1, 0.0, 0.0, R, 0, -vsep, 0.0, 0.0, 0) + "\n",
        pe(x2, 0.0, 0.0, R, 0, vsep, 0.0, 0.0, 0) + "\n",
        common_tail(orf, nstep, full_contact=0, detect=1),
    ]
    return "".join(parts)


def case04b(orf: int = 100) -> str:
    nstep = 20000
    x1, x2 = -R, R
    v_prescribed = 0.05
    header = f"""\
// DRAFT blackbox test — NOT a formal validation case.
// Case 4B: prescribed-velocity stretch break (OPTIONAL)
// ifix semantics confirmed: FemDem_关键词输入格式.md §3.1
//   ifix=0 free; ifix=1 fixed; ifix=2 constant velocity from vx/vy/vz (zero component locks that axis); rotation locked.
// Particle 1: ifix=2, vx={v_prescribed} (pulling +x). Particle 2: ifix=0 free.
// MaterialParticle.v = {V_PPBOND} (PP bond mode).
// WARNING: prescribed end introduces external constraint work/reaction.
//   Do NOT use two-particle total momentum conservation without accounting for constraint impulse.
// Use for controlled break response only, not full momentum closure.
// OutResultFileFrequency={orf}
"""
    parts = [
        header,
        SCAFFOLD,
        "*MaterialParticle\n",
        mat(V_PPBOND) + "\n",
        "*ParticleElement\n",
        pe(x1, 0.0, 0.0, R, 0, v_prescribed, 0.0, 0.0, 2) + "\n",
        pe(x2, 0.0, 0.0, R, 0, 0.0, 0.0, 0.0, 0) + "\n",
        common_tail(orf, nstep, full_contact=0, detect=1),
    ]
    return "".join(parts)


def main() -> None:
    write("case01_free_flight.inp", case01(100))
    write("case01_free_flight_orf100.inp", case01(100))
    write("case01_free_flight_orf10.inp", case01(10))
    write("case01_free_flight_orf1.inp", case01(1))

    write("case03_two_particle_contact.inp", case03(100))

    write("case04A_two_particle_bond_break.inp", case04a(100))
    write("case04A_two_particle_bond_break_orf100.inp", case04a(100))
    write("case04A_two_particle_bond_break_orf10.inp", case04a(10))
    write("case04A_two_particle_bond_break_orf1.inp", case04a(1))

    write("case04B_prescribed_velocity_break.inp", case04b(100))


if __name__ == "__main__":
    main()
