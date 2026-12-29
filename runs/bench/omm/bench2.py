#!/usr/bin/env python3
"""LAMMPS bench/in.rhodo in OpenMM. Reads data.rhodo directly.
  python rhodo_openmm.py sp   energies by term + forces_openmm.npy (kcal/mol/A), no constraints
  python rhodo_openmm.py npt  100 steps of 2 fs, 300 K, P = 0 along z, fixed x and y
--switch charmm  LAMMPS's LJ switching function, exact (default)
--switch native  OpenMM's built-in quintic switch, the one GROMACS uses; faster"""
import argparse, math, re, time
from collections import Counter, defaultdict
import numpy as np, openmm as mm
from openmm import unit as u
ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('mode', choices=['sp', 'npt']); ap.add_argument('--data', default='../lammps/data.rhodo')
ap.add_argument('--switch', choices=['charmm', 'native'], default='charmm')
ap.add_argument('--report', type=int, default=50); ap.add_argument('--platform'); ap.add_argument('--baro', type=int, default=25, help='steps between volume moves, 0 = NVT');
ap.add_argument('--precision', default='single'); ap.add_argument('--nopmestream', action='store_true'); ap.add_argument('--steps', type=int, default=100)
ap.add_argument('--out', default='forces_openmm.npy')
a = ap.parse_args(); SP = a.mode == 'sp'; CAL = 4.184

sec = {}; cur = None; box = []
for line in open(a.data):
    s = line.split('#')[0].strip(); m = re.match(r'(\S+)\s+(\S+)\s+[xyz]lo', s)
    if m: box.append((float(m[1]), float(m[2])))
    elif re.fullmatch(r'[A-Z][A-Za-z ]+', s): cur = s; sec[cur] = []
    elif cur and s: sec[cur].append([float(t) for t in s.split()])
L = np.array([h-l for l, h in box])
coef = lambda n: {int(r[0]): r[1:] for r in sec[n]}
mass, pc, bc, ac, dc, ic = map(coef, ('Masses', 'Pair Coeffs', 'Bond Coeffs', 'Angle Coeffs', 'Dihedral Coeffs', 'Improper Coeffs'))
A = np.array(sorted(sec['Atoms'])); N = len(A); typ = A[:, 2].astype(int); q = A[:, 3]
x = (A[:, 4:7] + A[:, 7:10]*L) / 10; v = np.array(sorted(sec['Velocities']))[:, 1:4]*100
lst = lambda n: [(int(r[1]), [int(i)-1 for i in r[2:]]) for r in sec[n]]
bonds, angles, dihs, imps = map(lst, ('Bonds', 'Angles', 'Dihedrals', 'Impropers'))

S = mm.System(); [S.addParticle(mass[t][0]) for t in typ]
S.setDefaultPeriodicBoxVectors(*np.diag(L/10))
# fix shake 0.0001 5 0 m 1.0 a 232: bonds to H, plus the water angle
WATER = 232; con = {}
if not SP:
    for t, (i, j) in bonds:
        if min(mass[typ[i]][0], mass[typ[j]][0]) < 1.1: S.addConstraint(i, j, bc[t][1]/10); con[i, j] = con[j, i] = bc[t][1]/10
    for t, (i, j, k) in angles:
        if t == WATER: S.addConstraint(i, k, math.sqrt(con[i, j]**2+con[j, k]**2-2*con[i, j]*con[j, k]*math.cos(math.radians(ac[t][1]))))
names = {}
def add(f, name):
    g = len(names); names[g] = name; f.setForceGroup(g); S.addForce(f); return f
# OpenMM harmonic terms use k/2, LAMMPS uses K, hence the factor 2
fb = add(mm.HarmonicBondForce(), 'bond')
for t, (i, j) in bonds:
    if (i, j) not in con: fb.addBond(i, j, bc[t][1]/10, 2*bc[t][0]*CAL*100)
fa = add(mm.HarmonicAngleForce(), 'angle'); fu = add(mm.HarmonicBondForce(), 'urey-bradley')
for t, (i, j, k) in angles:
    K, th, ku, ru = ac[t]
    if SP or t != WATER: fa.addAngle(i, j, k, math.radians(th), 2*K*CAL)
    if ku: fu.addBond(i, k, ru/10, 2*ku*CAL*100)
fd = add(mm.PeriodicTorsionForce(), 'dihedral'); w14 = Counter()
for t, d in dihs:
    K, n, ph, w = dc[t]; w14[min(d[0], d[3]), max(d[0], d[3])] += w
    fd.addTorsion(*d, int(n), math.radians(ph), K*CAL)
fi = add(mm.CustomTorsionForce(f'k*min(d,{2*math.pi}-d)^2; d=abs(theta-t0)'), 'improper')
fi.addPerTorsionParameter('k'); fi.addPerTorsionParameter('t0')
for t, d in imps: fi.addTorsion(*d, [ic[t][0]*CAL, math.radians(ic[t][1])])
# nonbonded
nb = defaultdict(set)
for _, (i, j) in bonds: nb[i].add(j); nb[j].add(i)
excl = {(i, l) for i in range(N) for j in nb[i] for k in nb[j] | {j} for l in nb[k] | {k} if l > i}
F = add(mm.NonbondedForce(), 'nonbonded'); F.setNonbondedMethod(F.PME); F.setCutoffDistance(1.0); F.setUseDispersionCorrection(False)
F.setEwaldErrorTolerance(1e-6 if SP else 5e-4)
exact = a.switch == 'charmm'
if exact:
    G = add(mm.CustomNonbondedForce('s*4*e*(r6*r6-r6); r6=(sig/r)^6; s=select(step(r-0.8),(1-r2)^2*(1+2*r2-1.92)/0.046656,1);'
                                    'r2=r*r; sig=0.5*(sig1+sig2); e=sqrt(e1*e2)'), 'LJ')      # rc=1.0, rs=0.8 nm
    G.addPerParticleParameter('sig'); G.addPerParticleParameter('e'); G.setNonbondedMethod(G.CutoffPeriodic); G.setCutoffDistance(1.0)
else: F.setUseSwitchingFunction(True); F.setSwitchingDistance(0.8)
for t, c in zip(typ, q):
    e, s = pc[t][:2]; F.addParticle(c, s/10, 0 if exact else e*CAL)
    if exact: G.addParticle([s/10, e*CAL])
for i, j in excl:
    if w14[i, j]:
        (_, _, e1, s1), (_, _, e2, s2) = pc[typ[i]], pc[typ[j]]
        F.addException(i, j, q[i]*q[j], (s1+s2)/20, math.sqrt(e1*e2)*CAL)
    else: F.addException(i, j, 0, 0.1, 0)
    if exact: G.addExclusion(i, j)
if not SP and a.baro: S.addForce(mm.MonteCarloAnisotropicBarostat(mm.Vec3(0, 0, 0), 300, False, False, True, a.baro))   # z only, P = 0

integ = mm.LangevinMiddleIntegrator(300, 1.0, 0.002)
props = {'Precision': a.precision, 'DisablePmeStream': str(a.nopmestream).lower()} if a.platform == 'CUDA' else {}
C = mm.Context(S, integ, mm.Platform.getPlatformByName(a.platform), props) if a.platform else mm.Context(S, integ)
print('platform', C.getPlatform().getName(), {k: C.getPlatform().getPropertyValue(C, k) for k in props}); C.setPositions(x)
kcal = u.kilocalories_per_mole
if SP:
    for g, n in names.items(): print(f'{n:14s}{C.getState(getEnergy=True, groups={g}).getPotentialEnergy().value_in_unit(kcal):18.6f}')
    st = C.getState(getEnergy=True, getForces=True)
    print(f"{'total':14s}{st.getPotentialEnergy().value_in_unit(kcal):18.6f} kcal/mol")
    np.save(a.out, st.getForces(asNumpy=True).value_in_unit(u.kilojoules_per_mole/u.nanometer)/CAL/10)
else:
    # data.rhodo holds velocities at t = 0; this leapfrog-type integrator wants them half a step earlier
    C.applyConstraints(1e-6); f = C.getState(getForces=True).getForces(asNumpy=True)._value
    C.setVelocities(v - f/np.array([mass[t][0] for t in typ])[:, None]*0.001); C.applyVelocityConstraints(1e-6)
    dof = 3*N-S.getNumConstraints(); done = 0; integ.step(2000); C.getState(getEnergy=True); t0 = time.time()
    print('step   T(K)   PE(kcal/mol)   Lz(A)')
    while True:
        st = C.getState(getEnergy=True); ke = st.getKineticEnergy().value_in_unit(u.kilojoules_per_mole)
        print(done, f'{2*ke/dof/0.00831446:.2f}', f'{st.getPotentialEnergy().value_in_unit(kcal):.2f}', f'{st.getPeriodicBoxVectors()[2][2].value_in_unit(u.angstrom):.4f}', flush=True)
        if done >= a.steps: break
        n = min(a.report, a.steps-done); integ.step(n); done += n
    dt = time.time()-t0; print(f'{a.steps} steps in {dt:.2f} s = {a.steps*0.002*86.4/dt:.1f} ns/day')
