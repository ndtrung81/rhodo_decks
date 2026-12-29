#!/usr/bin/env python3
"""Rebuild the system from rhodo.psf + rhodo.prm with ParmEd and evaluate it in OpenMM.
Usage: check_namd_files.py namd_dir out.npy   (independent check of the NAMD inputs; NAMD itself is not run)"""
import sys, math, struct, numpy as np, parmed as pmd, openmm as mm
from openmm import unit as u
d, out = sys.argv[1:3]
psf = pmd.charmm.CharmmPsfFile(d+'/rhodo.psf'); 
rtf = {}                                             # ParmEd needs a type list with masses; NAMD takes them from the PSF
for a in psf.atoms: rtf.setdefault(a.type, a.mass)
with open('/tmp/rhodo.rtf', 'w') as f:
    f.write('* types\n*\n36 1\n'); [f.write(f'MASS {k+1} {t} {m}\n') for k, (t, m) in enumerate(rtf.items())]; f.write('END\n')
par = pmd.charmm.CharmmParameterSet('/tmp/rhodo.rtf', d+'/rhodo.prm'); psf.load_parameters(par)
psf.box = [55, 77, 72.7261, 90, 90, 90]
S = psf.createSystem(nonbondedMethod=mm.app.PME, nonbondedCutoff=1.0*u.nanometer, constraints=None, rigidWater=False, removeCMMotion=False)
b = open(d+'/rhodo.coor', 'rb').read(); n = struct.unpack('<i', b[:4])[0]; x = np.frombuffer(b[4:], '<f8').reshape(n, 3)/10
# explicit exclusions, read straight from the PSF text
t = open(d+'/rhodo.psf').read().split('!NNB'); ne = int(t[0].split()[-1]); w = [int(i) for i in t[1].split()[:ne+n]]
ex = set(); last = 0
for i, p in enumerate(w[ne:]):
    ex |= {(i, j-1) for j in w[last:p]}; last = p
print('explicit exclusions', sorted((i+1, j+1) for i, j in ex))
G = mm.CustomNonbondedForce('s*4*e*(r6*r6-r6); r6=(sig/r)^6; s=select(step(r-0.8),(1-r2)^2*(1+2*r2-1.92)/0.046656,1);r2=r*r; sig=0.5*(sig1+sig2); e=sqrt(e1*e2)')
G.addPerParticleParameter('sig'); G.addPerParticleParameter('e'); G.setNonbondedMethod(2); G.setCutoffDistance(1.0)
for f in list(S.getForces()):
    if isinstance(f, mm.CustomNonbondedForce): raise SystemExit('unexpected NBFIX force')
    if isinstance(f, mm.NonbondedForce):
        f.setUseDispersionCorrection(False); f.setEwaldErrorTolerance(1e-6); f.setUseSwitchingFunction(False)
        for i in range(n):
            q, s, e = f.getParticleParameters(i); G.addParticle([s, e]); f.setParticleParameters(i, q, s, 0)
        for k in range(f.getNumExceptions()):
            i, j, q, s, e = f.getExceptionParameters(k)
            if (min(i, j), max(i, j)) not in ex: G.addExclusion(i, j)
        # ParmEd takes 1-4 pairs from dihedrals, so these dihedral-free pairs have to be excluded by hand
        for i, j in ex: f.addException(i, j, 0, 0.1, 0, True); G.addExclusion(i, j)
S.addForce(G)
for g, f in enumerate(S.getForces()): f.setForceGroup(g)
C = mm.Context(S, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName('Reference')); C.setPositions(x)
kc = u.kilocalories_per_mole
for g, f in enumerate(S.getForces()): print(f'{g} {f.getName():26s}{C.getState(getEnergy=True, groups={g}).getPotentialEnergy().value_in_unit(kc):18.6f}')
st = C.getState(getEnergy=True, getForces=True); print('total', st.getPotentialEnergy().value_in_unit(kc))
np.save(out, st.getForces(asNumpy=True).value_in_unit(u.kilojoules_per_mole/u.nanometer)/41.84)
