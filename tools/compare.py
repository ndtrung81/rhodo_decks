#!/usr/bin/env python3
"""Compare forces with a LAMMPS dump (kcal/mol/A). Usage: compare.py reference.dump file [file ...]
Accepted: LAMMPS .dump, GROMACS .xvg (gmx traj -of -fp), OpenMM .npy, NAMD .force"""
import sys, struct, numpy as np
def load(f):
    if f.endswith('.dump'): a = np.loadtxt(f, skiprows=9); return a[np.argsort(a[:, 0]), 1:4]
    if f.endswith('.npy'): return np.load(f)
    if f.endswith('.xvg'):
        r = [l for l in open(f) if l[0] not in '#@&']; return np.array(r[0].split()[1:], float).reshape(-1, 3)/41.84
    b = open(f, 'rb').read(); n = struct.unpack('<i', b[:4])[0]; return np.frombuffer(b[4:], '<f8').reshape(n, 3)
R = load(sys.argv[1]); rms = np.sqrt((R**2).mean())
print(f'reference RMS force component {rms:.4f} kcal/mol/A\n{"file":34s}{"RMSD":>12s}{"relative":>12s}{"max |dF|":>12s}  atom')
for f in sys.argv[2:]:
    D = load(f)-R; m = np.linalg.norm(D, axis=1)
    print(f'{f:34s}{np.sqrt((D**2).mean()):12.3e}{np.sqrt((D**2).mean())/rms:12.3e}{m.max():12.3e}  {m.argmax()+1}')
