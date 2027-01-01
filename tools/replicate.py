#!/usr/bin/env python3
"""Replicate the 32K-atom rhodo decks n x n x n (default 2) into 256K-atom decks, for every code.
Usage: replicate.py OUTDIR [n]      run from the repository root; reads lammps/, gromacs/, namd/
Writes OUTDIR/data.rhodo (LAMMPS data file, for LAMMPS and OpenMM), OUTDIR/gromacs/{rhodo.gro,rhodo.top},
OUTDIR/namd/{rhodo.psf,rhodo.pdb,rhodo.coor,rhodo.vel}.
Atom order is that of LAMMPS `replicate`: replica k = ix + n*iy + n*n*iz, atom id = old id + k*N, so forces still compare line by line.
Coordinates of the GROMACS and NAMD files are unwrapped (whole molecules), as in the 32K decks."""
import math, os, re, struct, sys
out = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 2
R = n**3; os.makedirs(f'{out}/gromacs', exist_ok=True); os.makedirs(f'{out}/namd', exist_ok=True)

# ---------------- LAMMPS data file
lines = open('lammps/data.rhodo').read().split('\n')
sec = {}; head = []; cur = None; box = {}
for l in lines:
    s = l.split('#')[0].strip()
    m = re.match(r'(\S+)\s+(\S+)\s+([xyz])lo', s)
    if m: box[m[3]] = (float(m[1]), float(m[2]))
    if re.fullmatch(r'[A-Z][A-Za-z ]+', s): cur = s; sec[cur] = []; continue
    (sec[cur] if cur else head).append(l)
lo = [box[c][0] for c in 'xyz']; L = [box[c][1]-box[c][0] for c in 'xyz']
body = lambda name: [l.split() for l in sec[name] if l.strip()]
atoms = body('Atoms'); N = len(atoms); assert len(atoms) == int(head[2].split()[0])
maxmol = max(int(a[1]) for a in atoms)
shift = lambda k: [(k % n)*L[0], (k//n % n)*L[1], (k//(n*n))*L[2]]
unw = {int(a[0]): [float(a[4+d]) + int(a[7+d])*L[d] for d in range(3)] for a in atoms}   # unwrapped, original box

newhead = []
for l in head:
    m = re.match(r'(\s*)(\d+)(\s+(atoms|bonds|angles|dihedrals|impropers)\b.*)', l)
    if m: l = f'{m[1]}{int(m[2])*R}{m[3]}'
    m = re.match(r'(\s*)(\S+)\s+(\S+)(\s+([xyz])lo [xyz]hi.*)', l)
    if m: d = 'xyz'.index(m[5]); l = f'{m[1]}{box[m[5]][0]:.10g} {box[m[5]][0]+n*L[d]:.10g}{m[4]}'
    if 'LAMMPS data file' in l: l = f'LAMMPS data file: bench/data.rhodo replicated {n} x {n} x {n}'
    newhead.append(l)
with open(f'{out}/data.rhodo', 'w') as f:
    f.write('\n'.join(newhead))
    for name, rows in sec.items():
        f.write(f'{name}\n\n')
        if name == 'Atoms':
            for k in range(R):
                s = shift(k)
                for a in atoms:
                    i = int(a[0]); p = [unw[i][d] + s[d] for d in range(3)]
                    img = [math.floor((p[d]-lo[d])/(n*L[d])) for d in range(3)]
                    w = [p[d] - img[d]*n*L[d] for d in range(3)]
                    f.write(f'{i+k*N} {int(a[1])+k*maxmol} {a[2]} {a[3]} {w[0]:.10f} {w[1]:.10f} {w[2]:.10f} {img[0]} {img[1]} {img[2]}\n')
        elif name == 'Velocities':
            for k in range(R):
                for a in body(name): f.write(f'{int(a[0])+k*N} ' + ' '.join(a[1:]) + '\n')
        elif name in ('Bonds', 'Angles', 'Dihedrals', 'Impropers'):
            nn = len(body(name))
            for k in range(R):
                for a in body(name): f.write(f'{int(a[0])+k*nn} {a[1]} ' + ' '.join(str(int(i)+k*N) for i in a[2:]) + '\n')
        else: f.write('\n'.join(rows).strip('\n') + '\n')
        f.write('\n')

# ---------------- GROMACS
gro = open('gromacs/rhodo.gro').read().split('\n')
assert int(gro[1]) == N
with open(f'{out}/gromacs/rhodo.gro', 'w') as f:
    f.write(f'Rhodopsin benchmark (LAMMPS in.rhodo) replicated {n} x {n} x {n}\n{N*R}\n')
    for k in range(R):
        s = shift(k)
        for i, l in enumerate(gro[2:2+N]):
            x = [float(l[20+14*d:34+14*d]) + s[d]/10 for d in range(3)]
            f.write(f'{(int(l[:5])+k*maxmol)%100000:5d}{l[5:15]}{(i+1+k*N)%100000:5d}' + ''.join(f'{c:14.9f}' for c in x) + l[62:] + '\n')
    f.write(' '.join(f'{n*float(v):.9f}' for v in gro[2+N].split()) + '\n')
top = open('gromacs/rhodo.top').read()
pre, mols = top.split('[ molecules ]\n')
with open(f'{out}/gromacs/rhodo.top', 'w') as f:
    f.write(pre.replace('Rhodopsin benchmark (LAMMPS in.rhodo)', f'Rhodopsin benchmark (LAMMPS in.rhodo) replicated {n} x {n} x {n}') + '[ molecules ]\n' + mols.rstrip('\n') + '\n')
    for _ in range(R-1): f.write(mols.rstrip('\n') + '\n')
# the replicas are written one after the other, so the molecule list is the 32K list R times (RHODO_BILAYER R is not enough: water sits between)

# ---------------- NAMD
def binfile(src, dst, scale):
    d = open(src, 'rb').read(); assert struct.unpack('<i', d[:4])[0] == N
    v = struct.unpack(f'<{3*N}d', d[4:])
    with open(dst, 'wb') as f:
        f.write(struct.pack('<i', N*R))
        for k in range(R):
            s = shift(k)
            f.write(struct.pack(f'<{3*N}d', *(v[3*i+d] + (s[d] if scale else 0) for i in range(N) for d in range(3))))
binfile('namd/rhodo.coor', f'{out}/namd/rhodo.coor', True); binfile('namd/rhodo.vel', f'{out}/namd/rhodo.vel', False)
pdb = open('namd/rhodo.pdb').read().split('\n')
with open(f'{out}/namd/rhodo.pdb', 'w') as f:
    f.write(f'CRYST1{n*L[0]:9.3f}{n*L[1]:9.3f}{n*L[2]:9.3f}  90.00  90.00  90.00 P 1           1\n')
    for k in range(R):
        s = shift(k)
        for i, l in enumerate(pdb[1:1+N]):
            x = [float(l[30+8*d:38+8*d]) + s[d] for d in range(3)]
            f.write(f'{l[:6]}{(i+1+k*N)%100000:5d}{l[11:30]}' + ''.join(f'{c:8.3f}' for c in x) + l[54:] + '\n')
    f.write('END\n')
psf = open('namd/rhodo.psf').read().split('\n')
idx = [i for i, l in enumerate(psf) if '!N' in l]; names = {re.search(r'!(\w+)', psf[i])[1]: i for i in idx}
with open(f'{out}/namd/rhodo.psf', 'w') as f:
    f.write('\n'.join(psf[:names['NATOM']]) + '\n')
    f.write(f'{N*R:8d} !NATOM\n')
    a0 = names['NATOM']+1
    for k in range(R):
        for l in psf[a0:a0+N]:
            t = l.split(None, 1); f.write(f'{int(t[0])+k*N:8d} {t[1]}\n')
    f.write('\n')
    for key, per in (('NBOND', 4), ('NTHETA', 3), ('NPHI', 2), ('NIMPHI', 2), ('NDON', 4), ('NACC', 4)):
        i = names[key]; cnt_ = int(psf[i].split()[0])
        flat = []; j = i+1
        while j < len(psf) and psf[j].strip(): flat += [int(t) for t in psf[j].split()]; j += 1
        w = {'NBOND': 2, 'NTHETA': 3, 'NPHI': 4, 'NIMPHI': 4, 'NDON': 2, 'NACC': 2}[key]
        recs = [flat[r*w:(r+1)*w] for r in range(cnt_)]
        allr = [[a + k*N for a in r] for k in range(R) for r in recs]
        f.write(f'{len(allr):8d} !{psf[i].split("!")[1]}\n')
        fl = [a for r in allr for a in r]
        for s in range(0, len(fl), per*w): f.write(''.join(f'{a:8d}' for a in fl[s:s+per*w]) + '\n')
        f.write('\n' if fl else '\n\n')
    i = names['NNB']; nb = int(psf[i].split()[0]); bare = []; j = i+1
    while len(bare) < nb: bare += [int(t) for t in psf[j].split()]; j += 1
    ptr = []; j2 = j
    while len(ptr) < N: ptr += [int(t) for t in psf[j2].split()]; j2 += 1
    # NNB: for each atom the partners j > i (here one list entry each); pointers are cumulative counts
    allb = [b + k*N for k in range(R) for b in bare]
    allp = [p + k*nb for k in range(R) for p in ptr]
    f.write(f'{len(allb):8d} !NNB\n' + ''.join(f'{b:8d}' for b in allb) + '\n')
    for s in range(0, len(allp), 8): f.write(''.join(f'{p:8d}' for p in allp[s:s+8]) + '\n')
    f.write('\n       1       0 !NGRP\n       0       0       0\n\n')
print(f'wrote {N*R} atoms to {out}')
