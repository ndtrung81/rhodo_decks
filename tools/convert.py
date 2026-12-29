#!/usr/bin/env python3
"""Convert LAMMPS bench/data.rhodo to GROMACS (.top/.gro) and NAMD (.psf/.prm/.pdb/.coor/.vel).
Usage: convert.py data.rhodo gromacs_dir namd_dir     Atom order is preserved everywhere."""
import re, sys, struct, math, collections as C
src, gdir, ndir = sys.argv[1:4]
sec = {}; cur = None; box = []
for line in open(src):
    s = line.split('#')[0].strip()
    m = re.match(r'(\S+)\s+(\S+)\s+[xyz]lo', s)
    if m: box.append((float(m[1]), float(m[2])))
    elif re.fullmatch(r'[A-Z][A-Za-z ]+', s): cur = s; sec[cur] = []
    elif cur and s: sec[cur].append(s.split())
L = [h-l for l, h in box]; CAL = 4.184
fl = lambda r: [float(v) for v in r]
co = lambda n: {int(r[0]): fl(r[1:]) for r in sec[n]}
mass, pc, bc, ac, dc, ic = map(co, ('Masses', 'Pair Coeffs', 'Bond Coeffs', 'Angle Coeffs', 'Dihedral Coeffs', 'Improper Coeffs'))
mass = {k: v[0] for k, v in mass.items()}
atoms = {int(a[0]): a for a in sec['Atoms']}; N = len(atoms)
typ = {i: int(a[2]) for i, a in atoms.items()}; q = {i: a[3] for i, a in atoms.items()}
mol = {i: int(a[1]) for i, a in atoms.items()}
x = {i: [float(a[4+k])+int(a[7+k])*L[k] for k in range(3)] for i, a in atoms.items()}   # unwrapped
v = {int(r[0]): fl(r[1:4]) for r in sec['Velocities']}
lst = lambda n: [(int(r[1]), tuple(map(int, r[2:]))) for r in sec[n]]
bonds, angles, dihs, imps = map(lst, ('Bonds', 'Angles', 'Dihedrals', 'Impropers'))
elem = lambda m: min((('H',1.008),('C',12.011),('N',14.007),('O',15.9994),('NA',22.9898),('P',30.974),('S',32.06),('CL',35.45)), key=lambda e: abs(e[1]-m))[0]
tname = {t: f'{elem(m)}{t}' for t, m in mass.items()}
nb = C.defaultdict(set)
for _, (i, j) in bonds: nb[i].add(j); nb[j].add(i)
WB, WA = 112, 232                                     # TIP3P O-H bond type and H-O-H angle type
water = {i for t, a in angles if t == WA for i in a}
first_w = min(water); assert water == set(range(first_w, first_w+len(water)))
last_w = max(water); assert all(typ[i] == typ[first_w] for i in range(first_w, last_w, 3))
# 1-4 pairs: LAMMPS adds them through the dihedral weight factor (sums to 1 per pair)
w14 = C.Counter()
for t, d in dihs: w14[tuple(sorted((d[0], d[3])))] += dc[t][3]
pairs = sorted(p for p, w in w14.items() if w); assert all(w14[p] == 1 for p in pairs)
excl = set()                                          # everything within three bonds
for i in range(1, N+1):
    for j in nb[i]:
        for k in nb[j] | {j}:
            for l in nb[k] | {k}:
                if l > i: excl.add((i, l))
near = {(i, k) for i in atoms for j in nb[i] for k in nb[j] | {j} if k > i}
assert set(pairs) <= excl - near
bare = sorted(excl - near - set(pairs))               # 1-4 by bonding, but no dihedral: LAMMPS excludes fully
print('atoms', N, '1-4 pairs', len(pairs), 'fully excluded 1-4 pairs', bare)

# ---------------- GROMACS
g = lambda f: f'{f:.12g}'
def resname(i):
    if i in water: return 'SOL'
    if not nb[i]: return elem(mass[typ[i]])
    return 'LIP' if 5513 <= i <= 19174 else 'PRT'
def aname(i):
    if i in water: return ('OW', 'HW1', 'HW2')[(i-first_w) % 3]
    return elem(mass[typ[i]]) if not nb[i] else tname[typ[i]]
with open(f'{gdir}/rhodo.top', 'w') as f:
    p = lambda *a: print(*a, file=f)
    p('; LAMMPS bench/data.rhodo (CHARMM rhodopsin in a lipid bilayer), atom order unchanged\n; Use -DFLEXIBLE for flexible water\n')
    p('[ defaults ]\n; nbfunc comb-rule gen-pairs fudgeLJ fudgeQQ\n1 2 no 1.0 1.0\n\n[ atomtypes ]\n; name mass charge ptype sigma(nm) eps(kJ/mol)')
    for t in tname: p(tname[t], mass[t], '0.0 A', g(pc[t][1]/10), g(pc[t][0]*CAL))
    p('\n; bonded parameters; GROMACS harmonic terms use k/2, LAMMPS uses K, hence the factor 2')
    for t, (k, r) in bc.items(): p(f'#define b_{t}', g(r/10), g(2*k*CAL*100))
    for t, (k, th, ku, ru) in ac.items():
        p(f'#define a_{t}', g(th), g(2*k*CAL), *((g(ru/10), g(2*ku*CAL*100)) if ku else ()))
    for t, (k, n, d, w) in dc.items(): p(f'#define d_{t}', g(d), g(k*CAL), int(n))
    for t, (k, c) in ic.items(): p(f'#define i_{t}', g(c), g(2*k*CAL))
    p('\n[ moleculetype ]\n; protein, retinal and palmitoyls (1-5512, 19175-19270) + 99 lipids (5513-19174)\nRHODO_BILAYER 3\n\n[ atoms ]')
    for i in range(1, first_w): p(i, tname[typ[i]], mol[i], resname(i), aname(i), i, q[i], mass[typ[i]])
    solute = lambda a: a[0] < first_w
    p('\n[ bonds ]')
    for t, a in bonds:
        if solute(a): p(*a, 1, f'b_{t}')
    p('\n[ pairs ]\n; explicit 1-4 LJ (Lorentz-Berthelot mix of the CHARMM 1-4 parameters)')
    for i, j in pairs:
        a, b = pc[typ[i]], pc[typ[j]]; p(i, j, 1, g((a[3]+b[3])/20), g(math.sqrt(a[2]*b[2])*CAL))
    p('\n[ angles ]\n; 5 = Urey-Bradley, 1 = harmonic')
    for t, a in angles:
        if solute(a): p(*a, 5 if ac[t][2] else 1, f'a_{t}')
    p('\n[ dihedrals ]')
    for t, a in dihs: p(*a, 9, f'd_{t}')
    p('\n[ dihedrals ]\n; harmonic impropers')
    for t, a in imps: p(*a, 2, f'i_{t}')
    o, h = first_w, first_w+1; r = bc[WB][1]/10
    p('\n[ moleculetype ]\nSOL 2\n\n[ atoms ]')
    for k in range(3): p(k+1, tname[typ[o+k]], 1, 'SOL', aname(o+k), 1, q[o+k], mass[typ[o+k]])
    p(f'\n#ifdef FLEXIBLE\n[ bonds ]\n1 2 1 b_{WB}\n1 3 1 b_{WB}\n[ angles ]\n2 1 3 1 a_{WA}\n#else\n[ settles ]\n1 1 {g(r)} {g(2*r*math.sin(math.radians(ac[WA][1]/2)))}\n[ exclusions ]\n1 2 3\n2 1 3\n3 1 2\n#endif')
    runs = []
    for i in range(last_w+1, N+1):
        k = (typ[i], q[i])
        if runs and runs[-1][0] == k: runs[-1][1] += 1
        else: runs.append([k, 1])
    ion = {}
    for (t, c), _ in runs:
        if (t, c) in ion: continue
        ion[t, c] = nm = elem(mass[t]) + ('' if abs(float(c)) == 1 else '_half')
        p(f'\n[ moleculetype ]\n{nm} 1\n\n[ atoms ]\n1 {tname[t]} 1 {elem(mass[t])} {elem(mass[t])} 1 {c} {mass[t]}')
    p('\n[ system ]\nRhodopsin benchmark (LAMMPS in.rhodo)\n\n[ molecules ]\nRHODO_BILAYER 1\nSOL', len(water)//3)
    for k, n in runs: p(ion[k], n)
with open(f'{gdir}/rhodo.gro', 'w') as f:
    print(f'Rhodopsin benchmark (LAMMPS in.rhodo)\n{N}', file=f)
    for i in range(1, N+1):
        f.write(f'{mol[i]%100000:5d}{resname(i):<5s}{aname(i):>5s}{i%100000:5d}' + ''.join(f'{(x[i][k]-box[k][0])/10:14.9f}' for k in range(3))
                + ''.join(f'{v[i][k]*100:14.10f}' for k in range(3)) + '\n')
    print(*(f'{l/10:.9f}' for l in L), file=f)

# ---------------- NAMD
key = lambda t: min(tuple(t), tuple(t[::-1]))
def table(items):
    d = C.defaultdict(set)
    for t, a in items: d[key([typ[i] for i in a])].add(t)
    return d
with open(f'{ndir}/rhodo.prm', 'w') as f:
    p = lambda *a: print(*a, file=f)
    nm = lambda k: ' '.join(f'{tname[t]:<5s}' for t in k)
    def one(d, coef):
        for k, ts in sorted(d.items()):
            vals = {tuple(coef[t]) for t in ts}; assert len(vals) == 1; yield k, vals.pop()
    p('* CHARMM parameters recovered from LAMMPS bench/data.rhodo\n*\n\nBONDS')
    for k, (kb, r) in one(table(bonds), bc): p(nm(k), g(kb), g(r))
    p('\nANGLES')
    for k, (ka, th, ku, ru) in one(table(angles), ac): p(nm(k), g(ka), g(th), *((g(ku), g(ru)) if ku else ()))
    p('\nDIHEDRALS')
    for k, ts in sorted(table(dihs).items()):
        terms = {tuple(dc[t][:3]) for t in ts}; assert len({a[1] for a in terms}) == len(terms)
        for kd, n, d in sorted(terms, key=lambda a: a[1]): p(nm(k), g(kd), int(n), g(d))
    p('\nIMPROPER')
    for k, (ki, c) in one(table(imps), ic): p(nm(k), g(ki), 0, g(c))
    p('\nNONBONDED nbxmod 5 atom cdiel shift vatom vdistance vswitch -\ncutnb 12.0 ctofnb 10.0 ctonnb 8.0 eps 1.0 e14fac 1.0 wmin 1.5\n! type ignored -eps Rmin/2 ignored -eps14 Rmin/2_14')
    h = 2**(1/6)/2
    for t, (e, s, e4, s4) in pc.items(): p(f'{tname[t]:<5s}', 0.0, g(-e), g(s*h), 0.0, g(-e4), g(s4*h))
    p('\nEND')
# a multi-term dihedral is listed once in a PSF; the terms live in the .prm
byquad = C.defaultdict(set)
for t, a in dihs: byquad[key(a)].add(t)
tt = table(dihs)
for a, ts in byquad.items(): assert {tuple(dc[t][:3]) for t in ts} == {tuple(dc[t][:3]) for t in tt[key([typ[i] for i in a])]}
seg = lambda i: 'WAT' if i in water else 'ION' if not nb[i] else 'LIP' if resname(i) == 'LIP' else 'PRT'
def block(f, title, recs, per):
    f.write(f'{len(recs):8d} {title}\n'); flat = [i for r in recs for i in r]; w = per*len(recs[0]) if recs else 8
    for s in range(0, len(flat), w): f.write(''.join(f'{i:8d}' for i in flat[s:s+w])+'\n')
    f.write('\n' if flat else '\n\n')
with open(f'{ndir}/rhodo.psf', 'w') as f:
    f.write(f'PSF\n\n       1 !NTITLE\n REMARKS LAMMPS bench/data.rhodo, X-PLOR format, use with rhodo.prm\n\n{N:8d} !NATOM\n')
    for i in range(1, N+1):
        f.write(f'{i:8d} {seg(i):<4s} {mol[i]:<4d} {resname(i):<4s} {aname(i)[:4]:<4s} {tname[typ[i]]:<4s} {float(q[i]):10.6f}    {mass[typ[i]]:10.4f}           0\n')
    f.write('\n')
    block(f, '!NBOND: bonds', [a for _, a in bonds], 4); block(f, '!NTHETA: angles', [a for _, a in angles], 3)
    block(f, '!NPHI: dihedrals', list(byquad), 2); block(f, '!NIMPHI: impropers', [a for _, a in imps], 2)
    block(f, '!NDON: donors', [], 4); block(f, '!NACC: acceptors', [], 4)
    # explicit exclusions: these 1-4 pairs have no dihedral, so LAMMPS excludes them completely
    f.write(f'{len(bare):8d} !NNB\n' + ''.join(f'{j:8d}' for _, j in bare) + '\n')
    n = 0; ptr = []
    for i in range(1, N+1): n += sum(a == i for a, _ in bare); ptr.append(n)
    for s in range(0, N, 8): f.write(''.join(f'{i:8d}' for i in ptr[s:s+8])+'\n')
    f.write('\n       1       0 !NGRP\n       0       0       0\n\n')
with open(f'{ndir}/rhodo.pdb', 'w') as f:
    f.write(f'CRYST1{L[0]:9.3f}{L[1]:9.3f}{L[2]:9.3f}  90.00  90.00  90.00 P 1           1\n')
    for i in range(1, N+1):
        f.write(f'ATOM  {i:5d} {aname(i)[:4]:<4s} {resname(i)[:3]:<3s}  {mol[i]:4d}    {x[i][0]:8.3f}{x[i][1]:8.3f}{x[i][2]:8.3f}  1.00  0.00      {seg(i):<4s}\n')
    f.write('END\n')
def binfile(name, d, s=1.0):
    with open(name, 'wb') as f:
        f.write(struct.pack('<i', N))
        for i in range(1, N+1): f.write(struct.pack('<3d', *(c*s for c in d[i])))
binfile(f'{ndir}/rhodo.coor', x); binfile(f'{ndir}/rhodo.vel', v, 1000/20.45482706)       # NAMD internal velocity unit
