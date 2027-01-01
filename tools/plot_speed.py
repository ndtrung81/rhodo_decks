#!/usr/bin/env python3
"""Bar chart of the setups closest to the LAMMPS deck. Needs matplotlib.
Usage: plot_speed.py figures/speed_closest.png runs/bench/out.*/summary.txt
LAMMPS bars use measured runs (lmp_32k_*) if a summary has them, otherwise the values quoted from lammps/lammps PR 5376."""
import re, sys
from collections import defaultdict
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path
runs = defaultdict(list)
for f in sys.argv[2:]:
    for l in open(f):
        m = re.match(r'(\w+)_r\d+ ', l)
        v = re.search(r'= ([\d.]+) ns/day|averaging ([\d.]+) ns/day|Performance:\s+([\d.]+)|^\w+_r\d+ ([\d.]+)(?: T=|$)', l)
        if m and v: runs[m[1]].append(float(next(x for x in v.groups() if x)))
mean = lambda k: sum(runs[k])/len(runs[k])
BIG = '256k' in sys.argv[1]      # output name with 256k: the 2x2x2 decks, measured values only, best setups drawn too
def lmp(k, quoted): return (mean(k), 'measured') if k in runs else (quoted, 'quoted from PR 5376')
if BIG:
    dev = max(('lmp_256k_dev_nt_s2', 'lmp_256k_dev_nt_s4', 'lmp_256k_dev_nt_s6'), key=mean); sk = dev[-1]
    rows = [('GROMACS 2026.4', 'Nose-Hoover, update on the CPU', mean('256k_gmx_npt_gpu_ucpu_c8_l0'), 0),
            ('GROMACS 2026.4, best', 'GPU update, v-rescale, 32 cores, pair list every 100', mean('256k_gmx_npt_vr_ugpu_c32_l100'), 0),
            ('OpenMM 8.5.2', 'CHARMM LJ switch, Langevin', mean('256k_omm_c100'), 0),
            ('OpenMM 8.5.2, best', 'native switch, mixed precision, barostat every 100', mean('256k_omm_n100mix'), 0),
            ('NAMD 3.1b1', 'Langevin, GPU-resident; also best of 3 decks', mean('256k_namd31b1_npt_gpu_c8'), 0),
            ('LAMMPS KOKKOS + 3 PRs', 'cluster + async pair, skin 6; measured', mean('lmp_256k_all_cla_s6'), 1),
            ('LAMMPS KOKKOS kk-integ', '3 PRs + 3 later commits, same settings; measured', mean('lmp_256k_kki_cla_s6'), 1),
            ('LAMMPS KOKKOS develop', f'best tuned: newton off, skin {sk}; measured', mean(dev), 1)]
else:
    a, asrc = lmp('lmp_32k_all_cla_s6', 138.9); d, dsrc = lmp('lmp_32k_dev_nt_s6', 58.6)
    KKI = 'lmp_32k_kki_cla_s6'      # branch kk-integ, only drawn if measured
    rows = [('GROMACS 2026.4', 'Nose-Hoover, update on the CPU', mean('gmx_npt_gpu_ucpu_c8_l0'), 0),
            ('GROMACS 2026.4, best', 'GPU update, v-rescale, 32 cores, pair list every 100', mean('gmx_npt_vr_ugpu_c32_l100'), 0),
            ('OpenMM 8.5.2', 'CHARMM LJ switch, Langevin', mean('omm_c100'), 0),
            ('OpenMM 8.5.2, best', 'native switch, mixed precision, barostat every 100', mean('omm_n100mix'), 0),
            ('NAMD 3.1b1', 'CHARMM LJ switch, Langevin, GPU-resident', mean('namd31b1_npt_gpu_c8'), 0),
            ('NAMD 3.1b1, best', 'GPU-resident, twoAwayZ, DeviceMigration', mean('namd31b1_npt_gpu_tuned_c8'), 0),
            ('LAMMPS KOKKOS + 3 PRs', f'cluster + async pair, skin 6; {asrc}', a, 1),
            ('LAMMPS KOKKOS develop', f'best tuned: newton off, skin 6; {dsrc}', d, 1)]
    if KKI in runs: rows.append(('LAMMPS KOKKOS kk-integ', '3 PRs + 3 later commits, same settings; measured', mean(KKI), 1))
rows.sort(key=lambda r: -r[2])
INK, INK2, LINE, BASE, BLUE, GRAY = '#191919', '#666666', '#e7e7e7', '#c2c2c2', '#257de0', '#a8a8a8'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'], 'font.size': 10})
W, H = 8.6, 0.78*len(rows); fig = plt.figure(figsize=(W, H), facecolor='white'); ax = fig.add_axes([0.385, 0.13, 0.575, 0.66])
top = max(r[2] for r in rows)*1.1; n = len(rows); ax.set_xlim(0, top); ax.set_ylim(n-0.5, -0.5)
px = top/(W*0.575*96); py = n/(H*0.66*96); hh = 10*py; rx, ry = 4*px, 4*py      # 20 px bars with 4 px round ends
for i, (name, sub, v, us) in enumerate(rows):
    k = Path; p = [(0, i-hh), (v-rx, i-hh), (v, i-hh), (v, i-hh+ry), (v, i+hh-ry), (v, i+hh), (v-rx, i+hh), (0, i+hh), (0, i-hh)]
    ax.add_patch(PathPatch(k(p, [k.MOVETO, k.LINETO, k.CURVE3, k.CURVE3, k.LINETO, k.CURVE3, k.CURVE3, k.LINETO, k.CLOSEPOLY]), fc=BLUE if us else GRAY, lw=0, zorder=3))
    ax.text(v+6*px, i, f'{v:.0f}', va='center', color=INK, zorder=4)
    ax.text(-10*px, i-7.5*py, name, ha='right', va='center', color=INK, weight='bold')
    ax.text(-10*px, i+8*py, sub, ha='right', va='center', color=INK2, fontsize=8.5)
ax.set_yticks([]); ax.xaxis.grid(True, color=LINE, lw=0.8); ax.set_axisbelow(True); ax.tick_params(length=0, colors=INK2)
for s in ('top', 'right', 'bottom'): ax.spines[s].set_visible(False)
ax.spines['left'].set_color(BASE); ax.set_xlabel('ns/day, higher is better', color=INK2)
fig.text(0.02, 0.93, 'Rhodopsin on one A100: ' + 'all codes, closest and best setups', fontsize=13, weight='bold', color=INK, va='center')
fig.text(0.02, 0.86, ('256,000 atoms (2 x 2 x 2)' if BIG else '32,000 atoms') + ', CHARMM, NPT, 2 fs. Thermostats, barostats and PME accuracy still differ between codes.', fontsize=9, color=INK2, va='center')
fig.savefig(sys.argv[1], dpi=200); print(*(f'{r[0]}: {r[2]:.1f}' for r in rows), sep='\n')
