#!/usr/bin/env python3
"""Build report.html from benchmark summaries. Usage: build.py out.html summary.txt [summary.txt ...]"""
import re, sys, html
from collections import defaultdict
runs = defaultdict(list)
for f in sys.argv[2:]:
    for l in open(f):
        m = re.match(r'(omm_\w+?|namd_\w+?|gmx_\w+?|lmp_\w+?)_r\d+ ', l)
        v = re.search(r'= ([\d.]+) ns/day|averaging ([\d.]+) ns/day|Performance:\s+([\d.]+)|^\w+_r\d+ ([\d.]+)(?: T=|$)', l)
        if m and v: runs[m[1]].append(float(next(x for x in v.groups() if x)))
def best(prefix): return max(((sum(v)/len(v), k) for k, v in runs.items() if k.startswith(prefix)), default=None)
cores = lambda k: re.search(r'_c(\d+)', k)[1]
rows = []
def add(code, setting, key, note):
    v = runs[key]; rows.append((code, setting, sum(v)/len(v), ' / '.join(f'{x:.1f}' for x in v), note))
add('OpenMM 8.5.2', 'native LJ switch, mixed precision', 'omm_n100mix', 'Measured here. Quintic LJ switch, as in GROMACS; volume move every 100 steps.')
add('OpenMM 8.5.2', 'native LJ switch, single precision', 'omm_n100', 'Measured here. Quintic LJ switch, as in GROMACS; volume move every 100 steps.')
add('OpenMM 8.5.2', 'CHARMM LJ switch, single precision', 'omm_c100', 'Measured here. Same LJ switch as LAMMPS and NAMD; volume move every 100 steps.')
add('NAMD 3.0.1', 'GPU-resident, tuned, stochastic rescaling', 'namd_h', 'Measured here. margin 2, twoAwayZ and GPUAtomMigration on, stochastic velocity rescaling. 1 core.')
for p, s, n in (('namd_npt_gpu_tuned', 'GPU-resident, Langevin, first tuning', 'Measured here. twoAwayZ on; DeviceMigration on, which NAMD labels experimental.'),
                ('namd_npt_gpu_c', 'GPU-resident, default', 'Measured here.')):
    k = best(p)[1]; add('NAMD 3.0.1', f'{s}, {cores(k)} core' + 's'*(cores(k) != '1'), k, n)
for p, s in (('gmx_npt_vr', 'GPU update, v-rescale'), ('gmx_npt_gpu', 'CPU update, Nose-Hoover')):
    b = best(p)
    if b: add('GROMACS 2026.4-dev', f'{s}, {cores(b[1])} cores', b[1], ('Measured here. Best of ten setups; pair list rebuilt every 100 steps.' if 'vr' in p else 'Measured here. Keeps the thermostat type LAMMPS uses.'))
add('LAMMPS KOKKOS', 'kk-integ: three PRs + 3 later commits', 'lmp_32k_kki_cla_s6', 'Measured here. Branch kk-integ of github.com/ndtrung81/lammps, aa020c5800: cluster pair list, async pair, skin 6.')
add('LAMMPS KOKKOS', 'with PRs 5375, 5376, 5377', 'lmp_32k_all_cla_s6', 'Measured here. Cluster pair list, async pair, skin 6. PR 5376 reports 138.9.')
add('LAMMPS KOKKOS', 'develop, best tuned', 'lmp_32k_dev_nt_s6', 'Measured here. Unmodified develop with the best settings found in PR 5376, skin 6. PR 5376 reports 58.6.')
rows.sort(key=lambda r: -r[2]); top = 300 if rows[0][2] <= 300 else -(-rows[0][2]//100)*100
e = html.escape; ma = lambda v: v*1e6/2/86400*32000/1e6
hasg = any(k.startswith('gmx') for k in runs)
bars = ''.join(f'<div class="row" tabindex="0"><div class="lab"><b>{e(c)}</b><span>{e(s)}</span></div><div class="track"><div class="bar" style="width:{v/top*88:.2f}%"></div>'
  f'<span class="val">{v:.0f}</span></div><div class="tip" role="tooltip"><b>{v:.1f} ns/day</b> &middot; {ma(v):.1f} M atom-steps/s<br>{e(n)}</div></div>' for c, s, v, r, n in rows)
if not hasg: bars += '<div class="row"><div class="lab"><b>GROMACS 2026.4-dev</b><span>corrected deck ready, not run</span></div><div class="track"><span class="val none">Not measured yet</span></div></div>'
table = ''.join(f'<tr><td>{e(c)}</td><td>{e(s)}</td><td class="n">{v:.1f}</td><td class="n">{ma(v):.1f}</td><td class="n">{r}</td><td>{e(n)}</td></tr>' for c, s, v, r, n in rows)
b = rows[0]
gm = '' if hasg else '<p><b>GROMACS has no result yet.</b> Its first runs stopped at startup because GROMACS cannot do the update step on the GPU with a Nose-Hoover thermostat. The corrected deck uses v-rescale.</p>'
gt = '' if not hasg else '<h2>GROMACS settings tried</h2><table><thead><tr><th>Update step</th><th class="n">CPU cores</th><th class="n">Pair-list interval</th><th class="n">ns/day</th><th class="n">Each run</th></tr></thead><tbody>' + ''.join(
  '<tr><td>{}</td><td class="n">{}</td><td class="n">{}</td><td class="n">{:.1f}</td><td class="n">{}</td></tr>'.format('GPU, v-rescale' if 'ugpu' in k else 'CPU, Nose-Hoover', cores(k), {'0':'automatic (50)'}.get(k.split('_l')[1], k.split('_l')[1]), sum(v)/len(v), ' / '.join(f'{x:.1f}' for x in v))
  for k, v in sorted(runs.items(), key=lambda t: -sum(t[1])/len(t[1])) if k.startswith('gmx')) + '</tbody></table>'
npe = lambda k: f"{sum(runs[k])/len(runs[k]):.1f}"
pe = ('<p>GPU-resident NAMD was run with 1 and 8 worker threads (PEs) in one process, plus NAMD\'s communication thread on its own core. '
      'The count made almost no difference, because nearly all the work is on the GPU.</p><table><thead><tr><th>Setting</th><th class="n">1 PE, ns/day</th><th class="n">8 PEs, ns/day</th></tr></thead><tbody>'
      f'<tr><td>Default</td><td class="n">{npe("namd_npt_gpu_c1")}</td><td class="n">{npe("namd_npt_gpu_c8")}</td></tr>'
      f'<tr><td>First tuning</td><td class="n">{npe("namd_npt_gpu_tuned_c1")}</td><td class="n">{npe("namd_npt_gpu_tuned_c8")}</td></tr></tbody></table>')
open(sys.argv[1], 'w').write(f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Rhodopsin on one A100: MD code comparison</title><style>
:root{{color-scheme:light dark;--page:#f9f9f9;--s:#fff;--ink:#191919;--ink2:#666;--line:#e7e7e7;--base:#c2c2c2;--c:#257de0}}
@media(prefers-color-scheme:dark){{:root{{--page:#0b0b0b;--s:#191919;--ink:#efefef;--ink2:#9c9c9c;--line:#303030;--base:#474747;--c:#338ced}}}}
*{{box-sizing:border-box}}body{{margin:0;background:var(--page);color:var(--ink);font:16px/1.55 system-ui,sans-serif}}
main{{max-width:900px;margin:auto;padding:40px 20px 64px}}h1{{font-size:28px;line-height:1.25;margin:0 0 8px}}h2{{font-size:19px;margin:36px 0 8px}}
.sub{{color:var(--ink2);margin:0 0 24px}}.card{{background:var(--s);border:1px solid var(--line);border-radius:8px;padding:20px}}
.card h2{{margin:0}}.row{{position:relative;display:grid;grid-template-columns:250px 1fr;gap:12px;align-items:center;min-height:48px;outline:0}}
.lab b,.lab span{{display:block;line-height:1.3;font-size:14px}}.lab span{{color:var(--ink2);font-size:13px}}
.track{{display:flex;align-items:center;gap:8px;height:48px;border-left:1px solid var(--base)}}.bar{{height:20px;background:var(--c);border-radius:0 4px 4px 0;flex:none}}
.row:hover .bar,.row:focus .bar{{filter:brightness(1.12)}}.val{{font-size:14px;font-variant-numeric:tabular-nums}}.none{{color:var(--ink2);padding-left:8px}}
.tip{{display:none;position:absolute;z-index:2;left:262px;top:42px;max-width:min(360px,70vw);background:var(--s);border:1px solid var(--base);border-radius:6px;padding:8px 10px;font-size:13px;box-shadow:0 4px 14px #0003;pointer-events:none}}
.row:hover .tip,.row:focus .tip{{display:block}}.scroll{{overflow-x:auto}}table{{border-collapse:collapse;width:100%;font-size:14px}}
th,td{{text-align:left;padding:8px 12px 8px 0;border-bottom:1px solid var(--line);vertical-align:top}}th{{color:var(--ink2);font-weight:600}}.n{{text-align:right;white-space:nowrap;font-variant-numeric:tabular-nums}}
li{{margin:6px 0}}a{{color:inherit}}@media(max-width:600px){{.row{{grid-template-columns:135px 1fr}}.tip{{left:20px}}}}
</style></head><body><main>
<h1>Rhodopsin on one A100: {e(b[0])} is fastest at {b[2]:.0f}&nbsp;ns/day</h1>
<p class="sub">LAMMPS rhodopsin benchmark, 32,000 atoms, CHARMM force field, 2 fs steps, 10 &Aring; cutoff, PME or PPPM every step, constant pressure along z. 28 to 30 December 2026.</p>
<section class="card"><h2>Speed on a single GPU</h2><p class="sub" style="margin-bottom:8px">ns/day, higher is better. All values were measured for this comparison.</p>{bars}</section>
<h2>All values</h2><div class="scroll"><table><thead><tr><th>Code</th><th>Setting</th><th class="n">ns/day</th><th class="n">M atom-steps/s</th><th class="n">Each run</th><th>Notes</th></tr></thead><tbody>{table}</tbody></table></div>
{gm}
<h2>How the runs were done</h2><ul>
<li><b>Hardware:</b> Polaris compute node, one NVIDIA A100-SXM4-40GB, AMD EPYC 7543P (32 cores), driver 580.65.06.</li>
<li><b>Timing:</b> two runs per setup (four for LAMMPS with the three PRs), one at a time, pinned to the CPU cores nearest the GPU. NAMD ran 100,000 steps; OpenMM ran 80,000 after a 2,000-step warm-up. GROMACS ran 150,000 steps and timed the second half. LAMMPS ran 10,000. Table values are means of the runs.</li>
<li><b>Energy check:</b> OpenMM on CUDA gives a total potential energy of &minus;46,803.83 kcal/mol, against &minus;46,803.83 from the LAMMPS reference. NAMD starts at &minus;46,805.5 with its production PME grid.</li>
<li><b>LAMMPS:</b> one MPI rank, jobs 8114559 and 8119939. The settings come from <a href="https://github.com/lammps/lammps/pull/5376">lammps/lammps pull request 5376</a>, and the reruns agree with its values within 1%. The <a href="https://github.com/ndtrung81/lammps/tree/kk-integ">kk-integ branch</a> adds three commits to the three pull requests. Its library was built just before the last one was committed, so its logs say gb860895ddb-modified.</li></ul>
<h2>Read this before comparing</h2><ul>
<li><b>PME accuracy is not matched.</b> Each code uses its usual grid of about 1 &Aring;, or for LAMMPS a grid chosen for 1e-4 accuracy.</li>
<li><b>Thermostats and barostats differ:</b> Nose-Hoover in LAMMPS, Langevin in OpenMM, stochastic velocity rescaling in the fastest NAMD and GROMACS setups. GROMACS cannot update on the GPU with Nose-Hoover. Each code also uses its own barostat.</li>
<li><b>Tuning effort differs.</b> The LAMMPS result comes from a sweep of settings; GROMACS was run with ten fully-on-GPU setups and tunes its PME grid itself; NAMD had eight tuned variants and OpenMM eight, each screened once before the best were repeated.</li>
<li><b>Precision differs,</b> as listed below. NAMD does more of its work in double precision than OpenMM does in single mode.</li></ul>
<h2>Precision</h2><div class="scroll"><table><thead><tr><th>Code</th><th>Mode</th><th>What that means</th></tr></thead><tbody>
<tr><td>OpenMM</td><td>single (CUDA default) and mixed</td><td>Forces in single precision, summed in 64-bit fixed point. Mixed mode integrates in double precision; the two ran at the same speed within the run-to-run spread.</td></tr>
<tr><td>NAMD</td><td>mixed (built in)</td><td>Short-range and PME forces mostly in single precision; positions, velocities and integration in double. There is no fully single-precision mode.</td></tr>
<tr><td>GROMACS</td><td>mixed (standard build)</td><td>Mostly single precision, with double for a few sensitive sums.</td></tr>
<tr><td>LAMMPS KOKKOS</td><td>single</td><td>Built with KOKKOS_PREC=single and single-precision FFTs. KOKKOS can also be built in mixed or double precision.</td></tr></tbody></table></div>
{gt}<h2>NAMD CPU cores</h2>{pe}
</main></body></html>''')
