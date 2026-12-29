# LAMMPS bench/in.rhodo for GROMACS, NAMD and OpenMM

32,000 atoms, CHARMM force field. Atom order is the same in every code, so forces compare line by line.
Each code has two decks: `sp` (energies and forces, no constraints) and `npt` (the 100-step benchmark).

    cd lammps  && lmp -in in.rhodo.sp            ; mpirun -np 8 lmp -in in.rhodo
    cd gromacs && gmx grompp -f sp.mdp  -c rhodo.gro -p rhodo.top -o sp.tpr  && gmx mdrun -deffnm sp
                  gmx grompp -f npt.mdp -c rhodo.gro -p rhodo.top -o npt.tpr && gmx mdrun -deffnm npt
    cd namd    && namd3 +p8 sp.namd              ; namd3 +p8 npt.namd
    cd openmm  && python rhodo_openmm.py sp      ; python rhodo_openmm.py npt

No binaries are included. [INSTALL.md](INSTALL.md) says how to download, build or pull each code.

## Speed on one A100 SXM (Polaris), NPT, 2 fs

| Code | Best setup | ns/day | Closest to the LAMMPS deck | ns/day |
|---|---|---:|---|---:|
| GROMACS 2026.4 | GPU update, v-rescale, 32 cores, pair list every 100 steps | 642 | CPU update, Nose-Hoover | 426 |
| OpenMM 8.5.2 | native switch, barostat every 100 steps, mixed (single: 297) | 299 | CHARMM switch, single | 257 |
| NAMD 3.0.1 | GPU-resident, stochastic rescaling, `tune_h` | 298 | GPU-resident, Langevin, untuned | 194 |

Means of two runs, one at a time, pinned to cores next to the GPU. PME accuracy, thermostats and barostats differ between codes.
The LAMMPS KOKKOS numbers used in the report (138.9 and 58.6 ns/day) are quoted from lammps/lammps PR 5376, not measured here.

* `runs/bench/*.pbs` job scripts, `runs/bench/out.<jobid>` logs. Every repeated timing: `python tools/summarize.py runs/bench/out.*/summary.txt`
* Job 8098658 has no GROMACS result: GROMACS refuses Nose-Hoover with GPU update. Job 8098728 is the corrected rerun, 8098803 the tuning.
* `runs/bench/report/report.html` is the full report; rebuild it with `python runs/bench/report/build.py report.html runs/bench/out.*/summary.txt`
* Before resubmitting `gmx.pbs` or `tune.pbs`, make the run inputs: in `runs/bench/gmx`, for d in `npt_gpu` and `npt_vr`,
  `gmx_mpi grompp -f $d.mdp -c ../../../gromacs/rhodo.gro -p ../../../gromacs/rhodo.top -o $d.tpr`

Force comparison (double-precision GROMACS, `gmx_d`, is needed to reach the numbers below):

    echo 0 | gmx traj -f sp.trr -s sp.tpr -of forces.xvg -fp
    python tools/compare.py lammps/forces_1e-7.dump gromacs/forces.xvg openmm/forces_openmm.npy namd/sp.force

## Results on the data.rhodo coordinates (kcal/mol)

Run with LAMMPS 22 Jul 2025, GROMACS 2026.3 (double), OpenMM 8.6.1 (Reference platform).
**NAMD itself was not run for this force check** (it was for the timings). The "NAMD files" column is `rhodo.psf` + `rhodo.prm`
read by ParmEd and evaluated in OpenMM with the CHARMM switch and the PSF exclusions. It tests the files, not `*.namd`.

| Term | LAMMPS | GROMACS | OpenMM | NAMD files |
|---|---|---|---|---|
| Bond | 2538.0032 | 2538.0032 | 2538.0032 | 2538.0032 |
| Angle + Urey-Bradley | 10921.3750 | 10921.3750 | 10921.3750 | 10921.3750 |
| Dihedral | 5211.7865 | 5211.7865 | 5211.7865 | 5211.7865 |
| Improper | 213.5116 | 213.5116 | 213.5116 | 213.5116 |
| Total potential | -46803.834 | -46790.752 | -46803.901 | -46803.901 |

Forces against LAMMPS at PPPM 1e-7 (RMS force component 14.35 kcal/mol/A):

| | RMSD | Relative | Largest atom difference |
|---|---|---|---|
| GROMACS | 8.5e-4 | 5.9e-5 | 0.084 |
| OpenMM, CHARMM switch | 6.9e-4 | 4.8e-5 | 0.086 |
| OpenMM, native switch | 8.5e-4 | 5.9e-5 | 0.084 |
| NAMD files | 6.9e-4 | 4.8e-5 | 0.086 |
| LAMMPS at the benchmark's own PPPM 1e-4 | 1.3e-2 | 8.9e-4 | 0.203 |

## Where the codes differ

* **Bonded forms: none.** Only conventions change: GROMACS and OpenMM use k/2, LAMMPS and NAMD use K.
* **Impropers in LAMMPS.** `improper_harmonic` caps 1/sin(chi) when |sin(chi)| < 0.001. Eleven impropers are that flat here
  and give the largest force differences. Without their 44 atoms, OpenMM matches to 1.8e-5 RMSD and 2.5e-4 maximum.
* **LJ switch, 8 to 10 A.** LAMMPS and NAMD use the CHARMM function. GROMACS has only its quintic one: total LJ is
  13.1 kcal/mol (0.6%) higher, with force differences up to 0.009. OpenMM can do either (`--switch`).
* **1-4 pairs.** Eight pairs around the palmitoyl links have no dihedral, so LAMMPS excludes them fully. This is kept through
  the pair list (GROMACS), exceptions (OpenMM) and explicit `!NNB` exclusions (NAMD). Do not regenerate the PSF without them.
* **data.rhodo quirk.** Two sodium ions carry +0.5, which neutralises the box. Kept (`NA_half` in the topology).
* **PME/PPPM.** `sp` decks are tight. `npt` decks use each code's usual ~1 A grid, not an error-matched one.

## NPT: equivalent, not identical

All: 2 fs, X-H bonds and water rigid, 300 K, P = 0 along z, x and y fixed. Trajectories will diverge.

| | Thermostat | Barostat |
|---|---|---|
| LAMMPS | Nose-Hoover, 100 fs | MTK, 1000 fs |
| GROMACS | Nose-Hoover, tau-t = 0.628 ps (2 pi x 100 fs) | C-rescale (MTTK does not allow constraints) |
| NAMD | Langevin, 1/ps | Langevin piston, period 6283 fs |
| OpenMM | Langevin, 1/ps | Monte Carlo, z only |

GROMACS uses `md-vv`, which keeps LAMMPS's on-step temperature but has no GPU update; `npt.mdp` says what to change for GPU runs.
OpenMM reports half-step kinetic energy, which reads about 2% hotter for the same state.

`tools/convert.py` rebuilds the GROMACS and NAMD files: `python tools/convert.py lammps/data.rhodo gromacs namd`

## How to run the benchmark on this cluster

This is the Polaris cluster. The login node does not have GPUs. The compute nodes have 4x A100 SXM GPUs and 64 vCPUs (with hyperthreading turned on), 32 MPI ranks on 32 CPU cores is often giving better performance than the full 64 cores.

- Submit jobs to the compute nodes using PBS.
- Always ask before each job submission
- Use the account `LASSCF_gpudev` for the jobs
- Limit the walltime for each job within 30 minutes
- Ensure core affinity for the GPU binding
- Skip LAMMPS benchmark runs for now.

Logs contain cluster paths, node names and a user name. `data.rhodo` and `in.rhodo` come from the LAMMPS distribution (GPL-2.0).
