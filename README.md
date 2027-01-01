# LAMMPS bench/in.rhodo for GROMACS, NAMD and OpenMM

32,000 atoms, CHARMM force field. Atom order is the same in every code, so forces compare line by line.
Each code has two decks: `sp` (energies and forces, no constraints) and `npt` (the 100-step benchmark).

    cd lammps  && lmp -in in.rhodo.sp            ; mpirun -np 8 lmp -in in.rhodo
    cd gromacs && gmx grompp -f sp.mdp  -c rhodo.gro -p rhodo.top -o sp.tpr  && gmx mdrun -deffnm sp
                  gmx grompp -f npt.mdp -c rhodo.gro -p rhodo.top -o npt.tpr && gmx mdrun -deffnm npt
    cd namd    && namd3 +p8 sp.namd              ; namd3 +p8 npt.namd
    cd openmm  && python rhodo_openmm.py sp      ; python rhodo_openmm.py npt

For 256,000 atoms (the same system replicated 2 x 2 x 2), generate the decks with `python tools/replicate.py runs/bench/in256k 2`; see [below](#256k-atoms-2-x-2-x-2-replica-one-a100-npt-2-fs).

No binaries are included. [INSTALL.md](INSTALL.md) says how to download, build or pull each code.

## Speed on one A100 SXM (Polaris), NPT, 2 fs

### 256K atoms (2 x 2 x 2 replica), one A100, NPT, 2 fs

`python tools/replicate.py runs/bench/in256k 2` writes the LAMMPS data file (also read by OpenMM), the GROMACS and the NAMD inputs; atom order is that of LAMMPS `replicate`.
Means of two runs, one at a time, 20,000 steps (10,000 for LAMMPS); jobs 8142434 (`big256k.pbs`), 8142490 (`lammps256k.pbs`), 8142874 (`namd31_256k.pbs`, NAMD 3.1b1 `npt_gpu` and `tune_h`) and 8143011 (`namd31_256k_tuned.pbs`, `npt_gpu_tuned`).

| Code | Best setup | ns/day | Closest to the LAMMPS deck | ns/day |
|---|---|---:|---|---:|
| GROMACS 2026.4 | GPU update, v-rescale, 32 cores, pair list every 100 steps | 106.1 | CPU update, Nose-Hoover, 8 cores (32 cores: 82.1) | 66.7 |
| NAMD 3.1b1 | GPU-resident, Langevin, untuned (the best of three decks: `npt_gpu_tuned` 76.1, `tune_h` 74.0), 8 cores | 79.2 | same | 79.2 |
| OpenMM 8.5.2 | native switch, barostat every 100 steps, mixed | 41.2 | CHARMM switch, single | 33.5 |
| LAMMPS KOKKOS | `kk-integ`, cluster + async pair, skin 6 | 46.4 | 3 PRs 5375 + 5376 + 5377, same settings | 42.1 |
| LAMMPS KOKKOS | develop, best tuned (`nt`, skin 4; skin 2: 14.2, skin 6: 11.9) | 14.8 | | |

Step-0 energies of the NAMD run are 8x those of the 32K run term by term, which checks the replicated topology.

![Speed of all codes at 256K atoms, ns/day on one A100: GROMACS best 106, NAMD 3.1b1 79, GROMACS 67, LAMMPS kk-integ 46, LAMMPS 3 PRs 42, OpenMM best 41, OpenMM 33, LAMMPS develop 15](figures/speed_closest_256k.png)

Redraw with `python tools/plot_speed.py figures/speed_closest_256k.png runs/bench/out.8142434/summary.txt runs/bench/out.8142490/summary.txt runs/bench/out.8142874/summary.txt`.

### 32K atoms, one A100, NPT, 2 fs


| Code | Best setup | ns/day | Closest to the LAMMPS deck | ns/day |
|---|---|---:|---|---:|
| GROMACS 2026.4 | GPU update, v-rescale, 32 cores, pair list every 100 steps | 642 | CPU update, Nose-Hoover | 426 |
| OpenMM 8.5.2 | native switch, barostat every 100 steps, mixed (single: 297) | 299 | CHARMM switch, single | 257 |
| NAMD 3.1b1 | GPU-resident, `npt_gpu_tuned` (`twoAwayZ`, `DeviceMigration`), Langevin | 374 | GPU-resident, Langevin, untuned | 369 |
| LAMMPS KOKKOS | `kk-integ`: PRs 5375 + 5376 + 5377 + 3 later commits, cluster pair list, async pair, skin 6 (the three PRs only: 138) | 175 | develop, best tuned (`nt`, skin 6) | 58.6 |

NAMD 3.1b1 is the reconverse-CUDA build (job 8133504, `namd31.pbs`); NAMD 3.0.1 on the same decks gave 195 (`npt_gpu`), 248 (`npt_gpu_tuned`) and 298 (`tune_h`); 3.1b1 with `tune_h` gave 359, so `npt_gpu_tuned` is its best deck at 32K. At 256K, NAMD 3.0.1 gave 54.9 (`npt_gpu`) and 55.7 (`tune_h`).

Means of repeated runs (two; four for LAMMPS with the three PRs only), one at a time, pinned to cores next to the GPU. PME accuracy, thermostats and barostats differ between codes.
[`kk-integ`](https://github.com/ndtrung81/lammps/tree/kk-integ) is a LAMMPS branch ([how to build it](INSTALL.md#lammps)), and `nt` is `newton off neigh half neigh/thread on pair/team/size 256`; see [below](#measured-with-lammpspbs).

![Speed of all codes at 32K atoms, ns/day on one A100: GROMACS best 642, GROMACS 426, NAMD 3.1b1 best 374, NAMD 3.1b1 369, OpenMM best 299, OpenMM 257, LAMMPS kk-integ 175, LAMMPS with the three PRs 138, LAMMPS develop, best tuned, 59](figures/speed_closest.png)

The plot shows both columns (best and closest to the LAMMPS deck), plus LAMMPS with the three PRs and `kk-integ`. Redraw it (needs matplotlib) with
`python tools/plot_speed.py figures/speed_closest.png runs/bench/out.*/summary.txt`

### LAMMPS KOKKOS, 32K atoms, ns/day

From [lammps/lammps PR 5376](https://github.com/lammps/lammps/pull/5376): 1 MPI rank on one A100 SXM, single precision, the physics of `in.rhodo`.

| Build | Settings | skin 2 | skin 4 | skin 6 | Best vs best develop |
|---|---|---:|---:|---:|---:|
| develop `5328725a1a` | on | 41.9 | - | - | 0.72x |
| develop | best tuned | 53.5 | 58.0 | **58.6** | 1.00x |
| PR 5375 alone, neighbor list | nt | 60.9 | **63.4** | 61.5 | 1.08x |
| PR 5377 alone, PPPM | nt | 62.1 | 68.8 | **69.6** | 1.19x |
| PR 5376 alone, pair | cl | 74.3 | 81.7 | **84.3** | 1.44x |
| all three | cl | 92.3 | 104.3 | **108.4** | 1.85x |
| all three, with `69dce7ab13` | cl + `pair/async on` | - | - | **138.9** | **2.37x** |

* on: `newton on neigh half neigh/transpose on`; cl: on + `pair/compact cluster`
* nt: `newton off neigh half neigh/thread on pair/team/size 256`
* skin 2 uses `delay 5 every 1` as in `in.rhodo`; skin 4 and 6 use `delay 0 every 1`

The 138.9 run, with the build from [INSTALL.md](INSTALL.md#lammps):

    cd runs/bench/lammps && mpiexec -n 1 lmp -in in.rhodo.tune -v skin 6.0 -v delay 0 -v every 1 -v t 10000 \
      -k on g 1 -sf kk -pk kokkos newton on neigh half neigh/transpose on pair/compact cluster pair/async on

#### Measured with `lammps.pbs`

Means of repeated 10,000-step runs, ns/day (jobs 8114559 and 8119939). `on`, `nt` and `cl` as above.

| Build | Settings | 32K atoms | 256K atoms |
|---|---|---:|---:|
| develop `7e49c318cf` | on, skin 2 | 42.0 | 12.4 (one run) |
| develop | nt, skin 6 | 58.6 | - |
| develop | nt, skin 2 | - | 14.6 |
| PR 5375 alone | nt, skin 2 | 60.8 | 16.5 |
| PR 5375 alone | nt, skin 4 | 63.5 | - |
| PR 5375 alone | nt, skin 6 | 61.6 | - |
| PR 5375 alone | on, skin 2 | - | 13.5 (one run) |
| all three PRs | cl + `pair/async on`, skin 6 | 138.5 | 42.4 |
| `kk-integ` `aa020c5800` | cl + `pair/async on`, skin 6 | **175.3** | **46.8** |

* 256K atoms is `data.rhodo` replicated 2 x 2 x 2; `nt` uses `pair/team/size 128` there. The later [256K runs](#256k-atoms-2-x-2-x-2-replica-one-a100-npt-2-fs) (jobs 8142434 and 8142490) also measured develop with skin 4 and 6.
* `kk-integ` adds to the three PRs: `3d1893392d` (virial-only cluster kernel), `b860895ddb` (PPPM on one rank without grid
  communication, batched FFT) and `aa020c5800` (global energies and virials collected once per step).
* The `kk-integ` library was built just before `aa020c5800` was committed, so its logs say `gb860895ddb-modified`.
  By file times, its sources are those of the commit.
* `qsub lammps.pbs` runs all rows but the last; `qsub -v ROWS=kki lammps.pbs` compares the last two.

### Logs and scripts

* `runs/bench/*.pbs` job scripts, `runs/bench/out.<jobid>` logs. Every repeated timing: `python tools/summarize.py runs/bench/out.*/summary.txt`
* `big256k.pbs` (GROMACS, OpenMM, NAMD) and `lammps256k.pbs` (LAMMPS) are the 256K jobs; `runs/bench/in256k/` (generated, not committed) and `runs/bench/namd256k/` hold their inputs.
  Their GROMACS `.tpr` files are made inside the job. 256K run names start with `256k_` (GROMACS, OpenMM, NAMD) or `lmp_256k_` (LAMMPS).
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

## How to run the benchmark on a HPC cluster

The numbers were produced on the ALCF Polaris cluster. The login node does not have GPUs. The compute nodes have 4x A100 SXM GPUs and 64 vCPUs (with hyperthreading turned on), 32 MPI ranks on 32 CPU cores is often giving better performance than the full 64 cores.

- Submit jobs to the compute nodes using PBS.
- Limit the walltime for each job within 30 minutes
- Ensure core affinity for the GPU binding

Logs contain cluster paths, node names and a user name. `data.rhodo` and `in.rhodo` come from the LAMMPS distribution (GPL-2.0). The MIT license of this repo only covers my own files.
