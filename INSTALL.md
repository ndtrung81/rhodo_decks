# Getting the codes

This repository ships **no binaries**. The job scripts in `runs/bench` expect the codes next to the repository:

    parent/
      rhodo_decks/            this repository
      gromacs/install/        GROMACS, bin/gmx_mpi
      namd-3.0.1/namd3
      openmm-8.5/             Python virtual environment

| Code | Version used here | Download | Source | Container |
|---|---|---|---|---|
| OpenMM | 8.5.2, CUDA 12 wheel | pip | github.com/openmm/openmm | none used; build one from pip |
| GROMACS | 2026.4, commit `6c69f720aa` | source only | gitlab.com/gromacs/gromacs | `nvcr.io/hpc/gromacs:2023.2` |
| NAMD | 3.0.1, Linux-x86_64-netlrts-smp-CUDA | registration | registration | `nvcr.io/hpc/namd:3.0.1` |
| LAMMPS | KOKKOS: `kk-integ` `aa020c5800` (175 ns/day), `develop` + PRs 5375, 5376, 5377 (138), `develop` `7e49c318cf` (58.6, best tuned) | source only | github.com/lammps/lammps and github.com/ndtrung81/lammps (`kk-integ`), see [below](#lammps) | `nvcr.io/hpc/lammps:patch_15Jun2023` |

The container tags were present on NVIDIA's registry on 29 December 2026. **None of the containers were run for these
results**, and the GROMACS and LAMMPS ones are much older than the versions compared here, so expect other speeds.

## OpenMM

    python3 -m venv openmm-8.5 && openmm-8.5/bin/pip install "openmm[cuda12]==8.5.2" numpy
    openmm-8.5/bin/python -m openmm.testInstallation          # on a GPU node

## GROMACS

    git clone https://github.com/gromacs/gromacs.git && cd gromacs && git checkout 6c69f720aa && mkdir build && cd build
    module use /soft/modulefiles; module load spack-pe-base cmake          # these three lines are for Polaris
    module swap PrgEnv-nvidia PrgEnv-gnu; module load cuda/13.0
    GTL="-L${CRAY_MPICH_ROOTDIR}/gtl/lib -Wl,-rpath,${CRAY_MPICH_ROOTDIR}/gtl/lib -lmpi_gtl_cuda"
    cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=$(which mpicc) -DCMAKE_CXX_COMPILER=$(which mpicxx) \
      -DGMX_MPI=ON -DGMX_GPU=CUDA -DCMAKE_CUDA_ARCHITECTURES=80 -DGMX_SIMD=AVX2_256 -DGMX_BUILD_OWN_FFTW=ON \
      -DCMAKE_EXE_LINKER_FLAGS="$GTL" -DCMAKE_SHARED_LINKER_FLAGS="$GTL" -DCMAKE_INSTALL_PREFIX=$PWD/../install
    make -j4 install          # -j16 on a compute node; login nodes allow 8 cores and 8 GB per user

The force comparison also needs a double-precision CPU build: `-DGMX_DOUBLE=ON -DGMX_GPU=OFF`.

## NAMD

Register and download the 3.0.1 `Linux-x86_64-netlrts-smp-CUDA` build from <https://www.ks.uiuc.edu/Research/namd/>, then unpack it as
`namd-3.0.1`. The licence does not allow it to be redistributed here. The source is on the same page; follow its `notes.txt`.

## LAMMPS

Both fast LAMMPS builds start from three pull requests that are not in `develop` (all closed, to be reopened, on 29 December 2026):

| PR | What it does | Head |
|---|---|---|
| [5375](https://github.com/lammps/lammps/pull/5375) | faster KOKKOS neighbor list builds for molecular systems | `7dcd49e816` |
| [5376](https://github.com/lammps/lammps/pull/5376) | `pair/compact`, `pair/compact cluster` and `pair/async` for coul/long pair styles | `7a3a0eb313` |
| [5377](https://github.com/lammps/lammps/pull/5377) | fewer fences and atomics in `pppm/kk` | `478fac0072` |

Get the source and merge them. These heads merge without conflicts:

    git clone https://github.com/lammps/lammps.git lammps-3prs && cd lammps-3prs
    git fetch origin pull/5375/head:pr5375 pull/5376/head:pr5376 pull/5377/head:pr5377
    git checkout -b rhodo-3prs 7a3a0eb313 && git merge --no-edit 7dcd49e816 && git merge --no-edit 478fac0072

This gives the 138 ns/day build. The fastest one, 175 ns/day, is the branch [`kk-integ`](https://github.com/ndtrung81/lammps/tree/kk-integ) at `aa020c5800`: the same three pull requests
plus three commits.

| Commit | What it does |
|---|---|
| `3d1893392d` | branch-free switching function, virial-only cluster kernel for `lj/charmm/coul/long/kk` |
| `b860895ddb` | `pppm/kk` on one MPI rank: no grid communication, one batched FFT for the three gradients |
| `aa020c5800` | global energies, virials and error flags collected once per step |

Get it from the fork, instead of the clone and merge above:

    git clone -b kk-integ https://github.com/ndtrung81/lammps.git lammps-kkinteg && cd lammps-kkinteg
    git checkout aa020c5800          # the commit timed here

The build below is the same for both, apart from the directory name.

Build on a **compute node**. A Polaris login node allows 8 cores and 8 GB per user, too little for KOKKOS with CUDA.

    qsub -I -A LASSCF_gpudev -q debug -l select=1:system=polaris -l walltime=0:30:00 -l filesystems=home:grand
    cd /path/to/lammps-3prs
    module use /soft/modulefiles; module load spack-pe-base cmake
    module swap PrgEnv-nvidia PrgEnv-gnu; module load cuda/13.0
    GTL="-L${CRAY_MPICH_ROOTDIR}/gtl/lib -Wl,-rpath,${CRAY_MPICH_ROOTDIR}/gtl/lib -lmpi_gtl_cuda"
    cmake -S cmake -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=$(which mpicxx) \
      -DBUILD_MPI=on -DBUILD_OMP=on -DBUILD_SHARED_LIBS=on \
      -DPKG_KOKKOS=on -DPKG_KSPACE=on -DPKG_MOLECULE=on -DPKG_RIGID=on \
      -DKokkos_ENABLE_CUDA=yes -DKokkos_ENABLE_OPENMP=yes -DKokkos_ARCH_AMPERE80=on \
      -DKOKKOS_PREC=single -DFFT_SINGLE=on -DFFT_KOKKOS=CUFFT \
      -DCMAKE_EXE_LINKER_FLAGS="$GTL" -DCMAKE_SHARED_LINKER_FLAGS="$GTL"
    cmake --build build -j 32          # makes build/lmp and build/liblammps.so

`PKG_RIGID` provides `fix shake`; `KOKKOS_PREC=single` and `FFT_KOKKOS=CUFFT` match the builds behind the numbers here.
The merge and the `cmake` step were tested on Polaris; this exact merge has not been compiled yet. The 138 ns/day measured here
(138.9 in PR 5376) came from an earlier merge of the same branches, without the newer `develop` changes that the head of PR 5377 brings in.
The `kk-integ` library was built just before `aa020c5800` was committed, so its logs say `gb860895ddb-modified`.

For plain `develop`, skip the `fetch` and `merge` lines; the `pair/compact` and `pair/async` options are then not available.

## Running containers

    apptainer pull namd.sif docker://nvcr.io/hpc/namd:3.0.1
    cd rhodo_decks/namd && apptainer run --nv ../../namd.sif namd3 +p1 +devices 0 npt.namd

`--nv` passes the GPU through. With Docker use `docker run --gpus all -v $PWD:/work -w /work IMAGE ...`.
