*cppnest* is a fast C++ implementation for materials nested sampling (NS) simulations. Some of the core logic is adapted from the [*pymatnest*](https://github.com/libAtoms/pymatnest) python package [1-4]. 
In particular it implements the replica-exchange nested sampling (RENS) technique [5]. Currently supported are only Lennard-Jones and Jagla pair potentials, but there is in principle a straightforward interface for implementing also custom interatomic potentials in C++.
I initially planned to also construct an interface to LAMMPS, but due to limited time for this project could not manage to properly implement it. 

The code follows a hybrid parallelization approach, where each individual NS simulation is executed on one MPI process and the internal NS parallelization is handled via OpenMP. In principle, this removes any need for interprocess communication for independent NS runs. Only for runs coupled via replica-exchange, MPI communication is required.

DISCLAIMER: I'm not an experienced C++ developer, so I don't guarantee any of the code is working/designed perfectly.

# Installation

## Prerequisites

- C++17 compiler (e.g. GCC >= 8)
- CMake >= 3.12
- MPI (e.g. OpenMPI)
- OpenMP
- Eigen (bundled in `include/eigen`)
- argparse (bundled in `include/argparse`)

Optional:
- LAMMPS (for the LAMMPS potential interface, disabled by default and currently not functional!)

## Building

```bash
mkdir build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
make -j$(nproc)
```

To enable LAMMPS support:
```bash
cmake .. -DCMAKE_BUILD_TYPE=Release -DUSE_LAMMPS=ON -DLAMMPS_DIR=/path/to/lammps/build
```

Binaries are built in `build/src/`:
- `run_jagla` -- single-replica nested sampling (Jagla/LJ potentials)
- `run_jagla_replicas_MPI` -- replica-exchange nested sampling via MPI
- `run_rejection_replicas_MPI` -- rejection-based replica-exchange NS for the toy model

# Testing

## Unit tests

```bash
cd build
make test
ctest
```

## Smoke tests

Bash scripts in `test/smoke/` exercise the main binaries with minimal parameters. After compilation enter these commands in the root directory:
```bash
# Local (non-MPI) binaries
bash test/smoke/test_local.sh build/src

# MPI binaries (run on a node with MPI available)
bash test/smoke/test_mpi.sh build/src 2
```

# How to cite

If you use *cppnest* please cite 

```
@article{unglert_replica_2025,
    title = {Replica {Exchange} {Nested} {Sampling}},
    volume = {21},
    url = {https://doi.org/10.1021/acs.jctc.5c00588},
    doi = {10.1021/acs.jctc.5c00588},
    number = {15},
    journal = {J. Chem. Theory Comput.},
    author = {Unglert, N. and Pártay, L. B. and Madsen, G. K. H.},
    year = {2025},
    pages = {7304--7319},
}
```

# License

This project is licensed under the [MIT License](LICENSE).

Third-party libraries bundled in `include/` (Eigen, argparse) retain their original licenses. See [THIRD_PARTY_LICENSES](THIRD_PARTY_LICENSES) for details.

# References

[1] L.B. Partay, A.P. Bartok, G. Csanyi, Efficient Sampling of Atomic Configurational Spaces, J. Phys. Chem. B (2010), 114, 10502–10512, https://pubs.acs.org/doi/abs/10.1021/jp1012973

[2] R.J.N. Baldock, L.B. Partay, A.P. Bartok, M.C. Payne, G. Csanyi, Determining pressure-temperature phase diagrams of materials, Phys. Rev. B (2016), 93, 174108, https://journals.aps.org/prb/abstract/10.1103/PhysRevB.93.174108

[3] R.J.N. Baldock, N. Bernstein, K. M. Salerno, L.B. Partay, G. Csanyi, Constant-pressure nested sampling with atomistic dynamics, Phys. Rev. E (2017), 96, 043311, https://link.aps.org/doi/10.1103/PhysRevE.96.043311

[4] L.B. Partay, G. Csanyi and N. Bernstein Nested sampling for materials, Eur. Phys. J. B (2021) 94, 159, https://link.springer.com/article/10.1140/epjb/s10051-021-00172-1

[5] Unglert, N.; Pártay, L. B.; Madsen, G. K. H. Replica Exchange Nested Sampling. J. Chem. Theory Comput. 2025, 21 (15), 7304–7319. https://doi.org/10.1021/acs.jctc.5c00588.
