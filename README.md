## 1D Toy nested sampling code

This is a very fast C++ nested sampling implementation that can simulate a
system of particles in a 1D box under periodic boundary conditions. Several
nested sampling simulations can be run in parallel and replica exchange steps
can be performed to swap walkers between simulations.

Create build files via
```bash
cmake -S . -B build -D CMAKE_BUILD_TYPE=Debug
```

Navigate to build directory and execute make
```bash
cd build
make
```

The binary to run the parallel simulation can found under `/build/src/run`.
Arguments can be passed in an `argparse` fashion like:

```bash
run \
    --pressures "0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.,0.," \
    --n_walkers 100 \
    --n_iterations 10000 \
    --swap_every=100000 \
    > output.txt
```
