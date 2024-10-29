#!/usr/bin/bash
../src/run_jagla \
    --n_atoms 64 \
    --n_walkers 1000 \
    --n_iterations 1000000 \
    --walklength 2500 \
    --n_parallel 50 \
    --pressure 0.2 \
    --shear_ncalls 0 \
    --stretch_ncalls 0 