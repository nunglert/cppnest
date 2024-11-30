#!/usr/bin/bash
../src/run_jagla_replicas \
    --working_dir "." \
    --n_atoms 8 \
    --n_walkers 100 \
    --n_iterations 1000000 \
    --walklength 250 \
    --n_parallel 2 \
    --pressures 0.1,0.2 \
    --shear_ncalls 0 \
    --stretch_ncalls 0