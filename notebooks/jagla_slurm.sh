#!/bin/sh
#SBATCH --job-name=j   # Job name
#SBATCH --ntasks=56          # Run a single task
#SBATCH --mem=0                      # Memory per processor

./home/nunglert/code/toyns/build/src/run_jagla \
    --n_atoms 64 \
    --n_walkers 4000 \
    --n_iterations 10000000 \
    --walklength 2500 \
    --n_parallel 50 \
    --pressure 0.2 \
    --shear_ncalls 0 \
    --stretch_ncalls 0 \
    --traj_interval 100