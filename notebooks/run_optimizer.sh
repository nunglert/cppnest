#!/bin/sh
#SBATCH --job-name=re   # Job name
#SBATCH --ntasks=2          # Run a single task
# SBATCH --mem=0                      # Memory per processor

python /home/nunglert/code/jaxns/scripts/utility/run_optimizer.py  "$@"
