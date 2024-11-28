#!/bin/sh
#SBATCH --job-name=plot   # Job name
#SBATCH --ntasks=2          # Run a single task
#SBATCH --mem=0                      # Memory per processor
#SBATCH --output=plot_slurm.log        # Output file

export PATH=~/miniconda3/bin:$PATH
module load miniconda
conda activate cppnest

python /home/nunglert/code/toyns/python/plot_output.py "$@"