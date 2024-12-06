#!/bin/sh
#SBATCH --job-name=plot   # Job name
#SBATCH --ntasks=2          # Run a single task
#SBATCH --mem=0                      # Memory per processor
#SBATCH --output=plot_slurm.log        # Output file

export PATH=~/miniconda3/bin:$PATH
source /opt/ohpc/pub/anaconda3/etc/profile.d/conda.sh
conda activate cppnest

python /home/nunglert/code/toyns/python/cppnest/tools/plot_output.py "$@"