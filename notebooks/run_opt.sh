#!/bin/sh
#SBATCH --job-name=plot   # Job name
#SBATCH --ntasks=2          # Run a single task
# SBATCH --mem=0                      # Memory per processor
#SBATCH --output=opt.log        # Output file

ulimit -u 40000
ulimit -s unlimited

export PATH=~/miniconda3/bin:$PATH
source /opt/ohpc/pub/anaconda3/etc/profile.d/conda.sh
conda activate cppjax

python /home/nunglert/code/jaxns/src/jaxnest/plot/plot_output.py -p . --convert_trajs
python /home/nunglert/code/toyns/notebooks/run_optimizer.py output_data
