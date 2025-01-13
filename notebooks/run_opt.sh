#!/bin/sh
#SBATCH --job-name=plot   # Job name
#SBATCH --ntasks=2          # Run a single task
# SBATCH --mem=0                      # Memory per processor
#SBATCH --partition=perform                      # Memory per processor
#SBATCH --output=opt_slurm.log        # Output file

ulimit -u 40000
ulimit -s unlimited

export PATH=~/miniconda3/bin:$PATH
source /opt/ohpc/pub/anaconda3/etc/profile.d/conda.sh
conda activate cppjax

python /home/nunglert/code/jaxns/src/jaxnest/plot/plot_output.py -p . --convert_trajs
python /home/nunglert/code/jaxns/scripts/utility/run_optimizer.py \
    --path output_data \
    --local_machine lugus \
    --remote_machine lugus \
    --python_script_path /home/nunglert/code/jaxns/scripts/utility/optimize_traj.py \
    --do_steinhardt \
    --do_traj \
    --every 10 \
    --rmax 4.0 \
    --partition perform \
    --num_parallel 5 \
    --jobname stein



