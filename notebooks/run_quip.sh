#!/bin/sh
#SBATCH --job-name=plot   # Job name
#SBATCH --ntasks=2          # Run a single task
# SBATCH --mem=0                      # Memory per processor
#SBATCH --partition=normal                      # Memory per processor
#SBATCH --output=quip_stein.log        # Output file

cd output_data
for i in ns.*.traj.extxyz; 
    do echo $i; 
    /home/nunglert/code/QUIP/install_dir/get_qw atfile_in=$i r_cut=3. l=4 calc_QWave=F print_QWxyz=T
    /home/nunglert/code/QUIP/install_dir/get_qw atfile_in=$i r_cut=3. l=6 calc_QWave=F print_QWxyz=T
done