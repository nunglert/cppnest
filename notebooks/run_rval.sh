#!/bin/bash
#SBATCH --job-name=mpi_openmp_job     # Job name
#SBATCH --nodes=1                     # Number of nodes
#SBATCH --ntasks=4                    # Number of MPI tasks (processes)
#SBATCH --cpus-per-task=4             # Number of OpenMP threads per MPI task
#SBATCH --time=01:00:00               # Time limit (HH:MM:SS)
#SBATCH --partition=compute           # Partition name (change as needed)
#SBATCH --output=output_%j.log        # Output file

# Load necessary modules (adjust based on your environment)
module load openmpi3

# Set the number of OpenMP threads
export OMP_NUM_THREADS=4

# Run the program using mpirun or srun
srun --mpi=pmi2 ./parallel_simulation