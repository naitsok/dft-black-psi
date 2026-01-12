#!/bin/bash -l
#SBATCH --time=20:00:00
#SBATCH --partition=medium
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --cpus-per-task=1
#SBATCH --account=project_2016203
##SBATCH --mail-type=END #uncomment to get mail

module load gpaw/25.7.0-omp

export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

srun gpaw-python /projappl/project_2016203/dft-black-psi/linear_pw_fd_eps.py
