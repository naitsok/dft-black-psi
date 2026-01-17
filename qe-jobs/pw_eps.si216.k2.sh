#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=medium
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=64
#SBATCH --cpus-per-task=2
#SBATCH --account=project_2016203

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

module purge
module load quantum-espresso/7.5.0

srun pw.x -nk 8 -nb 2 -ntg 2 -i /scratch/project_2016203/si216.na0.q0/qe-eps/pw_eps.k2.in > /scratch/project_2016203/si216.na0.q0/qe-eps/pw_eps.k2.out