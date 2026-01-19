import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle

from ase.io import read, write

base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

k = 6
expt_params['qe_relax_k'] = [k, k, k]
expt_params['qe_relax_prefix'] = f'relax_k{k}'
# these are suggested cutoffs for efficienty SPPP
expt_params['qe_relax_ecut'] = 40
expt_params['qe_relax_ecutrho'] = 320

# for now does not handle charged defects
atoms = read(f'{base_dir}atoms.cif')
atoms.rattle(0.05)

qe_relax_dir = f'{base_dir}qe-relax/'
if not os.path.exists(qe_relax_dir):
    os.mkdir(qe_relax_dir)

pseudos = { 'Si': 'Si.US.UPF' }
if expt_params['n_Na'] > 0:
    pseudos['Na'] = 'Na.US.UPF'

input_data = {
    'CONTROL': {
        'calculation': 'vc-relax',
        'prefix': f'relax_k{k}',
        'restart_mode': 'from_scratch',
        'outdir': './',
        'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
        'verbosity': 'high',
        'etot_conv_thr': 1e-5,
        'forc_conv_thr': 1e-4,
    },
    'SYSTEM' : {
        'ecutwfc': expt_params["qe_relax_ecut"],
        'ecutrho': expt_params['qe_relax_ecutrho'],
    },
    'ELECTRONS': {
        'conv_thr': 1e-8,
    },
    'CELL': {
        'cell_dofree': 'all',
    }
}

write(f'{qe_relax_dir}relax.k{k}.in', atoms, input_data=input_data,
      pseudopotentials=pseudos, kpts=expt_params['qe_relax_k'], format='espresso-in')
# handle incorrecly specified QE parameters
with open(f'{qe_relax_dir}relax.k{k}.in', 'r') as f:
    data = f.read().replace("'.TRUE.'", ".TRUE.")
with open(f'{qe_relax_dir}relax.k{k}.in', 'w') as f:
    print(data, file=f)
    
# jobs file templates
job_header = """#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=medium
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --account=project_2016203

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

module purge
module load quantum-espresso/7.5\n
"""
# this is exemplary sbatch file, set -nk, -nb, -ntg by hand in the file
with open(f'{qe_relax_dir}relax.k{k}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun pw.x -nk {k*k*k} -nb 2 -ntg 2 -i ./relax.k{k}.in > ./relax.k{k}.out', file=f)
    
with open(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)