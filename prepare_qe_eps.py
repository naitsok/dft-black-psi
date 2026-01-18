import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle

from ase.io import read, write

base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

# number of occupied bands
expt_params['qe_eps_nb_scf'] = (expt_params['n_Si'] * 4 // 2 + expt_params['n_Na']) * 2
expt_params['qe_eps_nb_nscf'] = expt_params['qe_eps_nb_scf'] * 2
k = 8
k_nscf = k * 2
expt_params['qe_eps_k_scf'] = [k, k, k]
expt_params['qe_eps_k_nscf'] = [k_nscf, k_nscf, k_nscf]
expt_params['qe_eps_ecut'] = 40
# default ecutwho = 4 * ecut, this is good value for norm-concerving PP
# according to pw.x docs
expt_params['qe_eps_ecutrho'] = 4 * expt_params['qe_eps_ecut']
prefix = f'eps_k{k}_kn{k_nscf}'

if 'qe_relax_k' in expt_params and \
    os.path.exists(f"{base_dir}qe_relax/relax.k{expt_params['qe_relax_k'][0]}.out"):
    atoms = read(f"{base_dir}qe_relax/relax.k{expt_params['qe_relax_k'][0]}.out",
                 format='espresso-out')
    atoms.write(f'{base_dir}qe_relax/relax_atoms.cif', format='cif')
    atoms = read(f'{base_dir}qe_relax/relax_atoms.cif')
elif os.path.exists(f'{base_dir}qe_relax/relax_atoms.cif'):
    atoms = read(f'{base_dir}qe_relax/relax_atoms.cif')
else:
    atoms = read(f'{base_dir}atoms.cif')

qe_eps_dir = f'{base_dir}qe-eps/'
if not os.path.exists(qe_eps_dir):
    os.mkdir(qe_eps_dir)

pseudos = { 'Si': 'Si.NC.UPF' }
if expt_params['n_Na'] > 0:
    pseudos['Na'] = 'Na.NC.UPF'

# Self-consistent calculation
input_data = {
    'CONTROL': {
        'calculation': 'scf',
        'restart_mode': 'from_scratch',
        'prefix': prefix,
        'outdir': './',
        'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/',
        'verbosity': 'high', 
    },
    'SYSTEM' : {
        'ecutwfc': expt_params["qe_eps_ecut"],
        'ecutrho': expt_params['qe_eps_ecutrho'],
        'nbnd': expt_params['qe_eps_nb_scf'],
        'nosym': '.TRUE.',
        'noinv': '.TRUE.',
    },
    'ELECTRONS': {
        'mixing_beta': 0.6,
        'conv_thr': 1e-10,
    },
}

write(f'{qe_eps_dir}pw_scf.k{k}.in', atoms, input_data=input_data,
      pseudopotentials=pseudos, kpts=expt_params['qe_eps_k_scf'], format='espresso-in')
# handle incorrecly specified QE parameters
with open(f'{qe_eps_dir}pw_scf.k{k}.in', 'r') as f:
    data = f.read().replace("'.TRUE.'", ".TRUE.")
with open(f'{qe_eps_dir}pw_scf.k{k}.in', 'w') as f:
    print(data, file=f)
    
# Non-self-consistent calculation with a finer mesh
input_data = {
    'CONTROL': {
        'calculation': 'nscf',
        'prefix': prefix,
        'outdir': './',
        'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/',
        'verbosity': 'high', 
    },
    'SYSTEM' : {
        'ecutwfc': expt_params["qe_eps_ecut"],
        'ecutrho': expt_params['qe_eps_ecutrho'],
        'nbnd': expt_params['qe_eps_nb_nscf'],
        'nosym': '.TRUE.',
        'noinv': '.TRUE.',
    },
    'ELECTRONS': {
        'mixing_beta': 0.6,
        'conv_thr': 1e-10,
    },
}

write(f'{qe_eps_dir}pw_nscf.k{k_nscf}.in', atoms, input_data=input_data,
      pseudopotentials=pseudos, kpts=expt_params['qe_eps_k_nscf'], format='espresso-in')
# handle incorrecly specified QE parameters
with open(f'{qe_eps_dir}pw_nscf.k{k_nscf}.in', 'r') as f:
    data = f.read().replace("'.TRUE.'", ".TRUE.")
with open(f'{qe_eps_dir}pw_nscf.k{k_nscf}.in', 'w') as f:
    print(data, file=f)

# File for epsilon calculation
with open(f'{qe_eps_dir}eps.k{k}.kn{k_nscf}.in', 'w') as f:
    print(
f"""&inputpp
  outdir = "./"
  prefix = "{prefix}"
  calculation = "eps"
/

&energy_grid
  smeartype = "gauss"
  intersmear = 0.15
  intrasmear = 0.0
  wmin =  0.0
  wmax = 10.0
  nw = 1000
/
""", file=f)
    
# File for jdos calculation
with open(f'{qe_eps_dir}jdos.k{k}.kn{k_nscf}.in', 'w') as f:
    print(
f"""&inputpp
  outdir = "./"
  prefix = "{prefix}"
  calculation = "jdos"
/

&energy_grid
  smeartype  = "gauss"
  intersmear = 0.15
  intrasmear = 0.0
  wmin       = 0.0
  wmax       = 10.0
  nw         = 1000
  shift      = 0.0
/
""", file=f)

with open(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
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
with open(f'{qe_eps_dir}pw_scf.k{k}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun pw.x -nk {k*k*k} -nb 2 -ntg 2 -i ./pw_scf.k{k}.in > ./pw_scf.k{k}.out', file=f)
    
with open(f'{qe_eps_dir}pw_nscf.k{k_nscf}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun pw.x -nk {k*k*k} -nb 2 -ntg 2 -i ./pw_nscf.k{k_nscf}.in > ./pw_nscf.k{k_nscf}.out', file=f)

with open(f'{qe_eps_dir}eps.k{k}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun epsilon.x -nk {k*k*k} -nb 2 -ntg 2 -i ./eps.k{k}.kn{k_nscf}.in > ./eps.k{k}.kn{k_nscf}.out', file=f)

with open(f'{qe_eps_dir}jdos.k{k}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun epsilon.x -nk {k*k*k} -nb 2 -ntg 2 -i ./jdos.k{k}.kn{k_nscf}.in > ./jdos.k{k}.kn{k_nscf}.out', file=f)
