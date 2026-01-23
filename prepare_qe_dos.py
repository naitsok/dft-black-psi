import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle

from ase.io import read, write
from pymatgen.io.espresso.outputs import PWxml

base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

# number of occupied bands
expt_params['qe_dos_nb_scf'] = (expt_params['n_Si'] * 4 // 2 + expt_params['n_Na']) * 2
expt_params['qe_dos_nb_nscf'] = expt_params['qe_dos_nb_scf'] # same in examples
k = 1
k_nscf = k * 2
expt_params['qe_dos_k_scf'] = [k, k, k]
expt_params['qe_dos_k_nscf'] = [k_nscf, k_nscf, k_nscf]
# In SPPP precision cutoffs are 100 and 800 for Na and 30 and 240 for Si
# In SPPP efficiency cutoffs are 40 and 320 for Na and 30 and 240 for Si
expt_params['qe_dos_ecut'] = 40
expt_params['qe_dos_ecutrho'] = 320
prefix = f'dos_k{k}_kn{k_nscf}'

if 'qe_relax_prefix' in expt_params and \
    os.path.exists(f"{base_dir}qe-relax/{expt_params['qe_relax_prefix']}.xml"):
    
    print("Founda nd used XML file.")
    xml = PWxml(f"{base_dir}qe-relax/{expt_params['qe_relax_prefix']}.xml")
    xml.initial_structure.to(filename=f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_initial.cif', fmt='cif')
    xml.final_structure.to(filename=f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif', fmt='cif')
    
    atoms = read(f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
    
elif os.path.exists(f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif'):
    print("Found and used *_final.cif")
    atoms = read(f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
else:
    print("Found and used atoms.cif")
    atoms = read(f'{base_dir}atoms.cif')
    
qe_dos_dir = f'{base_dir}qe-dos/'
if not os.path.exists(qe_dos_dir):
    os.mkdir(qe_dos_dir)
    
pseudos = { 'Si': 'Si.US.UPF' }
if expt_params['n_Na'] > 0:
    pseudos['Na'] = 'Na.US.UPF'
    
# Self-consistent calculation
input_data = {
    'CONTROL': {
        'calculation': 'scf',
        'prefix': prefix,
        'restart_mode': 'from_scratch',
        'outdir': './wfs/',
        'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
        'verbosity': 'high', 
    },
    'SYSTEM' : {
        'ecutwfc': expt_params["qe_dos_ecut"],
        'ecutrho': expt_params['qe_dos_ecutrho'],
        'nbnd': expt_params['qe_dos_nb_scf'],
    },
    'ELECTRONS': {
        'mixing_beta': 0.6,
        'conv_thr': 1e-8,
    },
}

if expt_params['n_Na'] > 0:
    pseudos['Na'] = 'Na.US.UPF'
    # smearing is a must because system with Na becomes metallic
    input_data['SYSTEM']['occupations'] = 'smearing'
    input_data['SYSTEM']['smearing'] = 'mp'
    input_data['SYSTEM']['degauss'] = 0.01

write(f'{qe_dos_dir}pw_scf.k{k}.in', atoms, input_data=input_data,
      pseudopotentials=pseudos, kpts=expt_params['qe_dos_k_scf'], format='espresso-in')
    
# Non-self-consistent calculation with a finer mesh
input_data = {
    'CONTROL': {
        'calculation': 'nscf',
        'prefix': prefix,
        'restart_mode': 'from_scratch',
        'outdir': './wfs/',
        'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
        'verbosity': 'high', 
    },
    'SYSTEM' : {
        'ecutwfc': expt_params["qe_dos_ecut"],
        'ecutrho': expt_params['qe_dos_ecutrho'],
        'nbnd': expt_params['qe_dos_nb_scf'],
        'occupations': 'tetrahedra',
    },
    'ELECTRONS': {
        'mixing_beta': 0.6,
        'conv_thr': 1e-8,
    },
}

if expt_params['n_Na'] > 0:
    pseudos['Na'] = 'Na.US.UPF'
    # smearing is a must because system with Na becomes metallic
    input_data['SYSTEM']['occupations'] = 'smearing'
    input_data['SYSTEM']['smearing'] = 'mp'
    input_data['SYSTEM']['degauss'] = 0.01

write(f'{qe_dos_dir}pw_nscf.k{k_nscf}.in', atoms, input_data=input_data,
      pseudopotentials=pseudos, kpts=expt_params['qe_dos_k_nscf'], format='espresso-in')
    
# DOS calculation
with open(f'{qe_dos_dir}dos.k{k}.kn{k_nscf}.in', 'w') as f:
    print(
f"""&DOS
  prefix='{prefix}',
  outdir='./wfs/',
  fildos='dos.dat',
  emin=-9.0,
  emax=16.0
/""",
file=f)
    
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
with open(f'{qe_dos_dir}pw_scf.k{k}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun pw.x -nk {k*k*k} -nb 2 -ntg 2 -i ./pw_scf.k{k}.in > ./pw_scf.k{k}.out', file=f)
    
with open(f'{qe_dos_dir}pw_nscf.k{k_nscf}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun pw.x -nk {k*k*k} -nb 2 -ntg 2 -i ./pw_nscf.k{k_nscf}.in > ./pw_nscf.k{k_nscf}.out', file=f)
    
with open(f'{qe_dos_dir}dos.k{k}.kn{k_nscf}.sh', 'w') as f:
    print(job_header, file=f)
    print(f'srun dos.x -nk {k*k*k} -nb 2 -i ./dos.k{k}.kn{k_nscf}.in > ./dos.k{k}.kn{k_nscf}.out', file=f)
    
with open(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)