import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle

from ase.io import read, write

base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

if os.path.exists(f'{base_dir}relax_atoms_stage2.cif'):
    atoms = read(f'{base_dir}relax_atoms_stage2.cif')
else:
    atoms = read(f'{base_dir}atoms.cif')

qe_eps_dir = f'{base_dir}qe-eps/'
if not os.path.exists(qe_eps_dir):
    os.mkdir(qe_eps_dir)

pseudos = { 'Si': 'Si.NC.UPF' }
if expt_params['n_Na'] > 0:
    pseudos['Na'] = 'Na.NC.UPF'

# number of occupied bands
expt_params['qe_nbands_pw_eps'] = expt_params['n_Si'] * 4 / 2 + expt_params['n_Na']
k = 8
expt_params['qe_k_pw_eps'] = [k, k, k]
expt_params['qe_ecut_pw_eps'] = 40
prefix = f'pw_eps_k{k}'

input_data = {
    'CONTROL': {
        'calculation': 'scf',
        'prefix': prefix,
        'outdir': qe_eps_dir,
        'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/',
        'verbosity': 'high', 
    },
    'SYSTEM' : {
        'ecutwfc': int(expt_params['qe_ecut_pw_eps']),
        'nbnd': expt_params['qe_nbands_pw_eps'] * 2,
        'nosym': '.TRUE.',
        'noinv': '.TRUE.',
    },
    'ELECTRONS': {
        'mixing_beta': 0.6,
        'conv_thr': 1e-10,
    },
}

write(f'{qe_eps_dir}pw_eps.k{k}.in', atoms, input_data=input_data,
      pseudopotentials=pseudos, kpts=expt_params['qe_k_pw_eps'], format='espresso-in')

# File for epsilon calculation
with open(f'{qe_eps_dir}eps.k{k}.in', 'w') as f:
    print(f"""&inputpp
  outdir = "{qe_eps_dir}"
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
with open(f'{qe_eps_dir}jdos.k{k}.in', 'w') as f:
    print(f"""&inputpp
  outdir = "{qe_eps_dir}"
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