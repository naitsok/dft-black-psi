import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info, get_eshift

import os
import pickle
import json

from ase.parallel import paropen, parprint
from ase.io import read
from gpaw import GPAW, PW, FermiDirac, restart
from gpaw.response.df import DielectricFunction


base_name = 'linear_fd_wfs'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
    
relax2_info = read_calc_info(base_dir, 'relax_stage2')

expt_params['h_linear_fd'] = 0.2 # defualt is 0.2
expt_params['nbands_linear_fd'] = relax2_info['nbands'] * 5
expt_params['converge_linear_fd'] = {'energy':1e-6}

atoms = read(f'{base_dir}relax_atoms_stage2.cif')
    
calc = GPAW(mode='fd',
            h=expt_params['h_linear_fd'],
            occupations=FermiDirac(0.001),
            maxiter=3000,
            txt=f'{base_dir}{base_name}.txt')

atoms.calc = calc
e = atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name, e_pot=e, n_atoms=len(atoms))

