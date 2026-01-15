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


base_name = 'linear_pw_wfs_nb3000_k1'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
    
relax2_info = read_calc_info(base_dir, 'relax_stage2')

expt_params['ecut_linear_pw'] = 600 # same as default plane-wave cutoff
expt_params['k_linear_pw'] = {'size': [1, 1, 1], 'gamma': True}
expt_params['converge_linear_pw'] = {'energy': 1e-8, 'density': 1e-6}
expt_params['nbands_linear_pw'] = 3000 # relax2_info['nbands'] * 5

atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_linear_pw']),
            kpts=expt_params['k_linear_pw'],
            # parallel={'band': 4, 'domain': 1},
            xc='PBE',
            mixer=mixer,
            occupations=FermiDirac(0.001),
            convergence=expt_params['converge_linear_pw'],
            maxiter=3000,
            nbands=expt_params['nbands_linear_pw'],
            txt=f'{base_dir}{base_name}.txt')

atoms.calc = calc
e = atoms.get_potential_energy()  # get ground state density
calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name, e_pot=e, n_atoms=len(atoms))
