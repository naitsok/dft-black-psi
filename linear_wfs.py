import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info

import os
import pickle
import json

from ase.parallel import paropen
from ase.io import read
from gpaw import GPAW, PW, FermiDirac, restart


base_name = 'linear_wfs'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
relax2_info = read_calc_info(base_dir, 'relax_stage2')

expt_params['ecut_linear_wfs'] = 340 # same as default plane-wave cutoff
expt_params['k_linear_low'] = {'size': [1, 1, 1], 'gamma': True}
expt_params['converge_linear'] = {'energy':1e-6}

atoms = read(f'{base_dir}relax_atoms_stage2.cif')

if os.path.exists(f'{base_dir}{base_name}_1.gpw'):
    atoms, calc = restart(f'{base_dir}{base_name}_1.gpw')
else:
    calc = GPAW(mode=PW(expt_params['ecut_linear_wfs']),
                kpts=expt_params['k_linear_low'],
                # parallel={'band': 4, 'domain': 1},
                xc='PBE',
                mixer=mixer,
                occupations=FermiDirac(0.001),
                convergence=expt_params['converge_linear'],
                txt=f'{base_dir}{base_name}.txt')

    atoms.calc = calc
    e = atoms.get_potential_energy()  # get ground state density
    calc.write(f'{base_dir}{base_name}_1.gpw', mode='all')

# Restart Calculation with fixed density and dense kpoint sampling
expt_params['k_linear_high'] = {'size': [1, 1, 1], 'gamma': False}
expt_params['bands_linear_diag'] = relax2_info['nbands'] + 70
# This was original version
calc = calc.fixed_density(
    kpts=expt_params['k_linear_high'],
    parallel={'domain': 1, 'kpt': 1, 'band': 12, 'sl_auto': True },
    txt=f'{base_dir}{base_name}_fixed.txt'
)  # dense kpoint sampling

# This one copied from base_plus_wfs.py
'''expt_params['bands_linear_wfs'] = relax2_info['nbands'] + 240
calc = calc.fixed_density(
    convergence={'bands': relax2_info['nbands'] + 100 },
    nbands=expt_params['bands_linear_wfs'],
    parallel={'domain': 4},
    kpts=expt_params['k_linear_high'] # , 'even': True},
)'''

calc.diagonalize_full_hamiltonian(nbands=expt_params['bands_linear_diag'])  # diagonalize Hamiltonian
calc.write(f'{base_dir}{base_name}.gpw', 'all')  # write wavefunctions
write_calc_info(calc, base_dir, base_name, e, len(atoms))

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)
