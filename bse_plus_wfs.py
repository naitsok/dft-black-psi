import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info

import pickle
import json

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


base_name = 'bse_plus_wfs'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
relax2_info = read_calc_info(base_dir, 'relax_stage2')
expt_params['ecut_bse_plus'] = 600
expt_params['k_bse_plus'] = {'size': [6, 6, 6], 'gamma': True, 'even': True}
expt_params['bands_bse_plus'] = relax2_info['nbands'] + 50
expt_params['converge_bse_plus'] = {'bands': expt_params['bands_bse_plus'],
                                    'density': 1e-4,
                                    'eigenstates': 4e-07,
                                    'energy': 5e-4}
    
atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_bse_plus']),
            kpts={'size': [6, 6, 6], 'gamma': True, 'even': True},
            xc='PBE',
            # basis="dzp", # only has meaning in LCAO
            occupations=FermiDirac(width=0.01),
            parallel={'domain': 1, 'band': 1},
            convergence=expt_params['converge_bse_plus'],
            maxiter=2000,
            txt=f'{base_dir}{base_name}.txt')
atoms.calc = calc
e = atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name, e, len(atoms))

expt_params['k_bse_plus_low'] = {'size': [4, 4, 4], 'gamma': True, 'even': True}
expt_params['bands_bse_plus_low'] = relax2_info['nbands'] + 60
expt_params['bands_bse_plus_low_diag'] = relax2_info['nbands'] + 100
calc_es = GPAW(f'{base_dir}{base_name}.gpw').fixed_density(
    convergence={'bands': expt_params['bands_bse_plus'] },
    nbands=expt_params['bands_bse_plus_low'],
    parallel={'domain': 1},
    kpts=expt_params['k_bse_plus_low'],
    txt=f'{base_dir}{base_name}_fixed_low.txt'
)
calc_es.diagonalize_full_hamiltonian(expt_params['bands_bse_plus_low_diag'])
calc_es.write(f'{base_dir}{base_name}_fixed_low.gpw', mode='all')
write_calc_info(calc_es, base_dir, f'{base_name}_fixed')

expt_params['k_bse_plus_high'] = {'size': [11, 11, 11], 'gamma': True, 'even': True}
expt_params['bands_bse_plus_high'] = relax2_info['nbands'] + 100
expt_params['bands_bse_plus_high_diag'] = relax2_info['nbands'] + 240
calc_es = GPAW(f'{base_dir}{base_name}.gpw').fixed_density(
    convergence={'bands': expt_params['bands_bse_plus_high'] },
    nbands=expt_params['bands_bse_plus_high_diag'],
    parallel={'domain': 4},
    kpts=expt_params['k_bse_plus_high'],
    txt=f'{base_dir}{base_name}_fixed_high.txt')
calc_es.write(f'{base_dir}{base_name}_fixed_high.gpw', mode='all')
write_calc_info(calc_es, base_dir, f'{base_name}_fixed_high')

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)