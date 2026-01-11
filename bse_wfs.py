import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info

import pickle
import json

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
base_name = 'bse_wfs'
expt_params['ecut_bse'] = 400
expt_params['k_bse'] = {'size': [1, 1, 1], 'gamma': True}
expt_params['converge_bse'] = { 'energy': 1e-6 }
    
atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_bse']),
            xc='PBE',
            kpts=expt_params['k_bse'],
            # basis="dzp", # only has meaning in LCAO
            mixer=mixer,
            charge=expt_params['charge'],
            occupations=FermiDirac(0.001),
            convergence=expt_params['converge_bse'],
            parallel={'domain': 1, 'band': 1}, # needed because otherwise error
            txt=f'{base_dir}{base_name}.txt')

atoms.calc = calc
atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name)

expt_params['nbands_bse_wfs_diag'] = calc.get_number_of_bands() + 100
calc.diagonalize_full_hamiltonian(nbands=expt_params['nbands_bse_wfs_diag'])
calc.write(f'{base_dir}{base_name}_diag.gpw', mode='all')
write_calc_info(calc, base_dir, f'{base_name}_diag')


with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)
