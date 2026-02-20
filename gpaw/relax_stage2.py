import os
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info

import pickle
import json

from ase.filters import FrechetCellFilter
from ase.io import read
from ase.optimize import BFGS
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

expt_params['ecut_stage2'] = 600
expt_params['k_stage2'] = {'size': [6, 6, 6], 'gamma': True}
expt_params['converge_stage2'] = { 'energy': 1e-6,
                                  'density': 1e-6,
                                  'forces': 1e-4 }
expt_params['fmax_stage2'] = 0.01

# continue if previous time stage2 did not finish
if os.path.exists(f'{base_dir}relax_stage2.gpw'):
    atoms, calc_restart = restart(f'{base_dir}relax_stage2.gpw')
else:
    atoms, calc_restart = restart(f'{base_dir}relax_stage1.gpw')
    
calc_dft = GPAW(mode=PW(expt_params['ecut_stage2']),
                kpts=expt_params['k_stage2'],
                xc="PBE",
                # basis="dzp", # only has meaning in LCAO
                occupations=FermiDirac(0.01),
                mixer=mixer,
                spinpol=True,
                charge=expt_params['charge'],
                convergence=expt_params['converge_stage2'],
                # parallel={'domain': 4},
                txt=f'{base_dir}relax_calc_stage2.txt',
                )

if expt_params['use_dftd3']:
    from ase.calculators.dftd3 import DFTD3
    calc = DFTD3(dft=calc_dft)
else:
    calc = calc_dft
    
atoms.calc = calc

opt = BFGS(FrechetCellFilter(atoms),
           logfile=f'{base_dir}relax_stage2.log',
           trajectory=f'{base_dir}relax_stage2.traj')

opt.run(fmax=expt_params['fmax_stage2'], steps=200)

e = atoms.get_potential_energy()
calc.write(f'{base_dir}relax_stage2.gpw', mode="all")
atoms.write(f'{base_dir}relax_atoms_stage2.cif')
write_calc_info(calc, base_dir, 'relax_stage2', e_pot=e, n_atoms=len(atoms))

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)