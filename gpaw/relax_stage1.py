import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import pickle
import json

from ase.filters import FrechetCellFilter
from ase.io import read
from ase.optimize import BFGS
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

expt_params['ecut_stage1'] = 400
expt_params['k_stage1'] = {'size': [4, 4, 4]}
expt_params['converge_stage1'] = { 'energy': 1e-4,
                                  'density': 1e-4,
                                  'forces': 1e-2 }
expt_params['fmax_stage1'] = 0.02
    
atoms = read(f'{base_dir}atoms.cif')
atoms.rattle(0.05)
# do not magnetize atoms since Si and Na are non-magnetic
# (no unpaired electrons)
# atoms.set_initial_magnetic_moments(len(atoms) * [1])
atoms.set_initial_magnetic_moments(len(atoms) * [0])

calc_dft = GPAW(mode=PW(expt_params['ecut_stage1']),
                kpts=expt_params['k_stage1'],
                xc="PBE",
                # basis="dzp", # only has meaning in LCAO
                occupations=FermiDirac(0.01),
                mixer=mixer,
                spinpol=True,
                charge=expt_params['charge'],
                convergence=expt_params['converge_stage1'],
                # parallel={'domain': 4},
                txt=f'{base_dir}relax_calc_stage1.txt',
                )

if expt_params['use_dftd3']:
    from ase.calculators.dftd3 import DFTD3
    calc = DFTD3(dft=calc_dft)
else:
    calc = calc_dft

atoms.calc = calc

opt = BFGS(FrechetCellFilter(atoms),
                  logfile=f'{base_dir}relax_stage1.log',
                  trajectory=f'{base_dir}relax_stage1.traj')

opt.run(fmax=expt_params['fmax_stage1'], steps=200)

e = atoms.get_potential_energy()
e_per_atom = e / len(atoms)
calc.write(f'{base_dir}relax_stage1.gpw', mode="all")
atoms.write(f'{base_dir}relax_atoms_stage1.cif')

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)

with paropen(f'{base_dir}relax_energy_stage1.dat', "w") as f:
    parprint(f"Total potential energy: {e} eV.", file=f)
    parprint(f"Total potential energy per atom in supercell: {e_per_atom} eV.", file=f)