import pickle

import ase
from ase.filters import FrechetCellFilter
from ase.io import read
from ase.optimize import BFGS
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0

base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
# base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

with paropen(f'{base_dir}expt_params.pkl', 'rb') as f:
    expt_params = pickle.load(f)
    parprint(expt_params)
    
atoms = read(f'{base_dir}atoms.cif')
atoms.rattle(0.005)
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
                convergence={'energy': 1e-6},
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

with paropen(f'{base_dir}relax_energy_stage1.dat', "w") as f:
    parprint(f"Total potential energy: {e} eV.", file=f)
    parprint(f"Total potential energy per atom in supercell: {e_per_atom} eV.", file=f)