import pickle
import io
import numpy as np

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0

base_name = 'g0w0_bse_wfs'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
# base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

with paropen(f'{base_dir}expt_params.pkl', 'rb') as f:
    expt_params = pickle.load(f)
    
atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_stage2']),
            xc='PBE',
            kpts={'size': expt_params['k_stage2'],
                  'gamma': True},
            # basis="dzp", # only has meaning in LCAO
            mixer=mixer,
            charge=expt_params['charge'],
            occupations=FermiDirac(0.001),
            convergence={'energy':1e-6},
            parallel={'domain': 1}, # needed because otherwise error
            txt=f'{base_dir}{base_name}.txt')

atoms.calc = calc
atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')


calc.diagonalize_full_hamiltonian()
calc.write(f'{base_dir}{base_name}_diag.gpw', mode='all')