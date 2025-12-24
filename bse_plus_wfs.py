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

base_name = 'bse_plus_wfs'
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
            # basis="dzp", # only has meaning in LCAO
            occupations=FermiDirac(width=0.01),
            parallel={'domain': 1, 'band': 1},
            convergence={'bands': 50, 'density': 1e-4,
                         'eigenstates': 4e-07, 'energy': 5e-4},
            kpts={'density': expt_params['k_stage2'][0], 'gamma': True, 'even': True},
            txt=f'{base_dir}{base_name}.txt')
atoms.calc = calc
atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')

low_density = expt_params['k_stage2'][0] // 2 + 1
calc_es = GPAW(f'{base_dir}{base_name}.gpw').fixed_density(
    convergence={'bands': 50},
    nbands=60, parallel={'domain': 1},
    kpts={'density': low_density, 'gamma': True, 'even': True},
    txt=f'{base_dir}{base_name}_fixed_low.txt')
calc_es.diagonalize_full_hamiltonian(nbands=100)
calc_es.write(f'{base_dir}{base_name}_fixed_low.gpw', mode='all')

high_density = expt_params['k_stage2'][0] * 2 - 1

calc_es = GPAW(f'{base_dir}{base_name}.gpw').fixed_density(
    convergence={'bands': 100},
    nbands=240, parallel={'domain': 4},
    kpts={'density': 15, 'gamma': True, 'even': True},
    txt=f'{base_dir}{base_name}_fixed_high.txt')
calc_es.write(f'{base_dir}{base_name}_fixed_high.gpw', mode='all')
calc_es.diagonalize_full_hamiltonian(nbands=200)
calc_es.write(f'{base_dir}{base_name}_fixed_high_diag.gpw', mode='all')

with paropen(f'{base_dir}bse_plus_wfs_info.dat', 'w') as f:
    print('Low density k-points:', low_density, file=f)
    print('High density k-points:', high_density, file=f)