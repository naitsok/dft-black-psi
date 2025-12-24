import pickle
import io
import numpy as np

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, setup_paths
setup_paths.insert(0, './datasets')
setup_paths.insert(0, '/projappl/project_2016203/dft-black-psi/datasets')


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 216
n_Na = 0
charge = 0

base_name = 'core_hole_wfs'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

# Index of the Si atom to host the core hole
setup_si = {'Si': '2p'}
#
core_atom_index = 0
# Define half core hole for Si 2p
setup_corehole = {
    # 'Si': '2p',
    core_atom_index: '2p-ch2'
}

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

with paropen(f'{base_dir}expt_params.pkl', 'rb') as f:
    expt_params = pickle.load(f)

atoms = read(f'{base_dir}atoms.cif')

calc1 = GPAW(mode='fd',
             h=0.2,
             txt=f'{base_dir}{base_name}_gs.txt',
             xc='PBE')
atoms.calc = calc1
e_gs = atoms.get_potential_energy() + calc1.get_reference_energy()

calc2 = GPAW(mode='fd',
             h=0.2,
             txt=f'{base_dir}{base_name}_ch.txt',
             xc='PBE',
             charge=-1,
             spinpol=True,
             occupations=FermiDirac(0.0, fixmagmom=True),
             setups=setup_corehole)
atoms[core_atom_index].magmom = 1
atoms.calc = calc2
e_ch = atoms.get_potential_energy() + calc2.get_reference_energy()

# atoms = read(f'{base_dir}relax_atoms_stage2.cif')
# calc = GPAW(mode=PW(expt_params['ecut_stage2']),
#             xc='PBE',
#             kpts={'size': expt_params['k_stage2'],
#                   'gamma': True},
#             # basis="dzp", # only has meaning in LCAO
#             mixer=mixer,
#             charge=expt_params['charge'],
#             occupations=FermiDirac(0.01),
#             setups=setup_corehole,
#             convergence={'energy':1e-6},
#             # parallel={'domain': 1}, # needed because otherwise error
#             txt=f'{base_dir}{base_name}_ch.txt')

# atoms.calc = calc
# e_ch = atoms.get_potential_energy()
# calc.write(f'{base_dir}{base_name}_ch.gpw', mode='all')


# atoms = read(f'{base_dir}relax_atoms_stage2.cif')
# calc = GPAW(mode=PW(expt_params['ecut_stage2']),
#             xc='PBE',
#             kpts={'size': expt_params['k_stage2'],
#                   'gamma': True},
#             mixer=mixer,
#             charge=expt_params['charge'],
#             occupations=FermiDirac(0.01),
#             setups=setup_si,
#             convergence={'energy':1e-6},
#             # parallel={'domain': 1}, # needed because otherwise error
#             txt=f'{base_dir}{base_name}_gs.txt')

# atoms.calc = calc
# e_gs = atoms.get_potential_energy()
# calc.write(f'{base_dir}{base_name}_gs.gpw', mode='all')

with paropen(f'{base_dir}core_hole_unccorrected.dat', 'w') as f:
    print('Ground state potential energy (eV):', e_gs, file=f)
    print('Core hole potential energy (eV):', e_ch, file=f)
    print('Core hole binding energy (eV):', e_ch - e_gs, file=f)
    