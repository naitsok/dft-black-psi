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

base_name = 'core_hole_wfs'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
# base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

# Index of the Si atom to host the core hole
core_atom_index = 0
# Define half core hole for Si 2p
corehole = {
    core_atom_index: {
        '2p': 0.5
    }
}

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
            mixer=mixer,
            charge=expt_params['charge'],
            occupations=FermiDirac(0.01),
            setups=corehole,
            convergence={'energy':1e-6},
            # parallel={'domain': 1}, # needed because otherwise error
            txt=f'{base_dir}{base_name}_ch.txt')

atoms.calc = calc
e_ch = atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}_ch.gpw', mode='all')

atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_stage2']),
            xc='PBE',
            kpts={'size': expt_params['k_stage2'],
                  'gamma': True},
            mixer=mixer,
            charge=expt_params['charge'],
            occupations=FermiDirac(0.01),
            convergence={'energy':1e-6},
            # parallel={'domain': 1}, # needed because otherwise error
            txt=f'{base_dir}{base_name}_gs.txt')

atoms.calc = calc
e_gs = atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}_gs.gpw', mode='all')

with paropen(f'{base_dir}core_hole_unccorrected.dat', 'w') as f:
    print('Ground state potential energy (eV):', e_gs, file=f)
    print('Core hole potential energy (eV):', e_ch, file=f)
    print('Core hole binding energy (eV):', e_ch - e_gs, file=f)
    