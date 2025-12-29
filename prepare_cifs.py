import os
import numpy as np
import pickle

from ase import Atom
from ase.build import bulk
from ase.visualize import view

class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

a0 = 5.431
# -1 means one elecetron is removed so the net charge is positive
charge_states = [-1, 0, 1]

sc_sizes = [1, 2, 3, 4, 1, 2, 3, 4, 5]
cubic_types = [False, False, False, False, True, True, True, True, True]

# atoms: 2, 16, 54, 128, 8, 64, 216, 512, 1000
k_stage1 = [8, 4, 3, 1, 4, 2, 1, 1, 1]
ecut_stage1 = 400
fmax_stage1 = 0.02

# old values - too slow k_stage2 = [8, 8, 6, 4, 8, 4, 3, 2, 1]
k_stage2 = [8, 6, 5, 3, 6, 4, 3, 2, 1]
ecut_stage2 = 600
fmax_stage2 = 0.01

# old values - too memory demanding and slow k_optics = [8, 8, 6, 4, 8, 4, 3, 2, 1]
k_optics = [8, 6, 5, 3, 6, 4, 3, 2, 1]
ecut_optics = 600

use_dftd3 = False

base_dir = './data/'

for sc_size, cubic, k1, k2, ko in zip(sc_sizes, cubic_types, k_stage1, k_stage2, k_optics):
    for charge_state in charge_states:
        for na_type in [NaType.BULKSi, NaType.SUBSTITUTIONAL, NaType.INTERSTITIAL_TETRAHEDRAL]:
        
            if na_type == NaType.BULKSi:
                charge_state = 0
                
            atoms = bulk('Si', 'diamond', a=a0, cubic=cubic)
            atoms = atoms.repeat((sc_size, sc_size, sc_size))
            
            if len(atoms) > 2:
                if na_type == NaType.SUBSTITUTIONAL:
                    # Get supercell center (Cartesian coordinates)
                    center = atoms.get_cell().sum(axis=0) / 2
                    # Find atom closest to the center
                    distances = [np.linalg.norm(atom.position - center) for atom in atoms]
                    central_index = int(np.argmin(distances))
                    print(f"Central atom index: {central_index}, position: {atoms[central_index].position}")

                    # Replace the center atom to Na
                    atoms[central_index].symbol = 'Na'
                    
                if na_type == NaType.INTERSTITIAL_TETRAHEDRAL:
                    # Tetrahedral interstitial Na at the center of the supercell
                    # Tetrahedral site fractional coordinates in diamond cubic: (1/2, 1/2, 1/2)
                    frac_pos = np.array([0.5, 0.5, 0.5])
                    tetra_pos = frac_pos @ atoms.get_cell()
                    atoms.append(Atom('Na', position=tetra_pos))
                    
            else:
                na_type = NaType.BULKSi  # No place for Na in 2-atom cell
            
            print("Number of Si atoms in supercell:", len(atoms))
            print("Si supercell size: ", atoms.get_cell())
            
            print(atoms.get_chemical_symbols().count("Si"), "Si atoms")
            print(atoms.get_chemical_symbols().count("Na"), "Na atoms")
            
            n_Si = atoms.get_chemical_symbols().count("Si")
            n_Na = atoms.get_chemical_symbols().count("Na")
            
            expt_dir = f'{base_dir}si{n_Si}.na{n_Na}.{na_type}q{charge_state}/'
            if not os.path.exists(expt_dir):
                os.mkdir(expt_dir)
            
            expt_params = {'charge': charge_state,
                           'k_stage1': [k1, k1, k1],
                           'ecut_stage1': ecut_stage1,
                           'fmax_stage1': fmax_stage1,
                           'k_stage2': [k2, k2, k2],
                           'ecut_stage2': ecut_stage2,
                           'fmax_stage2': fmax_stage2,
                           'k_optics': [ko, ko, ko],
                           'ecut_optics': ecut_optics,
                           'use_dftd3': use_dftd3}
            
            with open(f'{expt_dir}expt_params.pkl', 'wb') as f:
                pickle.dump(expt_params, f)
            atoms.write(f'{expt_dir}atoms.cif')