import os
import numpy as np
import pickle

from ase import Atom
from ase.build import bulk
from ase.visualize import view


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""
    
    
def prepare_cifs(base_dir, sc_sizes, cubic_types, loc_type, defect_atom, charge):
    a0 = 5.431
    
    for sc_size, cubic in zip(sc_sizes, cubic_types):
        atoms = bulk('Si', 'diamond', a=a0, cubic=cubic)
        atoms = atoms.repeat((sc_size, sc_size, sc_size))
        
        if loc_type == LocType.SUBSTITUTIONAL:
            # Get supercell center (Cartesian coordinates)
            # center = atoms.get_cell().sum(axis=0) / 2
            # Find atom closest to the center
            # distances = [np.linalg.norm(atom.position - center) for atom in atoms]
            # central_index = int(np.argmin(distances))
            # print(f"Central atom index: {central_index}, position: {atoms[central_index].position}")

            # Replace the center atom to Na
            atoms[0].symbol = defect_atom
            
        if loc_type == LocType.INTERSTITIAL_TETRAHEDRAL:
            # Tetrahedral interstitial Na at the center of the supercell
            # Tetrahedral site fractional coordinates in diamond cubic: (1/2, 1/2, 1/2)
            frac_pos = np.array([0.5, 0.5, 0.5]) / sc_size
            tetra_pos = frac_pos @ atoms.get_cell()
            atoms.append(Atom(defect_atom, position=tetra_pos))
            
        print("Number atoms in supercell:", len(atoms))
        print("Si supercell size: ", atoms.get_cell())
        
        print(atoms.get_chemical_symbols().count("Si"), "Si atoms")
        print(atoms.get_chemical_symbols().count(defect_atom), f"{defect_atom} atoms")
        
        n_Si = atoms.get_chemical_symbols().count("Si")
        n_Def = atoms.get_chemical_symbols().count(defect_atom)
        
        expt_dir = f'{base_dir}si{n_Si}.{defect_atom.lower()}{n_Def}.{loc_type}q{charge}/'
        if not os.path.exists(expt_dir):
            os.mkdir(expt_dir)
            
        if os.path.exists(f'{expt_dir}expt_params.pkl'):
            with open(f'{expt_dir}expt_params.pkl', 'rb') as f:
                expt_params = pickle.load(f)
            expt_params = {}
        else:
            expt_params = {}
            
        expt_params['charge'] = charge
        expt_params['n_Si'] = n_Si
        expt_params[f'n_{defect_atom}'] = n_Def
        
        with open(f'{expt_dir}expt_params.pkl', 'wb') as f:
            pickle.dump(expt_params, f)
                
        atoms.write(f'{expt_dir}atoms.cif')
        

base_dir = '/scratch/project_2016203/'
base_dir = './data/'

# create Si cells
sc_sizes = [1, 2, 3, 4, 1, 2, 3, 4, 5]
cubic_types = [False, False, False, False, True, True, True, True, True]
prepare_cifs(base_dir, sc_sizes, cubic_types, LocType.BULKSi, 'Na', 0)

# create substitutional Na defects
sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5] # there is no place for Na in primitive Si unit cell
cubic_types = [False, False, False, True, True, True, True, True]
prepare_cifs(base_dir, sc_sizes, cubic_types, LocType.SUBSTITUTIONAL, 'Na', 0)
prepare_cifs(base_dir, sc_sizes, cubic_types, LocType.SUBSTITUTIONAL, 'K', 0)
# probably there must be 3 unpaired electrons for 3 unpaired Si atoms
# prepare_cifs(base_dir, sc_sizes, cubic_types, LocType.SUBSTITUTIONAL, -3)

# create interstitial Na defects
sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5] # there is no place for Na in primitive Si unit cell
cubic_types = [False, False, False, True, True, True, True, True]
prepare_cifs(base_dir, sc_sizes, cubic_types, LocType.INTERSTITIAL_TETRAHEDRAL, 'Na', 0)
prepare_cifs(base_dir, sc_sizes, cubic_types, LocType.INTERSTITIAL_TETRAHEDRAL, 'K', 0)