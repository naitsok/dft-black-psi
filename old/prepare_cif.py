import os
import numpy as np

from ase import Atom
from ase.build import bulk
from ase.visualize import view


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""


loc_type = LocType.INTERSTITIAL_TETRAHEDRAL
a0 = 5.431
sc_size = 3


base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"

if not os.path.exists(base_path):
    os.mkdir(base_path)
    
atoms = bulk('Si', 'diamond', a=a0, cubic=True)
atoms = atoms.repeat((sc_size, sc_size, sc_size))
print("Number of Si atoms in supercell:", len(atoms))
print("Si supercell size: ", atoms.get_cell())
view(atoms)

if loc_type == LocType.SUBSTITUTIONAL:
    # Get supercell center (Cartesian coordinates)
    center = atoms.get_cell().sum(axis=0) / 2
    # Find atom closest to the center
    distances = [np.linalg.norm(atom.position - center) for atom in atoms]
    central_index = int(np.argmin(distances))
    print(f"Central atom index: {central_index}, position: {atoms[central_index].position}")

    # Replace the center atom to Na
    atoms[central_index].symbol = 'Na'
    print(atoms[central_index])
    
if loc_type == LocType.INTERSTITIAL_TETRAHEDRAL:
    # Tetrahedral interstitial Na at the center of the supercell
    # Tetrahedral site fractional coordinates in diamond cubic: (1/2, 1/2, 1/2)
    frac_pos = np.array([0.5, 0.5, 0.5])
    tetra_pos = frac_pos @ atoms.get_cell()
    atoms.append(Atom('Na', position=tetra_pos))

print(atoms.get_chemical_symbols().count("Si"), "Si atoms")
print(atoms.get_chemical_symbols().count("Na"), "Na atoms")
view(atoms)

atoms.write(base_path + "atoms.cif")