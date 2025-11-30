import numpy as np
import os
import shutil

from ase.build import bulk
from ase.cli.band_structure import read_band_structure
from ase.parallel import parprint, paropen
from ase.visualize import view

# from gpaw.response.g0w0 import G0W0
# from gpaw import GPAW, PW, FermiDirac, restart

a0 = 5.431
k = 8
ecut = 600
nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
base_name = f"si.bulk.na.sub.sc{sc_size}." #na.substitute."

atoms = bulk('Si', 'diamond', a=a0)
atoms = atoms.repeat((sc_size, sc_size, sc_size))
print("Number of Si atoms in supercell:", len(atoms))
print("Si supercell size: ", atoms.get_cell())

# Get supercell center (Cartesian coordinates)
center = atoms.get_cell().sum(axis=0) / 2
# Find atom closest to the center
distances = [np.linalg.norm(atom.position - center) for atom in atoms]
central_index = int(np.argmin(distances))
print(f"Central atom index: {central_index}, position: {atoms[central_index].position}")
view(atoms)

# Replace the center atom to Na
atoms[central_index].symbol = 'Na'
print(atoms[central_index])
print(atoms.get_chemical_symbols().count("Si"), "Si atoms")
print(atoms.get_chemical_symbols().count("Na"), "Na atoms")
view(atoms)

atoms.write(base_name + "cif")