import numpy as np
import os
import shutil

from ase import Atom, Atoms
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
base_name = f"si.bulk.na.int.sc{sc_size}."

atoms = bulk('Si', 'diamond', a=a0)
atoms = atoms.repeat((sc_size, sc_size, sc_size))
print("Number of Si atoms in supercell:", len(atoms))
print("Si supercell size: ", atoms.get_cell())
view(atoms)

# Tetrahedral interstitial Na at the center of the supercell
# Tetrahedral site fractional coordinates in diamond cubic: (1/2, 1/2, 1/2)
frac_pos = np.array([0.5, 0.5, 0.5])
tetra_pos = frac_pos @ atoms.get_cell()
atoms.append(Atom('Na', position=tetra_pos))
print(atoms.get_chemical_symbols().count("Si"), "Si atoms")
print(atoms.get_chemical_symbols().count("Na"), "Na atoms")
view(atoms)

atoms.write(base_name + "cif")