import pickle
import io
import numpy as np

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart
from gpaw.defects import charged_defect_corrections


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
epsilon = 11.7

with paropen(f'{base_dir}expt_params.pkl', 'rb') as f:
    expt_params = pickle.load(f)
    
    
calc_gs = GPAW(f'{base_dir}{base_name}_gs.gpw', txt=None)
calc_ch = GPAW(f'{base_dir}{base_name}_ch.gpw', txt=None)

elc = charged_defect_corrections(calc_pristine=calc_gs,
                                    calc_defect=calc_ch,
                                    defect_index=core_atom_index,
                                    charge=0.5,
                                    epsilon=epsilon)
e_fnv = elc.calculate_correction()

with paropen(f'{base_dir}core_hole_unccorrected.dat', 'a') as f:
    print('FNV correction (eV):', e_fnv, file=f)