import pickle
import os

from ase.io import read
from ase.parallel import parprint, paropen, world

from gpaw import Mixer

class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.INTERSTITIAL_TETRAHEDRAL
n_Si = 216
n_Na = 1
charge = 0

def get_current_setup():
    base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
    base_dir_local = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
    
    if os.path.exists(f'{base_dir}expt_params.pkl'):
        with paropen(f'{base_dir}expt_params.pkl', 'rb') as f:
            expt_params = pickle.load(f)
    else:
        with paropen(f'{base_dir_local}expt_params.pkl', 'rb') as f:
            expt_params = pickle.load(f)
            
    mixer = Mixer(beta=0.15,
                  nmaxold=5,
                  weight=50.0,
                  # spin="fullspin",
                  backend="pulay")
    
    return base_dir, base_dir_local, expt_params, mixer