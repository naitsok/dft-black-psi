import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import read_calc_info, get_eshift

import os
import pickle
import json
import shutil
import numpy as np

from ase.dft.bandgap import bandgap
from ase.parallel import world, paropen
from gpaw import GPAW
from gpaw.response.bse import BSE
from gpaw.response.df import DielectricFunction


base_name = 'bse_wfs_diag'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

# nbands = 300
expt_params['ecut_bse_eps'] = 50
eta = 0.2
dft_bands = read_calc_info(base_dir, 'bse_wfs')['nbands']
expt_params['bands_bse_eps']  = dft_bands + 50

calc_info = read_calc_info(base_dir, base_name)
bse_valence_bands = range(calc_info['BSE VB range'][0], calc_info['BSE VB range'][1])
bse_conduction_bands = range(calc_info['BSE CB range'][0], calc_info['BSE CB range'][1])

eshift = get_eshift(base_dir, base_name)

df = DielectricFunction(f'{base_dir}{base_name}.gpw',
                        ecut=expt_params['ecut_bse_eps'],
                        frequencies=np.linspace(0, 10, 1001),
                        nbands=dft_bands,
                        intraband=False,
                        hilbert=False,
                        eta=eta,
                        eshift=eshift,
                        txt=f'{base_dir}bse_eps_rpa.txt')

df.get_dielectric_function(filename=f'{base_dir}bse_eps_rpa.csv')

bse = BSE(f'{base_dir}{base_name}.gpw',
          ecut=expt_params['ecut_bse_eps'],
          valence_bands=bse_valence_bands,
          conduction_bands=bse_conduction_bands,
          nbands=expt_params['bands_bse_eps'],
          mode='BSE',
          eshift=eshift,
          integrate_gamma='sphere',
          txt=f'{base_dir}bse.txt')

bse.get_dielectric_function(filename=f'{base_dir}bse_eps.csv',
                            eta=eta,
                            write_eig=f'{base_dir}bse_eig.dat',
                            w_w=np.linspace(0.0, 10.0, 10001))

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)

if world.rank == 0:
    if os.path.exists('bse.txt'):
        shutil.move('bse.txt', f'{base_dir}bse.txt')
    if os.path.exists('bse_eps.csv'):
        shutil.move('bse_eps.csv', f'{base_dir}bse_eps.csv')
    if os.path.exists('bse_eig.dat'):
        shutil.move('bse_eig.dat', f'{base_dir}bse_eig.dat')