import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import read_calc_info, get_eshift

import os
import shutil
import numpy as np

from ase.dft.bandgap import bandgap
from ase.parallel import world
from gpaw import GPAW
from gpaw.response.bse import BSEPlus


base_name = 'bse_plus_wfs_fixed'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

nbands = 300
ecut = 80
eta = 0.1
q_c = [0.0, 0.0, 0.0]
bse_nbands = 60
rpa_nbands = 130
w_w = np.linspace(0, 50, 5001)

calc_info = read_calc_info(base_dir, 'bse_plus_wfs')
bse_valence_bands = range(calc_info['BSE VB range'][0], calc_info['BSE VB range'][1])
bse_conduction_bands = range(calc_info['BSE CB range'][0], calc_info['BSE CB range'][1])

eshift = get_eshift(base_dir)

bseplus = BSEPlus(bse_gpw=f'{base_dir}{base_name}_low.gpw',
                  bse_valence_bands=bse_valence_bands,
                  bse_conduction_bands=bse_conduction_bands,
                  bse_nbands=bse_nbands,
                  rpa_gpw=f'{base_dir}{base_name}_high.gpw',
                  rpa_nbands=rpa_nbands,
                  w_w=w_w,
                  eshift=eshift,
                  eta=eta,
                  q_c=q_c,
                  ecut=ecut)

bseplus.calculate_chi_wGG(optical=True,
                          bsep_name=f'{base_dir}bse_plus_chi',
                          save_chi_BSE=True,
                          save_chi_RPA=True)


if world.rank == 0:
    if os.path.exists('bse_plus_chi.npy'):
        shutil.move('bse_plus_chi.npy', f'{base_dir}bse_plus_chi.npy')
    if os.path.exists('chi_BSE.npy'):
        shutil.move('chi_BSE.npy', f'{base_dir}chi_BSE.npy')
    if os.path.exists('chi_RPA.npy'):
        shutil.move('chi_RPA.npy', f'{base_dir}chi_RPA.npy')