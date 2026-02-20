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
from gpaw.response.bse import BSEPlus


base_name = 'bse_plus_wfs_fixed'
use_eshift = True
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
relax2_info = read_calc_info(base_dir, 'relax_stage2')

nbands = 300
expt_params['ecut_bse_plus_eps'] = 80
eta = 0.1
q_c = [0.0, 0.0, 0.0]
expt_params['bands_bse_plus_eps'] =  relax2_info['nbands'] + 60
expt_params['bands_bse_plus_rpa'] = relax2_info['nbands'] + 130

calc_info = read_calc_info(base_dir, 'bse_plus_wfs')
bse_valence_bands = range(calc_info['BSE VB range'][0], calc_info['BSE VB range'][1])
bse_conduction_bands = range(calc_info['BSE CB range'][0], calc_info['BSE CB range'][1])

if use_eshift:
    eshift = get_eshift(base_dir, base_name)
else:
    eshift = 0

# needs to split in chunks to satsify memory requirements
for e in range(10):
    w_w = np.linspace(e, e + 1, 101) # np.linspace(0, 10, 1001)

    bseplus = BSEPlus(bse_gpw=f'{base_dir}{base_name}_low.gpw',
                    bse_valence_bands=bse_valence_bands,
                    bse_conduction_bands=bse_conduction_bands,
                    bse_nbands=expt_params['bands_bse_plus_eps'],
                    rpa_gpw=f'{base_dir}{base_name}_high.gpw',
                    rpa_nbands=expt_params['bands_bse_plus_rpa'],
                    w_w=w_w,
                    eshift=eshift,
                    eta=eta,
                    q_c=q_c,
                    ecut=expt_params['ecut_bse_plus_eps'])

    bseplus.calculate_chi_wGG(optical=True,
                            bsep_name=f'{base_dir}bse_plus_chi_e{e}_eshift_{use_eshift}',
                            save_chi_BSE=True,
                            save_chi_RPA=True)

    if world.rank == 0:
        if os.path.exists(f'bse_plus_chi_e{e}_eshift_{use_eshift}.npy'):
            shutil.move(f'bse_plus_chi_e{e}_eshift_{use_eshift}.npy', f'{base_dir}bse_plus_chi_e{e}_eshift_{use_eshift}.npy')
        if os.path.exists(f'chi_BSE_e{e}_eshift_{use_eshift}.npy'):
            shutil.move(f'chi_BSE_e{e}_eshift_{use_eshift}.npy', f'{base_dir}chi_BS_e{e}_eshift_{use_eshift}.npy')
        if os.path.exists(f'chi_RPA_e{e}_eshift_{use_eshift}.npy'):
            shutil.move(f'chi_RPA_e{e}_eshift_{use_eshift}.npy', f'{base_dir}chi_RPA_e{e}_eshift_{use_eshift}.npy')
        
with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)
        