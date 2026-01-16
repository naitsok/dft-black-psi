import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info, get_eshift

import os
import pickle
import json
import numpy as np

from ase.parallel import paropen, parprint
from ase.io import read
from gpaw import GPAW, PW, FermiDirac, restart
from gpaw.response.df import DielectricFunction


base_name = 'linear_pw_wfs_k1'
use_eshift = True
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local
    
if use_eshift:
    eshift = get_eshift(base_dir, base_name)
else:
    eshift = 0

expt_params['ecut_linear_pw_eps'] = 50 # default 50
# when domega0 equals to 0.02 -> always out of memoty but 0.03 memory is just 112 Gb (for Si 16)
# domega0 = 0.025 uses 1 Tb of memory for 100 eV ecut
expt_params['freqs_linear_pw_eps'] = {'type': 'nonlinear',
                                         'domega0': 0.04, # defaults 0.1 eV
                                         'omega2': 10, # default 10 eV                   
                                         'omegamax': 10, # default 15 eV
                                         }

# Getting absorption spectrum
df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                        eta=0.05,
                        frequencies=expt_params['freqs_linear_pw_eps'],
                        ecut=expt_params['ecut_linear_pw_eps'],
                        # nblocks=1,
                        # eshift=eshift
                        )
df.get_dielectric_function(filename=f'{base_dir}{base_name}_eps_eshift_{use_eshift}_epouta.csv')

# Not working because DielectricFunction expects nonlinear frequency descriptor
"""for e in range(10):
    freqs = np.linspace(e, e + 1, 101)
    df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                            eta=0.05,
                            frequencies=freqs,
                            ecut=expt_params['ecut_linear_pw_eps'],
                            nblocks=4,
                            eshift=eshift)
    df.get_dielectric_function(filename=f'{base_dir}linear_pw_eps_e{e}_eshift_{use_eshift}.csv')"""



# literalinclude2
# Getting macroscopic constant
df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                        frequencies=[0.0],
                        hilbert=False,
                        eta=0.0001,
                        ecut=expt_params['ecut_linear_pw_eps'],
                        # eshift=eshift,
                        # nblocks=1,
                        )

epsNLF, epsLF = df.get_macroscopic_dielectric_constant()

# Make table
epsrefNLF = 14.08  # from [1] in top
epsrefLF = 12.66  # from [1] in top

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)

with paropen(f'{base_dir}{base_name}_mac_eps_{use_eshift}_epouta.csv', 'w') as f:
    print(' , Without LFE, With LFE', file=f)
    print(f"{'GPAW-linear response'}, {epsNLF:.6f}, {epsLF:.6f}", file=f)
    print(f"{'[1]'}, {epsrefNLF:.6f}, {epsrefLF:.6f}", file=f)
    print(f"{'Exp.'}, {11.9:.6f}, {11.9:.6f}", file=f)

