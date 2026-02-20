import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import get_eshift

import pickle
import json

from ase.parallel import paropen, world
from ase.dft.bandgap import bandgap

from gpaw import GPAW, FermiDirac
from gpaw.response.df import DielectricFunction


# ecut determines the scaling of dielectric response matrix for each frequency point
# it grows quadratically with the ecut

# grows linear with k-points

base_name = 'linear_wfs'
use_eshift = True
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

if use_eshift:
    eshift = get_eshift(base_dir, base_name)
else:
    eshift = 0

expt_params['ecut_linear_eps'] = 150 # default 150
# when domega0 equals to 0.02 -> always out of memoty but 0.03 memory is just 112 Gb (for Si 16)
# domega0 = 0.025 uses 1 Tb of memory for 100 eV ecut
expt_params['freqs_linear_eps'] = {'type': 'nonlinear',
                                   'domega0': 0.02, # defaults 0.1 eV
                                   'omega2': 10, # default 10 eV
                                   'omegamax': 10, # default 15 eV
                                   }

# Getting absorption spectrum
df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                        eta=0.05,
                        frequencies=expt_params['freqs_linear_eps'],
                        ecut=expt_params['ecut_linear_eps'],
                        eshift=eshift)
df.get_dielectric_function(filename=f'{base_dir}linear_eps_eshift_{use_eshift}.csv')
# literalinclude2
# Getting macroscopic constant
df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                        frequencies=[0.0],
                        hilbert=False,
                        eta=0.0001,
                        ecut=expt_params['ecut_linear_eps'],
                        eshift=eshift,
                        )

epsNLF, epsLF = df.get_macroscopic_dielectric_constant()

# Make table
epsrefNLF = 14.08  # from [1] in top
epsrefLF = 12.66  # from [1] in top

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)

with paropen(f'{base_dir}linear_mac_eps_{use_eshift}.csv', 'w') as f:
    print(' , Without LFE, With LFE', file=f)
    print(f"{'GPAW-linear response'}, {epsNLF:.6f}, {epsLF:.6f}", file=f)
    print(f"{'[1]'}, {epsrefNLF:.6f}, {epsrefLF:.6f}", file=f)
    print(f"{'Exp.'}, {11.9:.6f}, {11.9:.6f}", file=f)