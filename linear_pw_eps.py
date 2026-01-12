import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info, get_eshift

import os
import pickle
import json

from ase.parallel import paropen, parprint
from ase.io import read
from gpaw import GPAW, PW, FermiDirac, restart
from gpaw.response.df import DielectricFunction


base_name = 'linear_pw'
use_eshift = True
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
    
relax2_info = read_calc_info(base_dir, 'relax_stage2')

expt_params['ecut_linear_pw'] = 500 # same as default plane-wave cutoff
expt_params['k_linear_pw'] = {'size': [2, 2, 2], 'gamma': True}
expt_params['converge_linear_pw'] = {'energy':1e-6}

atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_linear_pw']),
            kpts=expt_params['k_linear_pw'],
            # parallel={'band': 4, 'domain': 1},
            xc='PBE',
            mixer=mixer,
            occupations=FermiDirac(0.001),
            convergence=expt_params['converge_linear_pw'],
            maxiter=3000,
            txt=f'{base_dir}{base_name}_pw.txt')

atoms.calc = calc
e = atoms.get_potential_energy()  # get ground state density
# calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name, e_pot=e, n_atoms=len(atoms))
calc.write(f'{base_dir}{base_name}_pw.gpw', mode='all')
    
if use_eshift:
    eshift = get_eshift(base_dir, base_name)
else:
    eshift = 0

expt_params['ecut_linear_pw_eps'] = 50 # default 50
# when domega0 equals to 0.02 -> always out of memoty but 0.03 memory is just 112 Gb (for Si 16)
# domega0 = 0.025 uses 1 Tb of memory for 100 eV ecut
expt_params['freqs_linear_pw_eps'] = {'type': 'nonlinear',
                                         'domega0': 0.02, # defaults 0.1 eV
                                         'omega2': 10, # default 10 eV                   
                                         'omegamax': 10, # default 15 eV
                                         }

# Getting absorption spectrum
df = DielectricFunction(calc=f'{base_dir}{base_name}_pw.gpw',
                        eta=0.05,
                        frequencies=expt_params['freqs_linear_pw_eps'],
                        ecut=expt_params['ecut_linear_pw_eps'],
                        eshift=eshift)
df.get_dielectric_function(filename=f'{base_dir}linear_pw_eps_eshift_{use_eshift}.csv')
# literalinclude2
# Getting macroscopic constant
df = DielectricFunction(calc=f'{base_dir}{base_name}_pw.gpw',
                        frequencies=[0.0],
                        hilbert=False,
                        eta=0.0001,
                        ecut=expt_params['ecut_linear_pw_eps'],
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

with paropen(f'{base_dir}linear_pw_mac_eps_{use_eshift}.csv', 'w') as f:
    print(' , Without LFE, With LFE', file=f)
    print(f"{'GPAW-linear response'}, {epsNLF:.6f}, {epsLF:.6f}", file=f)
    print(f"{'[1]'}, {epsrefNLF:.6f}, {epsrefLF:.6f}", file=f)
    print(f"{'Exp.'}, {11.9:.6f}, {11.9:.6f}", file=f)

