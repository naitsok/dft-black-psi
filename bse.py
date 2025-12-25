import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from settings import get_current_setup

import os
import shutil
import numpy as np

from ase.dft.bandgap import bandgap
from ase.parallel import world
from gpaw import GPAW
from gpaw.response.bse import BSE
from gpaw.response.df import DielectricFunction


base_name = 'g0w0_bse_wfs_diag'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

nbands = 300
ecut = 50
eta = 0.2
df_bands = 8
bse_bands = 50
bse_valence_bands = range(0, 4)
bse_conduction_bands = range(4, 8)

gap, _, _ = bandgap(GPAW(f'{base_dir}{base_name}.gpw', txt=None), direct=False)
eshift = 1.12 - gap

df = DielectricFunction(f'{base_dir}{base_name}.gpw',
                        ecut=ecut,
                        frequencies=np.linspace(0, 10, 1001),
                        nbands=df_bands,
                        intraband=False,
                        hilbert=False,
                        eta=eta,
                        eshift=eshift,
                        txt=f'{base_dir}bse_eps_rpa.txt')

df.get_dielectric_function(filename=f'{base_dir}bse_eps_rpa.csv')

bse = BSE(f'{base_dir}{base_name}.gpw',
          ecut=ecut,
          valence_bands=bse_valence_bands,
          conduction_bands=bse_conduction_bands,
          nbands=bse_bands,
          mode='BSE',
          eshift=eshift,
          integrate_gamma='sphere',
          txt=f'{base_dir}bse.txt')

bse.get_dielectric_function(filename=f'{base_dir}bse_eps.csv',
                            eta=eta,
                            write_eig=f'{base_dir}bse_eig.dat',
                            w_w=np.linspace(0.0, 10.0, 10001))

if world.rank == 0:
    if os.path.exists('bse.txt'):
        shutil.move('bse.txt', f'{base_dir}bse.txt')
    if os.path.exists('bse_eps.csv'):
        shutil.move('bse_eps.csv', f'{base_dir}bse_eps.csv')
    if os.path.exists('bse_eig.dat'):
        shutil.move('bse_eig.dat', f'{base_dir}bse_eig.dat')