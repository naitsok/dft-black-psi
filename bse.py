import os
import shutil
import numpy as np

from ase.parallel import world
from gpaw.response.bse import BSE
from gpaw.response.df import DielectricFunction


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0
nbands = 300
ecut = 50
eta = 0.2

base_name = 'g0w0_bse_wfs_diag'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
# base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'



df = DielectricFunction(f'{base_dir}{base_name}.gpw',
                        ecut=ecut,
                        frequencies=np.linspace(0, 10, 1001),
                        nbands=8,
                        intraband=False,
                        hilbert=False,
                        eta=eta,
                        txt=f'{base_dir}bse_eps_rpa.txt')

df.get_dielectric_function(filename=f'{base_dir}bse_eps_rpa.csv')

bse = BSE(f'{base_dir}{base_name}.gpw',
          ecut=ecut,
          valence_bands=range(0, 4),
          conduction_bands=range(4, 8),
          nbands=50,
          mode='BSE',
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