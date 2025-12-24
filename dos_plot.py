import numpy as np
import matplotlib.pyplot as plt


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0

base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

dos_pw = np.loadtxt(f'{base_dir}dos.dat')
# dos_lcao = np.loadtxt(f'{base_dir}lcao_dos_q{charge}.dat')

plt.figure(figsize=(10,6))
plt.plot(dos_pw[:,0], dos_pw[:,1], label='PW DOS', color='blue', linestyle='-')
# plt.plot(dos_lcao[:,0], dos_lcao[:,1], label='LCAO DOS', color='orange', linestyle='-')
plt.axvline(0, color='black', linestyle='--', label='Fermi Level')
plt.xlabel('Energy [eV]')
plt.ylabel('Density of States [states/eV]')
plt.title('Density of States Comparison: PW vs LCAO')
plt.legend()
plt.grid()
plt.show()