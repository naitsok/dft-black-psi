# web-page: bse_Si.png
import matplotlib.pyplot as plt
import numpy as np


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0

base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

def eps2nk(eps_real, eps_imag):
    # converts epsilon to components of complex ref. ind.
    eps_mod = np.sqrt(eps_real**2 + eps_imag**2)
    n = np.sqrt(0.5 * (eps_mod + eps_real))
    k = np.sqrt(0.5 * (eps_mod - eps_real))
    return n, k

def nk2eps(n, k):
    eps_real = n ** 2 - k ** 2
    eps_imag = 2 * n * k
    return eps_real, eps_imag


bse_rpa = np.loadtxt(f'{base_dir}bse_eps_rpa.csv', delimiter=',')
bse = np.loadtxt(f'{base_dir}bse_eps.csv', delimiter=',')
nk_rpa = eps2nk(bse_rpa[:, 3], bse_rpa[:, 4])
nk_bse = eps2nk(bse[:, 1], bse[:, 2])

bsepl_data = np.load(f'{base_dir}bse_plus_chi.npy')
bsepl_eps = 1 - np.pi * 4 * bsepl_data[:, 0, 0]
bsepl_x = np.linspace(0, 50, 5001)
bsepl_nk = eps2nk(bsepl_eps.real, bsepl_eps.imag)

"""plt.figure()
plt.plot(bse_rpa[:, 0], bse_rpa[:, 4], label='RPA', lw=2)
plt.plot(bse[:, 0], bse[:, 2], label='BSE', lw=2)
plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
plt.ylabel(r'$\epsilon_2$', size=24)
plt.xticks(size=20)
plt.yticks(size=20)
plt.tight_layout()
# plt.axis([2.0, 6.0, None, None])
plt.legend()
plt.draw()
plt.pause(0.1)"""

plt.figure()
plt.plot(bse_rpa[:, 0], nk_rpa[1], label='RPA', lw=2)
plt.plot(bse[:, 0], nk_bse[1], label='BSE', lw=2)
plt.plot(bsepl_x, bsepl_nk[1], label='BSE+', lw=2)
plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
plt.ylabel(r'$\kappa$', size=24)
plt.xticks(size=20)
plt.yticks(size=20)
plt.tight_layout()
plt.axis([0, 10, None, None])
plt.legend()
plt.draw()
plt.pause(0.1)

input()