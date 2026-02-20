import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import matplotlib.pyplot as plt
import numpy as np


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

def get_bse_plus(base_dir, energies, n_points, use_eshift=False):
    if os.path.exists(f'./data/{sample_dir}/bse_plus_all_eshift_{use_eshift}.dat'):
        eps = np.loadtxt(f'./data/{sample_dir}/bse_plus_all_eshift_{use_eshift}.dat')
        return eps[:, 0], eps[:, 1], eps[:, 2]
    
    w_w = []
    eps_real = []
    eps_imag = []
    for e in energies:
        w_w.append(np.linspace(e, e + 1, n_points))
        eps = np.load(f'{base_dir}bse_plus_chi_e{e}_eshift_{use_eshift}.npy')
        eps = 1 - np.pi * 4 * eps[:, 0, 0]
        eps_real.append(eps.real)
        eps_imag.append(eps.imag)
    w_w = np.concatenate(w_w, axis=0)
    eps_real = np.concatenate(eps_real, axis=0)
    eps_imag = np.concatenate(eps_imag, axis=0)
    
    np.savetxt(f'./data/{sample_dir}/bse_plus_all_eshift_{use_eshift}.dat', np.column_stack([w_w, eps_real, eps_imag]))
    
    return w_w, eps_real, eps_imag


def get_linear_pw_eps(base_dir, energies, n_points, use_eshift=False):
    if os.path.exists(f'./data/{sample_dir}/linear_pw_eps_all_eshift_{use_eshift}.dat'):
        eps = np.loadtxt(f'./data/{sample_dir}/linear_pw_eps_all_eshift_{use_eshift}.dat')
        return eps[:, 0], eps[:, 1], eps[:, 2]
    
    w_w = []
    eps_real = []
    eps_imag = []
    for e in energies:
        w_w.append(np.linspace(e, e + 1, n_points))
        eps = np.load(f'linear_pw_eps_e{e}_eshift_{use_eshift}.csv')
        eps_real.append(eps[:, 3])
        eps_imag.append(eps[:, 4])
    w_w = np.concatenate(w_w, axis=0)
    eps_real = np.concatenate(eps_real, axis=0)
    eps_imag = np.concatenate(eps_imag, axis=0)
    
    np.savetxt(f'./data/{sample_dir}/linear_pw_eps_all_eshift_{use_eshift}.dat', np.column_stack([w_w, eps_real, eps_imag]))
    
    return w_w, eps_real, eps_imag


use_eshift = True
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

sample_dirs = [
    'si8.na0.q0',
    'si16.na0.q0',
]

sample_dirs_linear = [
    'si8.na0.q0',
    'si16.na0.q0',
    'si216.na0.q0',
    'si216.na0.q0',
    ]
sample_names_linear = [
    f'linear_eps_eshift_{use_eshift}.csv',
    f'linear_eps_eshift_{use_eshift}.csv',
    f'linear_pw_eps_eshift_{use_eshift}.csv',
    'linear_fd_eps_eshift_False.csv',
    ]

# BSE plot
plt.figure(layout='constrained', figsize=(16, 4))
for sample_dir in sample_dirs:
    bse = np.loadtxt(f'./data/{sample_dir}/bse_eps_eshift_{use_eshift}.csv', delimiter=',')
    nk_bse = eps2nk(bse[:, 1], bse[:, 2])
    
    plt.subplot(141)
    plt.plot(bse[:, 0], bse[:, 1], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'real($\epsilon$)', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(142)
    plt.plot(bse[:, 0], bse[:, 2], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'imag($\epsilon$)', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(143)
    plt.plot(bse[:, 0], nk_bse[0], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'$n$', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(144)
    plt.plot(bse[:, 0], nk_bse[1], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'$\kappa$', size=24)
    plt.axis([0, 10, None, None])
plt.suptitle('BSE calculation')
plt.draw()
plt.pause(0.1)

# linear plot
plt.figure(layout='constrained', figsize=(15, 5))
for i, sample_dir in enumerate(sample_dirs_linear):
    linear = np.loadtxt(f'./data/{sample_dir}/{sample_names_linear[i]}', delimiter=',')
    nk_linear = eps2nk(linear[:, 3], linear[:, 4])
    
    plt.subplot(141)
    plt.plot(linear[:, 0], linear[:, 3], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'real($\epsilon$)', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(142)
    plt.plot(linear[:, 0], linear[:, 4], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'imag($\epsilon$)', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(143)
    plt.plot(linear[:, 0], nk_linear[0], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'$n$', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(144)
    plt.plot(linear[:, 0], nk_linear[1], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'$\kappa$', size=24)
    plt.axis([0, 10, None, None])
plt.suptitle('Linear response')
plt.draw()
plt.pause(0.1)

# BSE+ plot
plt.figure(layout='constrained', figsize=(15, 5))
for sample_dir in sample_dirs:
    eps_bse_plus = get_bse_plus(f'./data/{sample_dir}/', range(10), 101, use_eshift=use_eshift)
    nk_bse_plus = eps2nk(eps_bse_plus[1], eps_bse_plus[2])
    
    plt.subplot(141)
    plt.plot(eps_bse_plus[0], eps_bse_plus[1], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'real($\epsilon$)', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(142)
    plt.plot(eps_bse_plus[0], eps_bse_plus[2], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'imag($\epsilon$)', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(143)
    plt.plot(eps_bse_plus[0], nk_bse_plus[0], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'$n$', size=24)
    plt.axis([0, 10, None, None])
    
    plt.subplot(144)
    plt.plot(eps_bse_plus[0], nk_bse_plus[1], label=sample_dir, lw=2)
    plt.legend()
    plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
    plt.ylabel(r'$\kappa$', size=24)
    plt.axis([0, 10, None, None])
plt.suptitle('BSE+ response')
plt.draw()
plt.pause(0.1)


"""bse_rpa = np.loadtxt(f'{base_dir}bse_eps_rpa.csv', delimiter=',')
bse = np.loadtxt(f'{base_dir}bse_eps.csv', delimiter=',')
linear = np.loadtxt(f'{base_dir}linear_eps.csv', delimiter=',')
nk_linear = eps2nk(linear[:, 3], linear[:, 4])
nk_rpa = eps2nk(bse_rpa[:, 3], bse_rpa[:, 4])
nk_bse = eps2nk(bse[:, 1], bse[:, 2])

bsepl_data = np.load(f'{base_dir}bse_plus_chi.npy')
bsepl_eps = 1 - np.pi * 4 * bsepl_data[:, 0, 0]
bsepl_x = np.linspace(0, 50, 5001)
bsepl_nk = eps2nk(bsepl_eps.real, bsepl_eps.imag)

plt.figure()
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
plt.pause(0.1)

plt.figure()
plt.plot(bse_rpa[:, 0], nk_rpa[1], label='RPA', lw=2)
plt.plot(bse[:, 0], nk_bse[1], label='BSE', lw=2)
plt.plot(bsepl_x, bsepl_nk[1], label='BSE+', lw=2)
plt.plot(linear[:, 0], nk_linear[1], label='Linear', lw=2)
plt.xlabel(r'$\hbar\omega\;[eV]$', size=24)
plt.ylabel(r'$\kappa$', size=24)
plt.xticks(size=20)
plt.yticks(size=20)
plt.tight_layout()
plt.axis([0, 10, None, None])
plt.legend()
plt.draw()
plt.pause(0.1)


plt.figure(figsize=(7, 5))
plt.plot(linear[:, 0], linear[:, 3], '-k', label=r'$\mathrm{Re}\epsilon(\omega)$')
plt.plot(linear[:, 0], linear[:, 4], '-r', label=r'$\mathrm{Im}\epsilon(\omega)$')

plt.title('Dielectric function of Si')
plt.legend()
plt.xlabel('Energy (eV)', fontsize=14)
plt.ylabel(r'$\epsilon$', fontsize=18)

ax = plt.gca()


def y(e):
    x = linear[:, 0]
    i = (x < e).sum()
    return linear[i, 4]


# data from G.Kresse, PRB 73, 045112 (2006)
for name, e in zip("E_0 E_1 E_2 E_0' E_1'".split(),
                   [2.53, 2.71, 3.72, 3.08, 4.50]):
    arr = plt.arrow(e, y(e) + 4.0, 0, -3,
                    width=0.01, head_width=0.1, head_length=1)
    ax.add_patch(arr)
    plt.text(e, y(e) + 4, '$' + name + '$')

plt.xlim(0, 6)
plt.ylim(0, 60)
plt.draw()
plt.pause(0.1)"""

input()