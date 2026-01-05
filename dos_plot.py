import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import numpy as np
import matplotlib.pyplot as plt


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

gpaw_files = [
    'bse_plus_wfs',
    'bse_plus_wfs_fixed_high',
    'bse_plus_wfs_fixed_low',
    'bse_wfs',
    'bse_wfs_diag',
    'linear_wfs',
    'relax_stage2',
    # 'g0w0_bse_wfs_diag',
]

sample_dirs = [
    # 'si2.na0.q0',
    'si16.na0.q0',
]

# compare DOS from different GPAW calculators
plt.figure(figsize=(14, 6))
for gpaw_file in gpaw_files:
    dos_pw = np.loadtxt(f'{base_dir}{gpaw_file}_dos.dat')
    plt.plot(dos_pw[:,0], dos_pw[:,1], label=gpaw_file, linestyle='-')
plt.axvline(0, color='black', linestyle='--', label='Fermi Level')
plt.xlabel('Energy [eV]')
plt.ylabel('Density of States [states/eV]')
plt.title('Density of states for different calculators')
plt.legend()
plt.grid()
plt.draw()
plt.pause(0.1)

# plot different samples non-shifted and shifted DOS
base_dir = './data/'
plt.figure(figsize=(14, 6))
for sample_dir in sample_dirs:
    dos_pw = np.loadtxt(f'{base_dir}{sample_dir}/relax_stage2_dos.dat')
    plt.plot(dos_pw[:, 0], dos_pw[:, 1], label=sample_dir, linestyle='-')
plt.axvline(0, color='black', linestyle='--', label='Fermi Level')
plt.axvline(-0.25, color='black', linestyle='--')
plt.xlabel('Energy [eV]')
plt.ylabel('Density of States [states/eV]')
plt.title('Density of states for different samples')
plt.legend()
plt.grid()
plt.draw()
plt.pause(0.1)

plt.figure(figsize=(14, 6))
for sample_dir in sample_dirs:
    dos_pw = np.loadtxt(f'{base_dir}{sample_dir}/relax_stage2_dos_shifted.dat')
    plt.plot(dos_pw[:, 0], dos_pw[:, 1], label=sample_dir, linestyle='-')
plt.axvline(0, color='black', linestyle='--', label='Fermi Level')
plt.axvline(-0.25, color='black', linestyle='--')
plt.xlabel('Energy [eV]')
plt.ylabel('Density of States [states/eV]')
plt.title('Density of states shifted for different samples')
plt.legend()
plt.grid()
plt.draw()
plt.pause(0.1)

input()
