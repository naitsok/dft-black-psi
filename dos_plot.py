import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from settings import get_current_setup

import numpy as np
import matplotlib.pyplot as plt


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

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