import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle
import numpy as np
import matplotlib.pyplot as plt

from ase.io import read, write


base_dir = './data'

dos_si2 = np.loadtxt(f'{base_dir}/si2.na0.q0/qe-dos/dos.dat')
atoms = read(f'{base_dir}/si2.na0.q0/qe-dos/pw_nscf.k17.out', format='espresso-out')
fermi_si2 = atoms.calc.get_fermi_level()
dos_si2[:, 0] = dos_si2[:, 0] - fermi_si2
dos_si2[:, 1] = dos_si2[:, 1] / 2.

cell_dirs = [
    ['si8.na0.q0',
    'si8.na1.int.tetra.q0',
    'si7.na1.sub.q0',],
    ['si16.na0.q0',
    'si16.na1.int.tetra.q0',
    'si15.na1.sub.q0',],
    ['si54.na0.q0',
    'si54.na1.int.tetra.q0',
    'si53.na1.sub.q0',],
    ['si64.na0.q0',
    'si64.na1.int.tetra.q0',
    'si63.na1.sub.q0',],
    ['si128.na0.q0',
    'si128.na1.int.tetra.q0',
    'si127.na1.sub.q0',],
    ['si216.na0.q0',
    'si216.na1.int.tetra.q0',
    'si215.na1.sub.q0',],
    ['si512.na0.q0',
    'si512.na1.int.tetra.q0',
    'si511.na1.sub.q0',],
]
dos_cells = []
for loc_type_dirs in cell_dirs:
    loc_types = []
    for cell_dir in loc_type_dirs:
        if os.path.exists(f'{base_dir}/{cell_dir}/qe-dos/dos.dat'):
            with open(f'{base_dir}/{cell_dir}/expt_params.pkl', 'rb') as f:
                expt_params = pickle.load(f)
            
            dos_data = np.loadtxt(f'{base_dir}/{cell_dir}/qe-dos/dos.dat')
            atoms = read(f'{base_dir}/{cell_dir}/qe-dos/pw_nscf.k{expt_params["qe_dos_k_nscf"][0]}.out', format='espresso-out')
            fermi = atoms.calc.get_fermi_level()
            
            dos_data[:, 0] = dos_data[:, 0] - fermi
            dos_data[:, 1] = dos_data[:, 1] / (expt_params['n_Si'] + expt_params['n_Na'])
            loc_types.append(dos_data)
    dos_cells.append(loc_types)
    
print(len(dos_cells), len(dos_cells[6]))

# plot DOS for different cell sizes
plt.figure(figsize=(16, 8))
plt.subplot(2, 4, 1)
plt.plot(dos_si2[:, 0], dos_si2[:, 1], label='si2')
plt.axvline(x=0, linewidth=0.5, linestyle='--')
plt.legend()
for i in range(len(dos_cells)):
    plt.subplot(2, 4, i + 2)
    for j, dos in enumerate(dos_cells[i]):
        plt.plot(dos[:, 0], dos[:, 1], label=cell_dirs[i][j])
    plt.axvline(x=0, linewidth=0.5, linestyle='--')
    plt.legend()
plt.draw()
plt.pause(0.1)


plt.figure(figsize=(18, 6))
for j in range(3):
    plt.subplot(1, 3, j + 1)
    plt.plot(dos_si2[:, 0], dos_si2[:, 1], label='si2')
    for i in range(len(dos_cells)):
        if len(dos_cells[i]) == 3:
            plt.plot(dos_cells[i][j][:, 0], dos_cells[i][j][:, 1], label=cell_dirs[i][j])
    plt.axvline(x=0, linewidth=0.5, linestyle='--')
    plt.legend()
plt.draw()
plt.pause(0.1)

input()
