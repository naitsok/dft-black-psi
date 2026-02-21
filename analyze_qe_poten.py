#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle
import numpy as np
import matplotlib.pyplot as plt

from ase import Atom
from ase.build import bulk
from ase.io import read, write

from pymatgen.io.espresso.outputs import PWxml


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""
    
    
from ase.io import read, write


base_dir = './data'

dos_si2 = np.loadtxt(f'{base_dir}/si2.na0.q0/qe-dos/dos.dat')
atoms = read(f'{base_dir}/si2.na0.q0/qe-dos/pw_scf.k9.out', format='espresso-out')
pot_en_si2_scf = atoms.get_potential_energy() / 2.
mu_si = pot_en_si2_scf

mu_na = -95.34574032 * 13.605703976 # eV
print(mu_si, mu_na)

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

pot_en_scf = []
for loc_type_dirs in cell_dirs:
    loc_types_scf = []
    for cell_dir in loc_type_dirs:
        if os.path.exists(f'{base_dir}/{cell_dir}/qe-dos/dos.dat'):
            with open(f'{base_dir}/{cell_dir}/expt_params.pkl', 'rb') as f:
                expt_params = pickle.load(f)
            
            atoms = read(f'{base_dir}/{cell_dir}/qe-dos/pw_scf.k{expt_params["qe_dos_k_scf"][0]}.out', format='espresso-out')
            
            loc_types_scf.append(atoms.get_potential_energy())
    
    if len(loc_types_scf) == 3:
        pot_en_scf.append(loc_types_scf)

pot_en_scf = np.array(pot_en_scf).T
print(pot_en_scf / 13.605703976)
pot_en_scf[1, :] = pot_en_scf[1, :] - pot_en_scf[0, :] - mu_na
pot_en_scf[2, :] = pot_en_scf[2, :] - pot_en_scf[0, :] + mu_si - mu_na
pot_en_scf[0, :] = pot_en_scf[0, :] / np.array([8, 16, 54, 64])
print(pot_en_scf / 13.605703976)

defect_types = ['Si', 'Na int', 'Na sub']
pot_en_scf = dict(zip(defect_types, pot_en_scf))

sc_sizes = ['8', '16', '54', '64'] #, '128', '216', '512']
# sc_sizes = sc_sizes[:len(pot_en_scf.keys())]

width = 0.25; multiplier = 0
x = np.arange(len(sc_sizes))

fig, ax = plt.subplots(figsize=(8, 6), layout='constrained')

for attrib, meas in pot_en_scf.items():
    offset = width * multiplier
    rects = ax.bar(x + offset, meas, width, label=attrib)
    ax.bar_label(rects, padding=3)
    multiplier += 1
    
ax.set_ylabel('Potential energy [Ry]')
ax.set_title('SCF calculation')
ax.set_xticks(x + width, sc_sizes)
ax.legend(ncols=3)

plt.draw()
plt.pause(0.1)

input()
    


