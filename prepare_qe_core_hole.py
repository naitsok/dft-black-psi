#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import pickle
import json
import numpy as np

from ase.io import read
from ase.neighborlist import neighbor_list
from ase.parallel import parprint, paropen


base_name = 'core_hole_wfs'
epsilon = 11.7
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

atoms = read(f'{base_dir}/qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
atoms_ch = read(f'{base_dir}/qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
# Getting atom indices to calculate core hole energy for
core_hole_indices = []
core_hole_dist = []
if expt_params['n_Na'] == 0:
    atoms_ch[0].symbol = 'Se'
else:
    # Find Na atom and get Si indices close to it
    na_idx = int(np.where(np.array(atoms.get_chemical_symbols()) == 'Na')[0][0])
    i_idx, j_idx, dist = neighbor_list('ijd', atoms, cutoff=4.0)
    unique_si_dist, unique_si_idx = np.unique(dist.round(decimals=6)[i_idx == na_idx], return_index=True)
    
    core_hole_indices = np.array(j_idx[i_idx == na_idx][unique_si_idx])
    core_hole_dist = np.array(dist.round(decimals=6)[i_idx == na_idx][unique_si_idx])
    core_hole_dist = np.append(core_hole_dist, atoms.get_distance(0, na_idx).round(decimals=6))
    
    atoms_ch[core_hole_indices[0]].symbol = 'Se'
    


    
