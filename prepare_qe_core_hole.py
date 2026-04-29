#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle
import json
import numpy as np

from ase.io import read, write
from ase.build import bulk
from ase.neighborlist import neighbor_list
from ase.parallel import parprint, paropen


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""
    

def prepare_qe_core(base_dir, expt_params, defect_atom, k):
    atoms = read(f'{base_dir}/qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
    atoms_ch = read(f'{base_dir}/qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
    # Getting atom indices to calculate core hole energy for
    core_hole_indices = []
    core_hole_dist = []
    if expt_params[f'n_{defect_atom}'] == 0:
        atoms_ch[0].symbol = 'Se'
    else:
        # Find Na atom and get Si indices close to it
        def_idx = int(np.where(np.array(atoms.get_chemical_symbols()) == defect_atom)[0][0])
        i_idx, j_idx, dist = neighbor_list('ijd', atoms, cutoff=4.0)
        unique_si_dist, unique_si_idx = np.unique(dist.round(decimals=6)[i_idx == def_idx], return_index=True)
        
        core_hole_indices = np.array(j_idx[i_idx == def_idx][unique_si_idx])
        core_hole_dist = np.array(dist.round(decimals=6)[i_idx == def_idx][unique_si_idx])
        core_hole_dist = np.append(core_hole_dist, atoms.get_distance(0, def_idx).round(decimals=6))
        
        print('Distance to defect atom: ', core_hole_dist[0])
        atoms_ch[core_hole_indices[0]].symbol = 'Se'
        
    expt_params['qe_core_nb_scf'] = (expt_params['n_Si'] * 4 // 2 + expt_params[f'n_{defect_atom}']) * 2
    expt_params['qe_core_k_scf'] = [k, k, k]
    
    if defect_atom == 'Na':
        expt_params['qe_core_ecut'] = 40
        expt_params['qe_core_ecutrho'] = 320
    if defect_atom == 'K':
        expt_params['qe_core_ecut'] = 60
        expt_params['qe_core_ecutrho'] = 480
    
    qe_core_dir = f'{base_dir}/qe-core/'
    if not os.path.exists(qe_core_dir):
        os.mkdir(qe_core_dir)
        
    # ground state calculation input file
    pseudos = { 'Si': 'Si.pbe-nc2.UPF' }
    if expt_params[f'n_{defect_atom}'] > 0:
        pseudos[defect_atom] = f'{defect_atom}.pbe-nc2.UPF'
        
    input_data = {
        'CONTROL': {
            'calculation': 'scf',
            'prefix': 'si_ground',
            'restart_mode': 'from_scratch',
            'outdir': './wfs/',
            'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/2p-hole/',
            'verbosity': 'high', 
        },
        'SYSTEM' : {
            'ecutwfc': expt_params["qe_core_ecut"],
            'ecutrho': expt_params['qe_core_ecutrho'],
            'nbnd': expt_params['qe_core_nb_scf'],
            'nosym': True,
        },
        'ELECTRONS': {
            'mixing_beta': 0.6,
            'conv_thr': 1e-8,
        },
    }
    
    if expt_params[f'n_{defect_atom}'] > 0:
        pseudos[defect_atom] = f'{defect_atom}.pbe-nc2.UPF'
        # smearing is a must because system with Na becomes metallic
        input_data['SYSTEM']['occupations'] = 'smearing'
        input_data['SYSTEM']['smearing'] = 'mv'
        input_data['SYSTEM']['degauss'] = 0.02
    
    print(pseudos)
    write(f'{qe_core_dir}scf_ground.k{k}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_core_k_scf'], format='espresso-in')
    
    # ground state with valence hole
    input_data['CONTROL']['prefix'] = 'si_ground_vh'
    input_data['SYSTEM']['tot_charge'] = 1
    # smearing is needed for valence hole
    input_data['SYSTEM']['occupations'] = 'smearing'
    input_data['SYSTEM']['smearing'] = 'mv'
    input_data['SYSTEM']['degauss'] = 0.02
    write(f'{qe_core_dir}scf_ground_vh.k{k}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_core_k_scf'], format='espresso-in')
    
    # excited state calculation input file
    pseudos['Se'] = 'Si.pbe-nc2-2p-hole.UPF'
    input_data['CONTROL']['prefix'] = 'si_excited'
    input_data['SYSTEM']['tot_charge'] = 1
        
    write(f'{qe_core_dir}scf_excited.k{k}.in', atoms_ch, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_core_k_scf'], format='espresso-in')
    
    with open(f'{qe_core_dir}scf_excited.k{k}.in', 'r') as f:
        excited_in = f.read().replace('Se', 'Sih')
        excited_in = excited_in.replace('78.971', '28.085')
        
    with open(f'{qe_core_dir}scf_excited.k{k}.in', 'w') as f:
        print(excited_in, file=f)
        
    with open(f'{base_dir}/expt_params.pkl', 'wb') as f:
        pickle.dump(expt_params, f)
        
        
    n_nodes = 1 if expt_params['n_Si'] <= 216 else 2
        
    k_par = 1
    if k > 1:
        k_par = ((k // 2) * 2) ** 3
        if k_par > 32:
            k_par = 32
        
    # jobs file templates
    job_header = (f"""#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=medium
#SBATCH --time=10:00:00
#SBATCH --nodes={n_nodes}
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --account=project_2016203
"""
"""
    
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
    
module purge
module load quantum-espresso/7.5\n
""")
    
    with open(f'{qe_core_dir}pw_scf.k{k}.sh', 'w') as f:
         print(job_header, file=f)
         print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./scf_ground.k{k}.in > ./scf_ground.k{k}.out', file=f)
         print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./scf_excited.k{k}.in > ./scf_excited.k{k}.out', file=f)
         
    # ground state and post-processing for velance hole
    with open(f'{qe_core_dir}pw_pp_vh.k{k}.sh', 'w') as f:
         print(job_header, file=f)
         print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./scf_ground_vh.k{k}.in > ./scf_ground_vh.k{k}.out', file=f)
         print(f'srun pp.x -nk {k_par} -nb 1 -ntg 1 -i ./pp_ground_vh.k{k}.in > ./pp_ground_vh.k{k}.out', file=f)
         
         
    # post processing for FNV correction
    with open(f'{qe_core_dir}pp_ground.k{k}.in', 'w') as f:
        print("""&INPUTPP
   prefix = 'si_ground',
   outdir = './wfs/',
   filplot = 'si_ground.dat',
   plot_num = 11            ! 11 = Total electrostatic potential
/
&PLOT
   nfile = 1,
   filepp(1) = 'si_ground.dat',
   weight(1) = 1.0,
   iflag = 3,               ! 3 = 3D format
   output_format = 6,       ! 6 = Gaussian cube format (.cube)
   fileout = 'si_ground.cube'
/""", file=f)
        
    with open(f'{qe_core_dir}pp_ground_vh.k{k}.in', 'w') as f:
        print("""&INPUTPP
   prefix = 'si_ground_vh',
   outdir = './wfs/',
   filplot = 'si_ground_vh.dat',
   plot_num = 11            ! 11 = Total electrostatic potential
/
&PLOT
   nfile = 1,
   filepp(1) = 'si_ground_vh.dat',
   weight(1) = 1.0,
   iflag = 3,               ! 3 = 3D format
   output_format = 6,       ! 6 = Gaussian cube format (.cube)
   fileout = 'si_ground_vh.cube'
/""", file=f)
        
    with open(f'{qe_core_dir}pp_excited.k{k}.in', 'w') as f:
        print("""&INPUTPP
   prefix = 'si_excited',
   outdir = './wfs/',
   filplot = 'si_excited.dat',
   plot_num = 11            ! 11 = Total electrostatic potential
/
&PLOT
   nfile = 1,
   filepp(1) = 'si_excited.dat',
   weight(1) = 1.0,
   iflag = 3,               ! 3 = 3D format
   output_format = 6,       ! 6 = Gaussian cube format (.cube)
   fileout = 'si_excited.cube'
/""", file=f)
        
    with open(f'{qe_core_dir}ave_ground.k{k}.in', 'w') as f:
        print("""1
si_ground.dat   ! The filplot from step 2
1.0             ! Scale factor
3000            ! Number of points for interpolation
3               ! The direction to average over (3 = z-axis)
3.0             ! Macroscopic average window (usually the bond length or layer distance)""", file=f)
        
    with open(f'{qe_core_dir}ave_excited.k{k}.in', 'w') as f:
        print("""1
si_excited.dat   ! The filplot from step 2
1.0             ! Scale factor
3000            ! Number of points for interpolation
3               ! The direction to average over (3 = z-axis)
3.0             ! Macroscopic average window (usually the bond length or layer distance)""", file=f)
        
    with open(f'{qe_core_dir}fnv.k{k}.sh', 'w') as f:
        print("""#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=medium
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --account=project_2016203

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
    
module purge
module load quantum-espresso/7.5\n
""", file=f)
        print(f"""
srun pp.x -nk {k_par} -nb 1 -ntg 1 -i ./pp_ground.k{k}.in > ./pp_ground.k{k}.out
srun pp.x -nk {k_par} -nb 1 -ntg 1 -i ./pp_excited.k{k}.in > ./pp_excited.k{k}.out
""", file=f)
        
    with open(f'{qe_core_dir}fnv_ave.k{k}.sh', 'w') as f:
        print("""#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=medium
#SBATCH --time=10:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH --account=project_2016203

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
    
module purge
module load quantum-espresso/7.5\n
""", file=f)
        print(f"""
srun average.x -i ./ave_ground.k{k}.in > ./ave_ground.k{k}.out
srun average.x -i ./ave_excited.k{k}.in > ./ave_excited.k{k}.out
""", file=f)
         
         
def prepare_qe_core_all(base_dir, sc_sizes, cubic_types, kpts, loc_type, defect_atom, charge):
    a0 = 5.431
    
    for sc_size, cubic, k in zip(sc_sizes, cubic_types, kpts):
        atoms = bulk('Si', 'diamond', a=a0, cubic=cubic)
        atoms = atoms.repeat((sc_size, sc_size, sc_size))
        
        n_Si = atoms.get_chemical_symbols().count("Si")
        n_Def = 0
        if loc_type == LocType.SUBSTITUTIONAL:
            n_Si = n_Si - 1; n_Def = 1
        if loc_type == LocType.INTERSTITIAL_TETRAHEDRAL:
            n_Def = 1
        
        expt_dir = f'{base_dir}si{n_Si}.{defect_atom.lower()}{n_Def}.{loc_type}q{charge}'
        with open(f'{expt_dir}/expt_params.pkl', 'rb') as f:
            expt_params = pickle.load(f)
            
        prepare_qe_core(expt_dir, expt_params, defect_atom, k)
    

if __name__ == '__main__':
    base_dir, base_dir_local, expt_params, mixer = get_current_setup()
    base_dir = base_dir_local
    k = 6
    # prepare_qe_core(base_dir, expt_params, k)
    
    base_dir = './data/'
    sc_sizes = [1, 2, 3, 4, 1, 2, 3, 4,] # 5]
    cubic_types = [False, False, False, False, True, True, True, True, True]
    kpts = [9, 7, 5, 3, 7, 5, 3, 1, 1]
    prepare_qe_core_all(base_dir, sc_sizes, cubic_types, kpts, LocType.BULKSi, 'Na', 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4] #, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [7, 5, 3, 7, 5, 3, 1, 1]
    prepare_qe_core_all(base_dir, sc_sizes, cubic_types, kpts, LocType.SUBSTITUTIONAL, 'Na', 0)
    prepare_qe_core_all(base_dir, sc_sizes, cubic_types, kpts, LocType.SUBSTITUTIONAL, 'K', 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4] #, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [7, 5, 3, 7, 5, 3, 1] #, 1]
    prepare_qe_core_all(base_dir, sc_sizes, cubic_types, kpts, LocType.INTERSTITIAL_TETRAHEDRAL, 'Na', 0)
    prepare_qe_core_all(base_dir, sc_sizes, cubic_types, kpts, LocType.INTERSTITIAL_TETRAHEDRAL, 'K', 0)