import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle
import numpy as np

from ase import Atom
from ase.build import bulk
from ase.io import read, write


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""


def prepare_qe_relax(base_dir, expt_params, defect_atom, k):
    
    expt_params['qe_relax_k'] = [k, k, k]
    # these are suggested cutoffs for efficienty SPPP
    if defect_atom == 'Na':
        expt_params['qe_relax_ecut'] = 40
        expt_params['qe_relax_ecutrho'] = 320
    if defect_atom == 'K':
        expt_params['qe_relax_ecut'] = 60
        expt_params['qe_relax_ecutrho'] = 480
    
    expt_params['qe_relax_prefix'] = f'relax_k{k}'
    
    # for now does not handle charged defects
    atoms = read(f'{base_dir}atoms.cif')
    atoms.rattle(0.005)
    
    qe_relax_dir = f'{base_dir}qe-relax/'
    if not os.path.exists(qe_relax_dir):
        os.mkdir(qe_relax_dir)
    
    pseudos = { 'Si': 'Si.US.UPF' }
    
    input_data = {
        'CONTROL': {
            'calculation': 'vc-relax',
            'prefix': expt_params['qe_relax_prefix'],
            'restart_mode': 'from_scratch',
            'outdir': './wfs/',
            'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
            'verbosity': 'high',
            'etot_conv_thr': 1e-6,
            'forc_conv_thr': 1e-5,
            'nstep': 200,
        },
        'SYSTEM' : {
            'ecutwfc': expt_params["qe_relax_ecut"],
            'ecutrho': expt_params['qe_relax_ecutrho'],
        },
        'ELECTRONS': {
            'mixing_beta': 0.6,
            'conv_thr': 1e-8,
            'diagonalization': 'david',
        },
        'IONS': {
            'ion_dynamics': 'bfgs', # bfgs (default), damp
        },
        'CELL': {
            'cell_dofree': 'all',
            'press_conv_thr': 0.2, # default is 0.5
        }
    }
    
    if expt_params[f'n_{defect_atom}'] > 0:
        pseudos[defect_atom] = f'{defect_atom}.US.UPF'
        # smearing is a must because system with Na becomes metallic
        input_data['SYSTEM']['nosym'] = True
        input_data['SYSTEM']['occupations'] = 'smearing'
        input_data['SYSTEM']['smearing'] = 'mv'
        input_data['SYSTEM']['degauss'] = 0.02
    
    write(f'{qe_relax_dir}relax.k{k}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_relax_k'], format='espresso-in')
    
    n_nodes = 1 if expt_params['n_Si'] <= 216 else 2
    
    # koffset = [0, 0, 0]
    # if k % 1 == 0:
    #     koffset = [1, 1, 1]
    
    k_par = k ** 3
    if k_par > 64:
        k_par = 64
    # jobs file templates
    job_header = (f"""#!/bin/bash
#SBATCH --account=<project>
#SBATCH --partition=medium
#SBATCH --time=36:00:00
#SBATCH --nodes={n_nodes}
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --account=project_2016203"""
"""
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
    
module purge
module load quantum-espresso/7.5\n
    """)
    # this is exemplary sbatch file, set -nk, -nb, -ntg by hand in the file
    with open(f'{qe_relax_dir}relax.k{k}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun pw.x -nk {k_par} -nb 1 -ntb 1 -i ./relax.k{k}.in > ./relax.k{k}.out', file=f)
        
    with open(f'{base_dir}expt_params.pkl', 'wb') as f:
        pickle.dump(expt_params, f)
        
        
def prepare_qe_relax_all(base_dir, sc_sizes, cubic_types, kpts, loc_type, defect_atom, charge):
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
        
        expt_dir = f'{base_dir}si{n_Si}.{defect_atom.lower()}{n_Def}.{loc_type}q{charge}/'
        with open(f'{expt_dir}expt_params.pkl', 'rb') as f:
            expt_params = pickle.load(f)
            
        prepare_qe_relax(expt_dir, expt_params, defect_atom, k)
        
    
if __name__ == '__main__':
    base_dir, base_dir_local, expt_params, mixer = get_current_setup()
    base_dir = base_dir_local
    k = 4
    # prepare_qe_relax(base_dir, expt_params, k)
    
    
    base_dir = './data/'
    sc_sizes = [1, 2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, False, True, True, True, True, True]
    kpts = [6, 4, 2, 1, 4, 2, 1, 1, 1]
    prepare_qe_relax_all(base_dir, sc_sizes, cubic_types, kpts, LocType.BULKSi, 'Na', 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [4, 2, 1, 4, 2, 1, 1, 1]
    prepare_qe_relax_all(base_dir, sc_sizes, cubic_types, kpts, LocType.SUBSTITUTIONAL, 'Na', 0)
    prepare_qe_relax_all(base_dir, sc_sizes, cubic_types, kpts, LocType.SUBSTITUTIONAL, 'K', 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [4, 2, 1, 4, 2, 1, 1, 1]
    prepare_qe_relax_all(base_dir, sc_sizes, cubic_types, kpts, LocType.INTERSTITIAL_TETRAHEDRAL, 'Na', 0)
    prepare_qe_relax_all(base_dir, sc_sizes, cubic_types, kpts, LocType.INTERSTITIAL_TETRAHEDRAL, 'K', 0)
    