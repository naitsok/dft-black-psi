import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup

import os
import pickle

from ase import Atom
from ase.build import bulk
from ase.io import read, write
from pymatgen.io.espresso.outputs import PWxml


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""


def prepare_qe_eps(base_dir, expt_params, k):

    # number of occupied bands
    expt_params['qe_eps_nb_scf'] = (expt_params['n_Si'] * 4 // 2 + expt_params['n_Na']) * 2
    expt_params['qe_eps_nb_nscf'] = expt_params['qe_eps_nb_scf'] * 2
    k_nscf = k * 2 - 1
    expt_params['qe_eps_k_scf'] = [k, k, k]
    expt_params['qe_eps_k_nscf'] = [k_nscf, k_nscf, k_nscf]
    expt_params['qe_eps_ecut'] = 40
    # default ecutwho = 4 * ecut, this is good value for norm-concerving PP
    # according to pw.x docs
    expt_params['qe_eps_ecutrho'] = 4 * expt_params['qe_eps_ecut']
    prefix = f'eps_k{k}_kn{k_nscf}'
    
    if 'qe_relax_prefix' in expt_params and \
        os.path.exists(f"{base_dir}qe-relax/wfs/{expt_params['qe_relax_prefix']}.xml"):
        
        print("Found and used XML file.")
        xml = PWxml(f"{base_dir}qe-relax/wfs/{expt_params['qe_relax_prefix']}.xml")
        xml.initial_structure.to(filename=f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_initial.cif', fmt='cif')
        xml.final_structure.to(filename=f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif', fmt='cif')
        
        atoms = read(f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
        
    elif os.path.exists(f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif'):
        print("Found and used *_final.cif")
        atoms = read(f'{base_dir}qe-relax/{expt_params["qe_relax_prefix"]}_final.cif')
    else:
        atoms = read(f'{base_dir}atoms.cif')
    
    qe_eps_dir = f'{base_dir}qe-eps/'
    if not os.path.exists(qe_eps_dir):
        os.mkdir(qe_eps_dir)
    
    pseudos = { 'Si': 'Si.NC.UPF' }
    if expt_params['n_Na'] > 0:
        pseudos['Na'] = 'Na.NC.UPF'
    
    # Self-consistent calculation
    input_data = {
        'CONTROL': {
            'calculation': 'scf',
            'restart_mode': 'from_scratch',
            'prefix': prefix,
            'outdir': './wfs/',
            'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
            'verbosity': 'high', 
        },
        'SYSTEM' : {
            'ecutwfc': expt_params["qe_eps_ecut"],
            'ecutrho': expt_params['qe_eps_ecutrho'],
            'nbnd': expt_params['qe_eps_nb_scf'],
            'nosym': True,
            'noinv': True,
        },
        'ELECTRONS': {
            'mixing_beta': 0.6,
            'conv_thr': 1e-8,
        },
    }
    
    if expt_params['n_Na'] > 0:
        pseudos['Na'] = 'Na.US.UPF'
        # smearing is a must because system with Na becomes metallic
        input_data['SYSTEM']['occupations'] = 'smearing'
        input_data['SYSTEM']['smearing'] = 'mv'
        input_data['SYSTEM']['degauss'] = 0.05
    
    write(f'{qe_eps_dir}pw_scf.k{k}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_eps_k_scf'], format='espresso-in')
        
    # Non-self-consistent calculation with a finer mesh
    input_data = {
        'CONTROL': {
            'calculation': 'nscf',
            'prefix': prefix,
            'outdir': './wfs/',
            'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/',
            'verbosity': 'high', 
        },
        'SYSTEM' : {
            'ecutwfc': expt_params["qe_eps_ecut"],
            'ecutrho': expt_params['qe_eps_ecutrho'],
            'nbnd': expt_params['qe_eps_nb_nscf'],
            'nosym': True,
            'noinv': True,
        },
        'ELECTRONS': {
            'mixing_beta': 0.6,
            'conv_thr': 1e-8,
        },
    }
    
    if expt_params['n_Na'] > 0:
        pseudos['Na'] = 'Na.US.UPF'
        # smearing is a must because system with Na becomes metallic
        input_data['SYSTEM']['occupations'] = 'smearing'
        input_data['SYSTEM']['smearing'] = 'mv'
        input_data['SYSTEM']['degauss'] = 0.05
    
    write(f'{qe_eps_dir}pw_nscf.k{k_nscf}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_eps_k_nscf'], format='espresso-in')
    
    # File for epsilon calculation
    with open(f'{qe_eps_dir}eps.k{k}.kn{k_nscf}.in', 'w') as f:
        print(
    f"""&inputpp
      outdir = "./wfs/"
      prefix = "{prefix}"
      calculation = "eps"
    /
    
    &energy_grid
      smeartype = "gauss"
      intersmear = 0.15
      intrasmear = 0.0
      wmin =  0.0
      wmax = 10.0
      nw = 1000
    /
    """, file=f)
        
    # File for jdos calculation
    with open(f'{qe_eps_dir}jdos.k{k}.kn{k_nscf}.in', 'w') as f:
        print(
    f"""&inputpp
      outdir = "./wfs/"
      prefix = "{prefix}"
      calculation = "jdos"
    /
    
    &energy_grid
      smeartype  = "gauss"
      intersmear = 0.15
      intrasmear = 0.0
      wmin       = 0.0
      wmax       = 10.0
      nw         = 1000
      shift      = 0.0
    /
    """, file=f)
    
    with open(f'{base_dir}expt_params.pkl', 'wb') as f:
        pickle.dump(expt_params, f)
        
    n_nodes = 1 if expt_params['n_Si'] <= 216 else 2
    
    k_par = k ** 3
    if k_par > 64:
        k_par = 64
        
    # jobs file templates
    job_header = (f"""#!/bin/bash
#SBATCH --partition=medium
#SBATCH --time=10:00:00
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
    with open(f'{qe_eps_dir}pw_scf.k{k}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./pw_scf.k{k}.in > ./pw_scf.k{k}.out', file=f)
        
    with open(f'{qe_eps_dir}pw_nscf.k{k_nscf}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./pw_nscf.k{k_nscf}.in > ./pw_nscf.k{k_nscf}.out', file=f)
    
    with open(f'{qe_eps_dir}eps.k{k}.kn{k_nscf}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun epsilon.x -nk {k_par} -nb 1 -i ./eps.k{k}.kn{k_nscf}.in > ./eps.k{k}.kn{k_nscf}.out', file=f)
    
    with open(f'{qe_eps_dir}jdos.k{k}.kn{k_nscf}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun epsilon.x -nk {k_par} -nb 1 -i ./jdos.k{k}.kn{k_nscf}.in > ./jdos.k{k}.kn{k_nscf}.out', file=f)
        

def prepare_qe_eps_all(base_dir, sc_sizes, cubic_types, kpts, na_type, charge):
    a0 = 5.431
    
    for sc_size, cubic, k in zip(sc_sizes, cubic_types, kpts):
        atoms = bulk('Si', 'diamond', a=a0, cubic=cubic)
        atoms = atoms.repeat((sc_size, sc_size, sc_size))
        
        n_Si = atoms.get_chemical_symbols().count("Si")
        n_Na = 0
        if na_type == NaType.SUBSTITUTIONAL:
            n_Si = n_Si - 1; n_Na = 1
        if na_type == NaType.INTERSTITIAL_TETRAHEDRAL:
            n_Na = 1
        
        expt_dir = f'{base_dir}si{n_Si}.na{n_Na}.{na_type}q{charge}/'
        with open(f'{expt_dir}expt_params.pkl', 'rb') as f:
            expt_params = pickle.load(f)
            
        prepare_qe_eps(expt_dir, expt_params, k)
    
    
if __name__ == '__main__':
    base_dir, base_dir_local, expt_params, mixer = get_current_setup()
    base_dir = base_dir_local
    k = 6
    # prepare_qe_dos(base_dir, expt_params, k)
    
    base_dir = './data/'
    sc_sizes = [1, 2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, False, True, True, True, True, True]
    kpts = [7, 5, 3, 1, 5, 3, 1, 1, 1]
    prepare_qe_eps_all(base_dir, sc_sizes, cubic_types, kpts, NaType.BULKSi, 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [5, 3, 1, 5, 3, 1, 1, 1]
    prepare_qe_eps_all(base_dir, sc_sizes, cubic_types, kpts, NaType.SUBSTITUTIONAL, 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [5, 3, 1, 5, 3, 1, 1, 1]
    prepare_qe_eps_all(base_dir, sc_sizes, cubic_types, kpts, NaType.INTERSTITIAL_TETRAHEDRAL, 0)