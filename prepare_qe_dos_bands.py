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

from pymatgen.io.espresso.outputs import PWxml


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""


def prepare_qe_dos(base_dir, expt_params, defect_atom, k):
    # number of occupied bands
    expt_params['qe_dos_nb_scf'] = (expt_params['n_Si'] * 4 // 2 + expt_params[f'n_{defect_atom}']) * 2
    expt_params['qe_dos_nb_nscf'] = expt_params['qe_dos_nb_scf'] # same in examples
    k_nscf = k * 2 - 1
    # if expt_params['n_Si'] > 216:
    #     k_nscf = 1
    expt_params['qe_dos_k_scf'] = [k, k, k]
    expt_params['qe_dos_k_nscf'] = [k_nscf, k_nscf, k_nscf]
    # In SPPP precision cutoffs are 100 and 800 for Na and 30 and 240 for Si
    # In SPPP efficiency cutoffs are 40 and 320 for Na and 30 and 240 for Si
    # In SPPP efficiency cutodds are 60 and 480 for K and 30 and 240 for Si
    if defect_atom == 'Na':
        expt_params['qe_dos_ecut'] = 40
        expt_params['qe_dos_ecutrho'] = 320
    if defect_atom == 'K':
        expt_params['qe_dos_ecut'] = 60
        expt_params['qe_dos_ecutrho'] = 480
        
    prefix = f'dos_k{k}_kn{k_nscf}'
    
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
        print("Found and used atoms.cif")
        atoms = read(f'{base_dir}atoms.cif')
        
    qe_dos_dir = f'{base_dir}qe-dos/'
    if not os.path.exists(qe_dos_dir):
        os.mkdir(qe_dos_dir)
        
    pseudos = { 'Si': 'Si.US.UPF' }
    if expt_params[f'n_{defect_atom}'] > 0:
        pseudos[defect_atom] = f'{defect_atom}.US.UPF'
        
    # Self-consistent calculation
    input_data = {
        'CONTROL': {
            'calculation': 'scf',
            'prefix': prefix,
            'restart_mode': 'from_scratch',
            'outdir': './wfs/',
            'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
            'verbosity': 'high', 
        },
        'SYSTEM' : {
            'ecutwfc': expt_params["qe_dos_ecut"],
            'ecutrho': expt_params['qe_dos_ecutrho'],
            'nbnd': expt_params['qe_dos_nb_scf'],
            'nosym': True,
        },
        'ELECTRONS': {
            'mixing_beta': 0.6,
            'conv_thr': 1e-8,
        },
    }
    
    if expt_params[f'n_{defect_atom}'] > 0:
        pseudos[defect_atom] = f'{defect_atom}.US.UPF'
        # smearing is a must because system with Na becomes metallic
        input_data['SYSTEM']['nosym'] = True
        input_data['SYSTEM']['occupations'] = 'smearing'
        input_data['SYSTEM']['smearing'] = 'mv'
        input_data['SYSTEM']['degauss'] = 0.02
    
    write(f'{qe_dos_dir}pw_scf.k{k}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_dos_k_scf'], format='espresso-in')
        
    # Non-self-consistent calculation with a finer mesh
    input_data['CONTROL']['calculation'] = 'nscf'
    input_data['SYSTEM']['nosym'] = True
    input_data['SYSTEM']['nbnd'] = expt_params['qe_dos_nb_nscf']
    if expt_params[f'n_{defect_atom}'] == 0:
        input_data['SYSTEM']['occupations'] = 'tetrahedra'
    
    write(f'{qe_dos_dir}pw_nscf.k{k_nscf}.in', atoms, input_data=input_data,
          pseudopotentials=pseudos, kpts=expt_params['qe_dos_k_nscf'], format='espresso-in')
        
    # DOS calculation
    with open(f'{qe_dos_dir}dos.k{k}.kn{k_nscf}.in', 'w') as f:
        print(
    f"""&DOS
  prefix='{prefix}',
  outdir='./wfs/',
  fildos='dos.dat',
  emin=-9.0,
  emax=16.0
/""",
    file=f)
        
    # PDOS calculation
    with open(f'{qe_dos_dir}pdos.k{k}.kn{k_nscf}.in', 'w') as f:
        print(
    f"""&PROJWFC
  prefix='{prefix}',
  outdir='./wfs/',
  filpdos='pdos.dat'
/""",
    file=f)
        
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
    # this is exemplary sbatch file, set -nk, -nb, -ntg by hand in the file
    with open(f'{qe_dos_dir}pw_scf.k{k}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./pw_scf.k{k}.in > ./pw_scf.k{k}.out', file=f)
        
    with open(f'{qe_dos_dir}pw_nscf.k{k_nscf}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./pw_nscf.k{k_nscf}.in > ./pw_nscf.k{k_nscf}.out', file=f)
        
    with open(f'{qe_dos_dir}dos.k{k}.kn{k_nscf}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun dos.x -nk {k_par} -nb 1 -i ./dos.k{k}.kn{k_nscf}.in > ./dos.k{k}.kn{k_nscf}.out', file=f)
        print(f'srun projwfc.x -nk {k_par} -nb 1 -i ./pdos.k{k}.kn{k_nscf}.in > ./pdos.k{k}.kn{k_nscf}.out', file=f)
        print(f'srun sumpdos.x *\\(Si\\)* > ./sum_pdos.k{k}.kn{k_nscf}_si.dat', file=f)
        print(f'srun sumpdos.x *\\(Si\\)*\\(s\\) > ./pdos.k{k}.kn{k_nscf}_si_s.dat', file=f)
        print(f'srun sumpdos.x *\\(Si\\)*\\(p\\) > ./pdos.k{k}.kn{k_nscf}_si_p.dat', file=f)
        if expt_params[f'n_{defect_atom}'] > 0:
            print(f'srun sumpdos.x *\\({defect_atom}\\)* > ./sum_pdos.k{k}.kn{k_nscf}_{defect_atom.lower()}.dat', file=f)
            print(f'srun sumpdos.x *\\({defect_atom}\\)*\\(s\\) > ./pdos.k{k}.kn{k_nscf}_{defect_atom.lower()}_s.dat', file=f)
            
    # bands calculation G - X
    input_data_bands = {
        'CONTROL': {
            'calculation': 'bands',
            'prefix': prefix,
            'restart_mode': 'from_scratch',
            'outdir': './wfs/',
            'pseudo_dir': '/projappl/project_2016203/dft-black-psi/pseudos/efficiency/',
            'verbosity': 'high', 
        },
        'SYSTEM' : {
            'ecutwfc': expt_params["qe_dos_ecut"],
            'ecutrho': expt_params['qe_dos_ecutrho'],
            'nbnd': expt_params['qe_dos_nb_scf'],
            'nosym': True,
        },
        'ELECTRONS': {
            'mixing_beta': 0.6,
            'conv_thr': 1e-8,
        },
    }
    
    write(f'{qe_dos_dir}pw_bands.k{k}.in', atoms, input_data=input_data_bands,
          pseudopotentials=pseudos, kpts=None, format='espresso-in')
    with open(f'{qe_dos_dir}pw_bands.k{k}.in', 'r') as f:
        pw_bands_in = f.read()
    pw_bands_in = pw_bands_in.replace('K_POINTS gamma\n\n', '')
    pw_bands_in = pw_bands_in + """
K_POINTS {crystal_b}
5
0.00000000000000 0.50000000000000 0.00000000000000 20 !L
0.00000000000000 0.00000000000000 0.00000000000000 30 !G
-0.50000000000000 0.00000000000000 -0.50000000000000 10 !X
-0.37500000000000 0.25000000000000 -0.37500000000000 30 !U
0.00000000000000 0.00000000000000 0.00000000000000 20 !G

"""
    with open(f'{qe_dos_dir}pw_bands.k{k}.in', 'w') as f:
        print(pw_bands_in, file=f)
    
    # bands calculation
    with open(f'{qe_dos_dir}bands.k{k}.in', 'w') as f:
        print(
    f"""&BANDS
  prefix='{prefix}',
  outdir='./wfs/',
  filband='bands.dat',
/""",
    file=f)
        
    with open(f'{qe_dos_dir}bands.k{k}.sh', 'w') as f:
        print(job_header, file=f)
        print(f'srun pw.x -nk {k_par} -nb 1 -ntg 1 -i ./pw_bands.k{k}.in > ./pw_bands.k{k}.out', file=f)
        print(f'srun bands.x -nk {k_par} -nb 1 -i ./bands.k{k}.in > ./bands.k{k}.out', file=f)
        
    with open(f'{base_dir}expt_params.pkl', 'wb') as f:
        pickle.dump(expt_params, f)
        
        
def prepare_qe_dos_all(base_dir, sc_sizes, cubic_types, kpts, loc_type, defect_atom, charge):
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
            
        prepare_qe_dos(expt_dir, expt_params, defect_atom, k)
    
    
if __name__ == '__main__':
    base_dir, base_dir_local, expt_params, mixer = get_current_setup()
    base_dir = base_dir_local
    k = 6
    # prepare_qe_dos(base_dir, expt_params, k)
    
    
    base_dir = './data/'
    sc_sizes = [1, 2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, False, True, True, True, True, True]
    kpts = [9, 7, 5, 3, 7, 5, 3, 1, 1]
    prepare_qe_dos_all(base_dir, sc_sizes, cubic_types, kpts, LocType.BULKSi, 'Na', 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [7, 5, 3, 7, 5, 3, 1, 1]
    prepare_qe_dos_all(base_dir, sc_sizes, cubic_types, kpts, LocType.SUBSTITUTIONAL, 'Na', 0)
    prepare_qe_dos_all(base_dir, sc_sizes, cubic_types, kpts, LocType.SUBSTITUTIONAL, 'K', 0)
    
    sc_sizes = [2, 3, 4, 1, 2, 3, 4, 5]
    cubic_types = [False, False, False, True, True, True, True, True]
    kpts = [7, 5, 3, 7, 5, 3, 1, 1]
    prepare_qe_dos_all(base_dir, sc_sizes, cubic_types, kpts, LocType.INTERSTITIAL_TETRAHEDRAL, 'Na', 0)
    prepare_qe_dos_all(base_dir, sc_sizes, cubic_types, kpts, LocType.INTERSTITIAL_TETRAHEDRAL, 'K', 0)
    