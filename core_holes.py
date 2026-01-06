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

from gpaw.defects import ElectrostaticCorrections
from gpaw import PW, FermiDirac, Mixer, GPAW, setup_paths
setup_paths.insert(0, './datasets')
setup_paths.insert(0, '/projappl/project_2016203/dft-black-psi/datasets')


core_hole_idx = 0
epsilon = 11.7
base_name = 'core_hole_wfs'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

atoms = read(f'{base_dir}atoms.cif')
# Getting atom indices to calculate core hole energy for
core_hole_indices = []
core_hole_dist = []
if expt_params['n_Na'] == 0:
    core_hole_indices.append(np.int64(0))
    core_hole_dist.append(np.int64(0))
    # Calculate core hole for a Si atom closes to the supercell center
    # Get supercell center (Cartesian coordinates)
    center = atoms.get_cell().sum(axis=0) / 2
    # Find atom closest to the center
    distances = [np.linalg.norm(atom.position - center) for atom in atoms]
    core_hole_indices.append(np.argmin(distances))
    core_hole_dist.append(np.float64(0))
else:
    # Find Na atom and get Si indices close to it
    na_idx = int(np.where(np.array(atoms.get_chemical_symbols()) == 'Na')[0][0])
    i_idx, j_idx, dist = neighbor_list('ijd', atoms, cutoff=4.0)
    unique_si_dist, unique_si_idx = np.unique(dist.round(decimals=6)[i_idx == na_idx], return_index=True)
    
    core_hole_indices.append(j_idx[i_idx == na_idx][unique_si_idx])
    core_hole_dist.append(dist.round(decimals=6)[i_idx == na_idx][unique_si_idx])
    # also append the 0 Si atom as the most distant from Na defect for large supercells
    core_hole_indices.insert(0, np.int64(0))
    core_hole_dist.insert(0, atoms.get_distance(0, na_idx).round(decimals=6))
    
with paropen(f'{base_dir}core_hole_idx.dat', 'w') as f:
    print('Core hole indices:', core_hole_indices, file=f)
    print('Core hole distances:', core_hole_dist, file=f)

# in loop GPAW does wrong calculation
# couldo not figure our slurm params to make it working
# for i, core_hole_idx in enumerate(core_hole_indices):

if core_hole_idx < len(core_hole_indices):
    core_hole_atom =  core_hole_indices[core_hole_idx]
    core_hole_setup = { core_hole_atom: '2p-ch2'}

    calc_gs = GPAW(mode='fd',
                    h=0.2,
                    txt=None, # f'{base_dir}{base_name}_gs.txt',
                    xc='PBE')
    atoms.calc = calc_gs
    e_gs = atoms.get_potential_energy() + calc_gs.get_reference_energy()
    # calc_gs.write(f'{base_dir}{base_name}_gs.gpw', mode='all')

    calc_ch = GPAW(mode='fd',
                    h=0.2,
                    txt=None, # f'{base_dir}{base_name}_ch.txt',
                    xc='PBE',
                    charge=-1,
                    spinpol=True,
                    occupations=FermiDirac(0.0, fixmagmom=True),
                    setups=core_hole_setup)
    atoms[core_hole_atom].magmom = 1
    atoms.calc = calc_ch
    e_ch = atoms.get_potential_energy() + calc_ch.get_reference_energy()
    # calc_ch.write(f'{base_dir}{base_name}_ch.gpw', mode='all')

    # electrostatic correction does not seem to work in thin context
    """
    elc = ElectrostaticCorrections(calc_gs, calc_ch, q=-1, sigma=0.5)
    e_uncorrected = elc.calculate_uncorrected_formation_energy()
    e_corrected = elc.calculate_corrected_formation_energy()
    elc_data = elc.collect_electrostatic_data()
    """

    atoms.calc = None
    del calc_ch; del calc_gs; del atoms

    if core_hole_idx == 0:
        file_format = 'w'
    else:
        file_format = 'a'
        
    with paropen(f'{base_dir}core_holes.dat', file_format) as f:
        print('Si atom index: ', core_hole_atom, file=f)
        print('Si--Na distance: ', core_hole_dist[core_hole_idx], file=f)
        print('\tGround state potential energy (eV):', e_gs, file=f)
        print('\tCore hole potential energy (eV):', e_ch, file=f)
        print('\tCore hole binding energy (eV):', e_ch - e_gs, file=f)
        """
        print('\tUncorrected formation energy (eV):', e_uncorrected, file=f)
        print('\tCorrected formation energy (eV):', e_corrected, file=f)
        for key in elc_data:
            elc_data[key] = float(elc_data[key])
        print('\tData: ', json.dumps(elc_data))"""

# atoms = read(f'{base_dir}relax_atoms_stage2.cif')
# calc = GPAW(mode=PW(expt_params['ecut_stage2']),
#             xc='PBE',
#             kpts={'size': expt_params['k_stage2'],
#                   'gamma': True},
#             # basis="dzp", # only has meaning in LCAO
#             mixer=mixer,
#             charge=expt_params['charge'],
#             occupations=FermiDirac(0.01),
#             setups=setup_corehole,
#             convergence={'energy':1e-6},
#             # parallel={'domain': 1}, # needed because otherwise error
#             txt=f'{base_dir}{base_name}_ch.txt')

# atoms.calc = calc
# e_ch = atoms.get_potential_energy()
# calc.write(f'{base_dir}{base_name}_ch.gpw', mode='all')


# atoms = read(f'{base_dir}relax_atoms_stage2.cif')
# calc = GPAW(mode=PW(expt_params['ecut_stage2']),
#             xc='PBE',
#             kpts={'size': expt_params['k_stage2'],
#                   'gamma': True},
#             mixer=mixer,
#             charge=expt_params['charge'],
#             occupations=FermiDirac(0.01),
#             setups=setup_si,
#             convergence={'energy':1e-6},
#             # parallel={'domain': 1}, # needed because otherwise error
#             txt=f'{base_dir}{base_name}_gs.txt')

# atoms.calc = calc
# e_gs = atoms.get_potential_energy()
# calc.write(f'{base_dir}{base_name}_gs.gpw', mode='all')
    