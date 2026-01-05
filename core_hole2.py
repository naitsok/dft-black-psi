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


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

atoms = read(f'{base_dir}atoms.cif')


setup_corehole = { 0: '2p-ch2'}

calc1 = GPAW(mode='fd', h=0.2, txt=None, xc='PBE')
atoms.calc = calc1
e_gs = atoms.get_potential_energy() + calc1.get_reference_energy()

calc2 = GPAW(mode='fd', h=0.2, txt=None, xc='PBE', charge=-1, spinpol=True,
             occupations=FermiDirac(0.0, fixmagmom=True), setups=setup_corehole)
atoms[0].magmom = 1
atoms.calc = calc2
e_ch = atoms.get_potential_energy() + calc2.get_reference_energy()

parprint('Ground state potential energy (eV):', e_gs)
parprint('Core hole potential energy (eV):', e_ch)
parprint('Core hole binding energy (eV):', e_ch - e_gs)