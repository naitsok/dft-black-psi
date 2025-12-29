import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info

from ase.io import read
from gpaw import GPAW, PW, FermiDirac


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
relax2_info = read_calc_info(base_dir, 'relax_stage2')

base_name = 'linear_wfs'

atoms = read(f'{base_dir}relax_atoms_stage2.cif')

low_density = expt_params['k_optics'][0] // 2 + 1
calc = GPAW(mode=PW(expt_params['ecut_optics']),
            kpts={'density': low_density, 'gamma': True},
            # parallel={'band': 1, 'domain': 1},
            xc='PBE',
            mixer=mixer,
            occupations=FermiDirac(0.001),
            convergence={'energy':1e-6},
            txt=f'{base_dir}{base_name}.txt')

atoms.calc = calc
e = atoms.get_potential_energy()  # get ground state density

# Restart Calculation with fixed density and dense kpoint sampling
high_density = expt_params['k_optics'][0] * 2 - 1
# This was original version
# calc = calc.fixed_density(
#     kpts={'density': high_density, 'gamma': False})  # dense kpoint sampling
# This one copied from base_plus_wfs.py
calc = calc.fixed_density(
    convergence={'bands': relax2_info['nbands'] + 100 },
    nbands=relax2_info['nbands'] + 240,
    parallel={'domain': 4},
    kpts={'density': high_density, 'gamma': True} # , 'even': True},
)

calc.diagonalize_full_hamiltonian(nbands=relax2_info['nbands'] + 70)  # diagonalize Hamiltonian
calc.write(f'{base_dir}{base_name}.gpw', 'all')  # write wavefunctions
write_calc_info(calc, base_dir, base_name, e, len(atoms))
