import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info, read_calc_info

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


base_name = 'bse_plus_wfs'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
relax2_info = read_calc_info(base_dir, 'relax_stage2')
    
atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_optics']),
            xc='PBE',
            # basis="dzp", # only has meaning in LCAO
            occupations=FermiDirac(width=0.01),
            parallel={'domain': 1, 'band': 1},
            convergence={'bands': relax2_info['nbands'] + 50,
                         'density': 1e-4,
                         'eigenstates': 4e-07,
                         'energy': 5e-4},
            kpts={'density': expt_params['k_optics'][0], 'gamma': True, 'even': True},
            maxiter=2000,
            txt=f'{base_dir}{base_name}.txt')
atoms.calc = calc
e = atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name, e, len(atoms))

low_density = expt_params['k_optics'][0] // 2 + 1
calc_es = GPAW(f'{base_dir}{base_name}.gpw').fixed_density(
    convergence={'bands': relax2_info['nbands'] + 50 },
    nbands=relax2_info['nbands'] + 60,
    parallel={'domain': 1},
    kpts={'density': low_density, 'gamma': True, 'even': True},
    txt=f'{base_dir}{base_name}_fixed_low.txt'
)
calc_es.diagonalize_full_hamiltonian(nbands=relax2_info['nbands'] + 100)
calc_es.write(f'{base_dir}{base_name}_fixed_low.gpw', mode='all')
write_calc_info(calc_es, base_dir, f'{base_name}_fixed_low')

high_density = expt_params['k_optics'][0] * 2 - 1

calc_es = GPAW(f'{base_dir}{base_name}.gpw').fixed_density(
    convergence={'bands': relax2_info['nbands'] + 100 },
    nbands=relax2_info['nbands'] + 240,
    parallel={'domain': 4},
    kpts={'density': high_density, 'gamma': True, 'even': True},
    txt=f'{base_dir}{base_name}_fixed_high.txt')
calc_es.write(f'{base_dir}{base_name}_fixed_high.gpw', mode='all')
write_calc_info(calc_es, base_dir, f'{base_name}_fixed_high')

with paropen(f'{base_dir}bse_plus_wfs_info.dat', 'w') as f:
    print('Low density k-points:', low_density, file=f)
    print('High density k-points:', high_density, file=f)