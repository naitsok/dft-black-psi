import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
base_name = 'g0w0_bse_wfs'
    
atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_optics']),
            xc='PBE',
            kpts={'size': expt_params['k_optics'],
                  'gamma': True},
            # basis="dzp", # only has meaning in LCAO
            mixer=mixer,
            charge=expt_params['charge'],
            occupations=FermiDirac(0.001),
            convergence={'energy': 1e-6},
            parallel={'domain': 1}, # needed because otherwise error
            txt=f'{base_dir}{base_name}.txt')

atoms.calc = calc
atoms.get_potential_energy()
calc.write(f'{base_dir}{base_name}.gpw', mode='all')
write_calc_info(calc, base_dir, base_name)

calc.diagonalize_full_hamiltonian()
calc.write(f'{base_dir}{base_name}_diag.gpw', mode='all')
write_calc_info(calc, base_dir, f'{base_name}_diag')
