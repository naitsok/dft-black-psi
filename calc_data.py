import os
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_calc_info

from gpaw import GPAW


base_names = [
    'relax_stage2',
    'linear_wfs',
    'bse_plus_wfs',
    'g0w0_bse_wfs',
    'g0w0_bse_wfs_diag',
    'bse_plus_wfs',
    'bse_plus_wfs_fixed_low',
    'bse_plus_wfs_fixed_high',
    ]
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local

for base_name in base_names:
    if os.path.exists(f'{base_dir}{base_name}.gpw'):
        calc = GPAW(f'{base_dir}{base_name}.gpw')
        write_calc_info(calc, base_dir, base_name)