import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import write_g0w0_bandgap, read_calc_info

import os
import shutil
import glob
import pickle
import json
import numpy as np

from ase.parallel import parprint, paropen, world

from gpaw.response.g0w0 import G0W0


base_name = 'g0w0_wfs_diag'
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
# base_dir = base_dir_local
calc_data_diag = read_calc_info(base_dir, base_name)

# nbands may need to be decreased if memory consumption is too large
# calc_data = read_calc_info(base_dir, 'g0w0_bse_wfs')
# nbands = calc_data['nbands'] + 1500
# if nbands > 2500:
#     nbands = 2500
# limit number of bands, otherwise too long time to compute
# nbands = 2000
expt_params['ecut_g0w0'] = 100

# bands indices to calculate the G0W0 quasiparticle energies
# can be only conduction and valence bands
bands = (calc_data_diag['VBM'], calc_data_diag['CBM'] + 1) # last is not included
bands_name = f'br({bands[0]}-{bands[1]-1})'


# remove old G0W0 output files
if world.rank == 0:
    cwd = os.getcwd()
    print(cwd)
    for f in glob.glob(os.path.join(cwd, '*cache*')):
        if os.path.exists(f):
            if os.path.isdir(f):
                try:
                    shutil.rmtree(f)
                except FileNotFoundError:
                    pass
            else:
                try:
                    os.remove(f)
                except FileNotFoundError:
                    pass

gw = G0W0(f'{base_dir}{base_name}.gpw', # Path to groundstate gpw file
          filename=f'{base_dir}g0w0_{bands_name}.ppa',  # filename base for output files
          # kpts=[0], # List of quasiparticle k-point indices
          bands=bands,
          # nbands=nbands, # if None then exptrapolated from ecut
          ecut=expt_params['ecut_g0w0'], # Plane wave basis cut-off energy
          # nblocks=64, # improves memory distribution, must be less than number of processors (= tasks per node)
          nblocksmax=True,
          # ecut_extrapolation=True,
          # do_GW_too=True,
          integrate_gamma='WS',
          frequencies={
              'type': 'nonlinear',
              'domega0': 0.025,         # frequency grid for dielectric function, comp. time scales linearly with decrease of domega 0
                                        # calculation, can be smaller for denser grid
              'omega2': 10.0,
          },
          ppa=False)                     # Use Plasmon Pole Approximation to the
                                         # dielectric function, conflicts with frequency setting
# Perform the GW calculation. The results, ie. quasiparticle energies, as
# well as original Kohn-Sham eigenvalues, occupation numbers, DFT XC and
# self-energy contributions and renormalization factors are returned as a
# python dictionary object
result = gw.calculate()
with paropen(f'{base_dir}g0w0_result_{bands_name}.pkl', 'wb') as f:
    pickle.dump(result, f)
write_g0w0_bandgap(result, base_dir)

with paropen(f'{base_dir}expt_params.pkl', 'wb') as f:
    pickle.dump(expt_params, f)
    
with paropen(f'{base_dir}expt_params.json', 'w') as f:
    json.dump(expt_params, f)

# for key in result.keys():
#     with paropen(f"{base_dir}pw_g0w0_b{nbands}_{key}.dat", "w") as f:
#         buf = io.StringIO()
#         np.savetxt(buf, np.array(result[key]))
#         parprint(buf.getvalue(), file=f)