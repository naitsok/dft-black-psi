import io
import os
import shutil
import glob
import pickle
import numpy as np

from ase.parallel import parprint, paropen, world

from gpaw.response.g0w0 import G0W0


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0
nbands = 300
# bands indices to calculate the G0W0 quasiparticle energies
# can be only conduction and valence bands
bands = (3, 5) # last is not included
bands_name = f'br({bands[0]}-{bands[1]-1})'

base_name = 'g0w0_bse_wfs_diag'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
# base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

# remove old G0W0 output files
if world.rank == 0:
    cwd = os.getcwd()
    parprint(cwd)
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
          filename=f'{base_dir}pw_wfs_for_g0w0_{bands_name}.ppa',  # filename base for output files
          # kpts=[0], # List of quasiparticle k-point indices
          bands=bands,
          # nbands=nbands, # if None then exptrapolated from ecut
          ecut=150, # Plane wave basis cut-off energy
          nblocks=4, # improves memory distribution
          # ecut_extrapolation=True,
          # do_GW_too=True,
          integrate_gamma='WS',
          frequencies={
              'type': 'nonlinear',
              'domega0': 0.015,         # frequency grid for dielectric function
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

# for key in result.keys():
#     with paropen(f"{base_dir}pw_g0w0_b{nbands}_{key}.dat", "w") as f:
#         buf = io.StringIO()
#         np.savetxt(buf, np.array(result[key]))
#         parprint(buf.getvalue(), file=f)