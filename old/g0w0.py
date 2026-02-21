import io
import numpy as np

from ase.parallel import parprint, paropen

from gpaw.response.g0w0 import G0W0

class LocType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


loc_type = LocType.BULKSi
charge = 0
# k = 2 is enough gor supercells of size more than 3x3x3
k = 2
sc_size = 3
nbands = 3000
base_path = f"/scratch/project_2016203/si.bulk.cubic.{loc_type}sc{sc_size}/"
base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"

gw = G0W0(f'{base_path}lcao_relax_stage2_q{charge}_gamma.gpw', # Path to groundstate gpw file
          filename=f'{base_path}lcao_g0w0_q{charge}_b{nbands}.ppa',  # filename base for output files
          kpts=[0], # List of quasiparticle k-point indices
          nbands=nbands, # if None then exptrapolated from ecut
          ecut=150, # Plane wave basis cut-off energy
          # nblocks=32, # improves memory distribution
          # ecut_extrapolation=True,
          integrate_gamma='WS',
          frequencies={
              'type': 'nonlinear',
              'domega0': 0.025,         # frequency grid for dielectric function
                                        # calculation, can be smaller for denser grid
              'omega2': 10.0,
          },
          ppa=True)                     # Use Plasmon Pole Approximation to the
                                        # dielectric function
# Perform the GW calculation. The results, ie. quasiparticle energies, as
# well as original Kohn-Sham eigenvalues, occupation numbers, DFT XC and
# self-energy contributions and renormalization factors are returned as a
# python dictionary object
result = gw.calculate()

for key in result.keys():
    with paropen(f"{base_path}lcao_g0w0_q{charge}_b{nbands}_{key}.dat", "w") as f:
        buf = io.StringIO()
        np.savetxt(buf, np.array(result[key]))
        parprint(buf.getvalue(), file=f)