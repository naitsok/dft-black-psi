import io
import numpy as np

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


loc_type = LocType.BULKSi
charge = 0
ecut = 600
k = 2
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
base_path = f"/scratch/project_2016203/si.bulk.cubic.{loc_type}sc{sc_size}/"
base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

# Load converged PW ground-state calculation
# atoms = read(f'{base_path}relax_atoms_stage2.cif')

# calc = GPAW(mode=PW(ecut),
#             kpts={'size': (k, k, k),
#                   'gamma': True},
#             xc="PBE",
#             basis="dzp",
#             occupations=FermiDirac(0.01),
#             mixer=mixer,
#             spinpol=True,
#             convergence={'energy': 1e-6},
#             # parallel={'domain': 4},
#             txt=base_path + "relax_calc_stage2_g221.txt",
#             )

# atoms.calc = calc
# atoms.get_potential_energy()

# calc.write(f'{base_path}relax_stage2_pw_q{charge}_g221.gpw', mode='all')

# parprint("Mode:", calc.wfs.mode)
# parprint("K-points:", calc.kpts)
# parprint("Spin:", calc.spinpol)
# parprint("Bands:", calc.get_number_of_bands())
# parprint("Wavefunctions available:", calc.wfs.wfs is not None)
calc = GPAW(f'{base_path}relax_stage2_pw_q{charge}_g221.gpw')

lcao = calc.fixed_density(mode='lcao') # , basis='dzp')

# Write new LCAO restart file
lcao.write(f'{base_path}lcao_relax_stage2_q{charge}_g221.gpw', mode='all')

parprint(lcao.wfs.pd)

# suggest band window for G0W0 calculation
occs = lcao.get_occupation_numbers(kpt=0)
eigs = lcao.get_eigenvalues(kpt=0)

with paropen(f"{base_path}lcao_occupation_numbers_q{charge}_g221.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(occs))
    parprint(buf.getvalue(), file=f)
with paropen(f"{base_path}lcao_eigenvalues_q{charge}_g221.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(eigs))
    parprint(buf.getvalue(), file=f)