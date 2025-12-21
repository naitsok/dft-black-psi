import io
import numpy as np

from ase.parallel import parprint, paropen

from gpaw import GPAW

# Can be run on laptop
# This script to be run after relaxation and alculation of G0W0 qp corrections

class NaType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


na_type = NaType.BULKSi
charge = 0
# k = 2 is enough gor supercells of size more than 3x3x3
k = 2
ecut = 600
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
pdos_bands = (2, 7) # bands to calculate partial DOS per band, these should be similar to G0W0 bands window
base_path = f"/scratch/project_2016203/si.bulk.cubic.{na_type}sc{sc_size}/"
base_path = f"./data/si.bulk.cubic.{na_type}sc{sc_size}/"

# PW DOS
calc = GPAW(f'{base_path}relax_stage2.gpw')

e, dos = calc.get_dos(spin=0, npts=3001, width=0.1)
e_f = calc.get_fermi_level()

with paropen(f'{base_path}pw_dos_q{charge}.dat', "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack([e - e_f, dos]))
    parprint(buf.getvalue(), file=f)

# LCAO DOS
calc = GPAW(f'{base_path}lcao_relax_stage2_q{charge}.gpw')

e, dos = calc.get_dos(spin=0, npts=3001, width=0.1)
e_f = calc.get_fermi_level()

with paropen(f'{base_path}lcao_dos_q{charge}.dat', "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack([e - e_f, dos]))
    parprint(buf.getvalue(), file=f)