import io
import numpy as np

from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import GPAW, PW, FermiDirac


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


loc_type = LocType.BULKSi
charge = 0
# k = 2 is enough gor supercells of size more than 3x3x3
k = 2
ecut = 600
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
base_path = f"/scratch/project_2016203/si.bulk.cubic.{loc_type}sc{sc_size}/"
# base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"
atoms = read(f'{base_path}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(ecut),
            xc='PBE',
            kpts=(2,2,2),
            nbands=1500,
            # charge=charge,
            occupations=FermiDirac(0.01),
            convergence={'energy':1e-6},
            parallel={'domain': 1}, # needed because otherwise error
            txt=f'{base_path}wfs_for_g0w0_q{charge}.txt')


atoms.calc = calc
atoms.get_potential_energy()

calc.diagonalize_full_hamiltonian()
calc.write(f'{base_path}wfs_for_g0w0_q{charge}.gpw', mode='all')

# suggest band window for G0W0 calculation
occs = calc.get_occupation_numbers(kpt=0)
eigs = calc.get_eigenvalues(kpt=0)

with paropen(base_path + f"occupation_numbers_q{charge}.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(occs))
    parprint(buf.getvalue(), file=f)
with paropen(base_path + f"eigenvalues_q{charge}.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(eigs))
    parprint(buf.getvalue(), file=f)

# Identify valence and conduction edges
vbm = max(i for i,o in enumerate(occs) if o > 0.5)
cbm = min(i for i,o in enumerate(occs) if o < 0.5)
# Suggested window
vmin = vbm - 8
vmax = cbm + 12

with paropen(base_path + f"g0w0_window_q{charge}.dat", "w") as f:
    parprint("VBM index: ", vbm, file=f)
    parprint("CBM index: ", cbm, file=f)
    parprint("Suggested G0W0 window: bands ", vmin, "to ", vmax, file=f)
    parprint("Eigenvalue for VBM: ", eigs[vbm], file=f)
    parprint("Eigenvalue for CBM: ", eigs[cbm], file=f)