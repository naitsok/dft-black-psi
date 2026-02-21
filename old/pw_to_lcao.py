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
# k = 2 is enough gor supercells of size more than 3x3x3
k = 2
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
base_path = f"/scratch/project_2016203/si.bulk.cubic.{loc_type}sc{sc_size}/"
# base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

# Load converged PW ground-state calculation
atoms = read(f'{base_path}relax_atoms_stage2.cif')


# Switch to LCAO mode, keeping the density fixed
calc = GPAW(mode='lcao',
            basis='dzp',
            kpts={'size': (k, k, k),
                  'gamma': True},
            xc='PBE',
            nbands='nao',
            occupations=FermiDirac(0.01),
            convergence={'energy':1e-6},
            mixer=mixer,
            spinpol=True,
            txt=f'{base_path}lcao_relax_stage2_q{charge}_g221.txt')

atoms.calc = calc
atoms.get_potential_energy()

# Write new LCAO restart file
calc.write(f'{base_path}lcao_relax_stage2_q{charge}_g221.gpw', mode='all')

parprint(calc.wfs.pd)

# suggest band window for G0W0 calculation
occs = calc.get_occupation_numbers(kpt=0)
eigs = calc.get_eigenvalues(kpt=0)

with paropen(f"{base_path}lcao_occupation_numbers_q{charge}_g221.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(occs))
    parprint(buf.getvalue(), file=f)
with paropen(f"{base_path}lcao_eigenvalues_q{charge}_g221.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(eigs))
    parprint(buf.getvalue(), file=f)

# Not relevant for LCAO bacuase there no unoccupied states
"""
# Identify valence and conduction edges
vbm = max(i for i,o in enumerate(occs) if o > 0.5)
cbm = min(i for i,o in enumerate(occs) if o < 0.5)
# Suggested window
vmin = vbm - 8
vmax = cbm + 12

with paropen(f"{base_path}lcao_window_q{charge}.dat", "w") as f:
    parprint("VBM index: ", vbm, file=f)
    parprint("CBM index: ", cbm, file=f)
    parprint("Suggested G0W0 window: bands ", vmin, "to ", vmax, file=f)
    parprint("Eigenvalue for VBM: ", eigs[vbm], file=f)
    parprint("Eigenvalue for CBM: ", eigs[cbm], file=f)
"""