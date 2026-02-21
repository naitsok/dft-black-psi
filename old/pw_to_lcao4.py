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
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
base_path = f"/scratch/project_2016203/si.bulk.cubic.{loc_type}sc{sc_size}/"
base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"

pw = GPAW(f'{base_path}relax_stage2_pw_q{charge}.gpw')
atoms = pw.atoms

params = pw.parameters.copy()
params["mode"] = 'lcao'
params["basis"] = 'dzp'
params["txt"] = f'{base_path}lcao_relax_stage2_q{charge}_2.txt'

lcao = GPAW(**params)
lcao.initialize(pw.atoms)
lcao.density.initialize_from_other_density(pw.density, lcao.wfs.kptband_comm)

# Write new LCAO restart file
lcao.write(f'{base_path}lcao_relax_stage2_q{charge}_2.gpw', mode='all')

# suggest band window for G0W0 calculation
occs = lcao.get_occupation_numbers(kpt=0)
eigs = lcao.get_eigenvalues(kpt=0)

with paropen(f"{base_path}lcao_occupation_numbers_q{charge}.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(occs))
    parprint(buf.getvalue(), file=f)
with paropen(f"{base_path}lcao_eigenvalues_q{charge}.dat", "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(eigs))
    parprint(buf.getvalue(), file=f)