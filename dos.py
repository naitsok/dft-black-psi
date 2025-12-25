import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from utils import get_current_setup
from utils.helpers import get_eshift

import io
import numpy as np

from ase.parallel import parprint, paropen

from gpaw import GPAW

# Can be run on laptop
# This script to be run after relaxation and calculation of G0W0 qp corrections
base_dir, base_dir_local, expt_params, mixer = get_current_setup()
base_dir = base_dir_local

pdos_bands = (2, 7) # bands to calculate partial DOS per band, these should be similar to G0W0 bands window

gpaw_file = 'relax_stage2'
gpaw_file = 'g0w0_bse_wfs'
gpaw_file = 'g0w0_bse_wfs_diag'
# gpaw_file = 'bse_plus_wfs_fixed_low'
# gpaw_file = 'linear_wfs'

base_name = gpaw_file


def get_dos(calc, fermi, spin=0, npts=201, width=None, eshift=0): # vbm_corr=0, cbm_corr=0):
    """The total DOS.

    Fold eigenvalues with Gaussians, and put on an energy grid.

    returns an (energies, dos) tuple, where energies are relative to the
    vacuum level for non-periodic systems, and the average potential for
    periodic systems.
    """
    if width is None:
        width = 0.1

    w_k = calc.wfs.kd.weight_k
    Nb = calc.wfs.bd.nbands
    energies = np.empty(len(w_k) * Nb)
    weights = np.empty(len(w_k) * Nb)
    x = 0
    for k, w in enumerate(w_k):
        eigs = calc.get_eigenvalues(k, spin)
        vbm = np.max(eigs[eigs < fermi])
        eigs[eigs > vbm] += eshift
        energies[x:x + Nb] = calc.get_eigenvalues(k, spin)
        weights[x:x + Nb] = w
        x += Nb

    from gpaw.utilities.dos import fold
    return fold(energies, weights, npts, width)


# PW DOS
calc = GPAW(f'{base_dir}{base_name}.gpw')
e_f = calc.get_fermi_level()

e, dos = get_dos(calc, e_f, spin=0, npts=3001, width=0.1)

with paropen(f'{base_dir}{base_name}_dos.dat', "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack([e - e_f, dos]))
    parprint(buf.getvalue(), file=f)

"""# LCAO DOS
calc = GPAW(f'{base_path}lcao_relax_stage2_q{charge}.gpw')

e, dos = calc.get_dos(spin=0, npts=3001, width=0.1)
e_f = calc.get_fermi_level()

with paropen(f'{base_path}lcao_dos_q{charge}.dat', "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.column_stack([e - e_f, dos]))
    parprint(buf.getvalue(), file=f)
"""