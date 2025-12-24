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
n_Si = 2
n_Na = 0
charge = 0
pdos_bands = (2, 7) # bands to calculate partial DOS per band, these should be similar to G0W0 bands window

base_name = 'bse_plus_wfs_fixed_high'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'


def get_dos(calc, fermi, spin=0, npts=201, width=None, delta=0): # vbm_corr=0, cbm_corr=0):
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
        eigs[eigs > vbm] += delta
        energies[x:x + Nb] = calc.get_eigenvalues(k, spin)
        weights[x:x + Nb] = w
        x += Nb

    from gpaw.utilities.dos import fold
    return fold(energies, weights, npts, width)


# PW DOS
calc = GPAW(f'{base_dir}{base_name}.gpw')
e_f = calc.get_fermi_level()

e, dos = get_dos(calc, e_f, spin=0, npts=3001, width=0.1)

with paropen(f'{base_dir}dos.dat', "w") as f:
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