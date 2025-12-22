
from gpaw import GPAW
import numpy as np


calc = GPAW('si_gs.gpw', txt=None)


# Eigenvalues in eV: shape = (nkpts, nbands)
eps = calc.get_eigenvalues()
fermi = calc.get_fermi_level()


# Average eigenvalues over k-points
eps_kavg = eps.mean(axis=0)


# Identify valence and conduction bands
vbm = np.where(eps_kavg <= fermi)[0][-1]
cbm = np.where(eps_kavg > fermi)[0][0]


print('Fermi level (eV):', fermi)
print('VBM band index:', vbm)
print('CBM band index:', cbm)
print('Band gap (eV):', eps_kavg[cbm] - eps_kavg[vbm])
