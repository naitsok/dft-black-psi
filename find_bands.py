import pickle
import numpy as np

import ase
from ase.dft.bandgap import bandgap
from ase.io import read
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW, restart


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0

base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'


# calc = GPAW(f'{base_dir}relax_stage2.gpw', txt=None)
# calc = GPAW(f'{base_dir}pw_wfs_for_bse.gpw', txt=None)
calc = GPAW(f'{base_dir}pw_wfs_for_bse_fixed_low.gpw', txt=None)


# Eigenvalues in eV: shape = (nkpts, nbands)
eps = []
for i in range(calc.wfs.kd.nibzkpts):
    eps.append(calc.get_eigenvalues(kpt=i))
eps = np.array(eps)
fermi = calc.get_fermi_level()
homo, lumo = calc.get_homo_lumo()
# Average eigenvalues over k-points
eps_kavg = eps.mean(axis=0) # eps[0, :] # eps.mean(axis=0)


# Identify valence and conduction bands
vbm = np.where(eps_kavg <= fermi)[0][-1]
cbm = np.where(eps_kavg > fermi)[0][0]

# bandgap
direct_bg, _, _ = bandgap(calc, direct=True)
indirect_bg, _, _ = bandgap(calc, direct=False)


parprint('Fermi level (eV):', fermi)
parprint('HOMO, LUMO (eV):', homo, lumo)
parprint('VBM band index:', vbm)
parprint('CBM band index:', cbm)
parprint('Band gap (eV):', eps_kavg[cbm] - eps_kavg[vbm])
parprint('Direct band gap (eV):', direct_bg)
parprint('Indirect band gap (eV):', indirect_bg)
