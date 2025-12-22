import pickle
import io
import numpy as np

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
nbands = 300 # number of bands for diagonalization

base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'
# base_dir = f'./data/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

with paropen(f'{base_dir}expt_params.pkl', 'rb') as f:
    expt_params = pickle.load(f)
    
atoms = read(f'{base_dir}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(expt_params['ecut_stage2']),
            xc='PBE',
            kpts={'size': expt_params['k_stage2'],
                  'gamma': True},
            mixer=mixer,
            charge=expt_params['charge'],
            occupations=FermiDirac(0.001),
            convergence={'energy':1e-6},
            parallel={'domain': 1, 'band': 1}, # needed because otherwise error
            txt=f'{base_dir}pw_wfs_for_g0w0.txt')

atoms.calc = calc
atoms.get_potential_energy()
calc.write(f'{base_dir}pw_wfs_for_g0w0.gpw', mode='all')

# suggest band window for G0W0 calculation
occs = calc.get_occupation_numbers(kpt=0)
eigs = calc.get_eigenvalues(kpt=0)

calc.diagonalize_full_hamiltonian(nbands=nbands)
calc.write(f'{base_dir}pw_wfs_for_g0w0_diag.gpw', mode='all')

with paropen(f'{base_dir}pw_occupation_numbers.dat', "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(occs))
    parprint(buf.getvalue(), file=f)
with paropen(f'{base_dir}pw_eigenvalues.dat', "w") as f:
    buf = io.StringIO()
    np.savetxt(buf, np.array(eigs))
    parprint(buf.getvalue(), file=f)

# Identify valence and conduction edges
try:
    vbm = max(i for i,o in enumerate(occs) if o > 0.5)
    cbm = min(i for i,o in enumerate(occs) if o < 0.5)
    # Suggested window
    vmin = vbm - 8
    vmax = cbm + 12
except ValueError:
    parprint("Error identifying VBM and CBM!")
    vbm = -1
    cbm = -1
    vmin = -1
    vmax = -1

with paropen(f'{base_dir}pw_g0w0_window.dat', "w") as f:
    parprint("VBM index: ", vbm, file=f)
    parprint("CBM index: ", cbm, file=f)
    parprint("Suggested G0W0 window: bands ", vmin, "to ", vmax, file=f)
    parprint("Eigenvalue for VBM: ", eigs[vbm], file=f)
    parprint("Eigenvalue for CBM: ", eigs[cbm], file=f)