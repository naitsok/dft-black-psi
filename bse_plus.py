from gpaw import GPAW
import numpy as np
from gpaw.response.bse import BSEPlus
from ase.dft.bandgap import bandgap


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0
nbands = 300
ecut = 80
eta = 0.1
q_c = [0.0, 0.0, 0.0]
bse_valence_bands = range(0, 4)
bse_conduction_bands = range(4, 8)
bse_nbands = 60
rpa_nbands = 130
w_w = np.linspace(0, 50, 5001)

base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

gap, _, _ = bandgap(GPAW(f'{base_dir}pw_wfs_for_bse_fixed_low.gpw', txt=None), direct=False)
eshift = 1.12 - gap

bseplus = BSEPlus(bse_gpw=f'{base_dir}pw_wfs_for_bse_fixed_low.gpw',
                  bse_valence_bands=bse_valence_bands,
                  bse_conduction_bands=bse_conduction_bands,
                  bse_nbands=bse_nbands,
                  rpa_gpw=f'{base_dir}pw_wfs_for_bse_fixed_high.gpw',
                  rpa_nbands=rpa_nbands,
                  w_w=w_w,
                  eshift=eshift,
                  eta=eta,
                  q_c=q_c,
                  ecut=ecut)

bseplus.calculate_chi_wGG(optical=True,
                          bsep_name=f'{base_dir}bse_plus_chi',
                          save_chi_BSE=True,
                          save_chi_RPA=True)