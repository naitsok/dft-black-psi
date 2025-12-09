from ase.io import read
from ase.optimize import BFGS
from ase.parallel import parprint, paropen

from gpaw import PW, FermiDirac, Mixer, GPAW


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
base_path = f"/scratch/project_2016203/si.bulk.cubic.{na_type}sc{sc_size}/"
# base_path = f"./data/si.bulk.cubic.{na_type}sc{sc_size}/"

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

# Load converged PW ground-state calculation
atoms = read(f'{base_path}relax_atoms_stage2.cif')

calc = GPAW(mode=PW(ecut),
            xc='PBE',
            kpts={'gamma': True},
            occupations=FermiDirac(0.01),
            mixer=mixer,
            spinpol=True,
            convergence={'energy': 1e-6},
            convergence={'energy':1e-6},
            txt=f'{base_path}relax_stage2_gamma_q{charge}.txt')

atoms.calc = calc
atoms.get_potential_energy()

calc.write(f'{base_path}relax_stage2_gamma_q{charge}.gpw', mode='all')