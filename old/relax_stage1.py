import ase
from ase.io import read
from ase.optimize import BFGS
from ase.parallel import parprint, paropen

from distutils.version import LooseVersion

from gpaw import PW, FermiDirac, Mixer, GPAW
# from gpaw.new.ase_interface import GPAW # uses new GPAW


class LocType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


loc_type = LocType.BULKSi
# k = 2 is enough gor supercells of size more than 3x3x3
k = 2
ecut = 600
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
d3 = False
fixcell = False
base_path = f"/scratch/project_2016203/si.bulk.cubic.{loc_type}sc{sc_size}/"
# base_path = f"./data/si.bulk.cubic.{loc_type}sc{sc_size}/"

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")

atoms = read(base_path + "atoms.cif")
atoms.rattle(0.005)
# do not magnetize atoms since Si and Na are non-magnetic
# (no unpaired electrons)
# atoms.set_initial_magnetic_moments(len(atoms) * [1])
atoms.set_initial_magnetic_moments(len(atoms) * [0])

# ---------- Stage 1: coarse relaxation ----------
fmax = 0.05  # eV/Angstrom
# parameters for relaxation
calc_dft = GPAW(mode=PW(400),
                kpts=(1, 1, 1),
                xc="PBE",
                basis="dzp",
                occupations=FermiDirac(0.01),
                mixer=mixer,
                spinpol=True,
                convergence={'energy': 1e-6},
                # parallel={'domain': 4},
                txt=base_path + "relax_calc_stage1_g221.txt",
                )

# optionally include van der Waals DFT-D3
if d3:
    from ase.calculators.dftd3 import DFTD3
    calc = DFTD3(dft=calc_dft)
else:
    calc = calc_dft

# set calculator
atoms.calc = calc

"""
# set configuration to be optimized
if fixcell:
    # only optimize positions of the atoms
    opt_conf = atoms
else:
    # setup full relaxation
    # set unit cell filter
    opt_conf = FrechetCellFilter(atoms)
"""

# setup optimizer
# specify logfile and trajectory file names
if LooseVersion(ase.__version__) > LooseVersion("3.22.1"):
    from ase.filters import FrechetCellFilter
    opt = BFGS(FrechetCellFilter(atoms),
               logfile=base_path + "relax_stage1_g221.log",
               trajectory=base_path + "relax_stage1_g221.traj")
else:
    from ase.constraints import ExpCellFilter
    opt = BFGS(ExpCellFilter(atoms),
               logfile=base_path + "relax_stage1_g221.log",
               trajectory=base_path + "relax_stage1_g221.traj")
# run the optimization until forces are smaller than fmax
opt.run(fmax=fmax, steps=200)

e = atoms.get_potential_energy()
e_per_atom = e / len(atoms)
calc.write(base_path + "relax_stage1_g221.gpw", mode="all")
atoms.write(base_path + "relax_atoms_stage1_g221.cif")

with paropen(base_path + "relax_energy_stage1_g221.dat", "w") as f:
    parprint(f"Total potential energy: {e} eV.", file=f)
    parprint(f"Total potential energy per atom in supercell: {e_per_atom} eV.", file=f)