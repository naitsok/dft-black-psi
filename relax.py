from ase.filters import FrechetCellFilter
from ase.io import read
from ase.optimize import BFGS
from ase.parallel import parprint, paropen

# from gpaw.response.g0w0 import G0W0
from gpaw import GPAW, PW, FermiDirac, Mixer


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


na_type = NaType.BULKSi
# k = 2 is enough gor supercells of size more than 3x3x3
k = 2
ecut = 600
# for relaxation default choice for bands is good because only
# occubied states are needed
# nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
d3 = False
fixcell = False
base_path = f"/scratch/project_2016203/si.bulk.cubic.{na_type}sc{sc_size}/"
# base_path = f"./data/si.bulk.cubic.{na_type}sc{sc_size}/"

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
                parallel={'domain': 4},
                txt=base_path + "relax_calc_stage1.txt",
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
opt = BFGS(FrechetCellFilter(atoms),
           logfile=base_path + "relax_stage1.log",
           trajectory=base_path + "relax_stage1.traj")
# run the optimization until forces are smaller than fmax
opt.run(fmax=fmax, steps=200)

e_stage1 = atoms.get_potential_energy()
e_per_atom_stage1 = e_stage1 / len(atoms)
calc.write(base_path + "relax_stage1.gpw", mode="all")
atoms.write(base_path + "relax_atoms_stage1.cif")

# ---------- Stage 2: fine relaxation ----------
from gpaw import restart
fmax = 0.015  # eV/Angstrom
atoms, calc_restart = restart(base_path + "relax_stage1.gpw")
calc_dft = GPAW(mode=PW(ecut),
                kpts=(k, k, k),
                xc="PBE",
                basis="dzp",
                occupations=FermiDirac(0.01),
                mixer=mixer,
                spinpol=True,
                convergence={'energy': 1e-6},
                parallel={'domain': 4},
                txt=base_path + "relax_calc_stage2.txt",
                )

# optionally include van der Waals DFT-D3
if d3:
    from ase.calculators.dftd3 import DFTD3
    calc = DFTD3(dft=calc_dft)
else:
    calc = calc_dft

# set calculator
atoms.calc = calc

# setup optimizer
# specify logfile and trajectory file names
opt = BFGS(FrechetCellFilter(atoms),
           logfile=base_path + "relax_stage2.log",
           trajectory=base_path + "relax_stage2.traj")
# run the optimization until forces are smaller than fmax
opt.run(fmax=fmax, steps=300)

e_stage2 = atoms.get_potential_energy()
e_per_atom_stage2 = e_stage2 / len(atoms)

calc.write(base_path + "relax_stage2.gpw", mode="all")
atoms.write(base_path + "relax_atoms_stage2.cif")

with paropen(base_path + "relax_energy.dat", "w") as f:
    parprint(f"Total potential energy stage 1: {e_stage1} eV.", file=f)
    parprint(f"Total potential energy stage 1 per atom in supercell: {e_per_atom_stage1} eV.", file=f)
    parprint(f"Total potential energy stage 2: {e_stage2} eV.", file=f)
    parprint(f"Total potential energy stage 2 per atom in supercell: {e_per_atom_stage2} eV.", file=f)