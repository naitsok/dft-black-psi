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
a0 = 5.431
k = 8
ecut = 600
nbands = 12 # more bands needed for G0W0 calculation beyond valence-conduction bands(?)
sc_size = 3
base_path = f"/scratch/project_2016203/si.bulk.{na_type}sc{sc_size}/"
# base_path = f"./data/si.bulk.{na_type}sc{sc_size}/"

mixer = Mixer(beta=0.15,
              nmaxold=5,
              weight=50.0,
              # spin="fullspin",
              backend="pulay")
# accurate parameters for relaxation
calc_dft = GPAW(mode=PW(ecut),
                kpts={"size": (k, k, k),
                      "gamma": True},
                # nbands=nbands,
                xc="PBE",
                basis="dzp",
                occupations=FermiDirac(0.05),
                mixer=mixer,
                convergence={"density": 1e-6,
                             "forces": 1e-4},
                parallel={'kpt': k, 'domain': 4},
                txt=base_path + "relax_calc.txt",
                )

d3 = False
fixcell = False
fmax = 0.005

atoms = read(base_path + "atoms.cif")
atoms.rattle(0.005)
# magnetize atoms
atoms.set_initial_magnetic_moments(len(atoms) * [1])
# optionally include van der Waals DFT-D3
if d3:
    from ase.calculators.dftd3 import DFTD3
    calc = DFTD3(dft=calc_dft)
else:
    calc = calc_dft

# set calculator
atoms.calc = calc

# set configuration to be optimized
if fixcell:
    # only optimize positions of the atoms
    opt_conf = atoms
else:
    # setup full relaxation
    # set unit cell filter
    opt_conf = FrechetCellFilter(atoms)

# setup optimizer
# specify logfile and trajectory file names
opt = BFGS(opt_conf,
           logfile=base_path + "relax.log",
           trajectory=base_path + "relax.traj")
# run the optimization until forces are smaller than fmax
opt.run(fmax=fmax)

e = atoms.get_potential_energy()
e_per_atom = e / len(atoms)

calc.write(base_path + "relax.gpw", mode="all")

with paropen(base_path + "relax_energy.dat", "w") as f:
    parprint(f"Total potential energy: {e} eV.", file=f)
    parprint(f"Total potential energy per atom in supercell: {e_per_atom} eV.", file=f)