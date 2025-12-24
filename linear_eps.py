from pathlib import Path

from ase.build import bulk
from ase.parallel import paropen, world
from ase.dft.bandgap import bandgap

from gpaw import GPAW, FermiDirac
from gpaw.response.df import DielectricFunction

class NaType:
    INTERSTITIAL_TETRAHEDRAL = "int.tetra."
    SUBSTITUTIONAL = "sub."
    BULKSi = ""

na_type = NaType.BULKSi
n_Si = 2
n_Na = 0
charge = 0

base_name = 'bse_plus_wfs_fixed_high_diag'
base_dir = f'/scratch/project_2016203/si{n_Si}.na{n_Na}.{na_type}q{charge}/'

gap, _, _ = bandgap(GPAW(f'{base_dir}{base_name}.gpw', txt=None), direct=False)
eshift = 1.12 - gap

# Getting absorption spectrum
df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                        eta=0.05,
                        frequencies={'type': 'nonlinear', 'domega0': 0.02},
                        ecut=150)
df.get_dielectric_function(filename=f'{base_dir}linear_eps.csv')
# literalinclude2
# Getting macroscopic constant
df = DielectricFunction(calc=f'{base_dir}{base_name}.gpw',
                        frequencies=[0.0],
                        hilbert=False,
                        eta=0.0001,
                        ecut=150,
                        eshift=eshift,
                        )

epsNLF, epsLF = df.get_macroscopic_dielectric_constant()

# Make table
epsrefNLF = 14.08  # from [1] in top
epsrefLF = 12.66  # from [1] in top

with paropen(f'{base_dir}linear_mac_eps.csv', 'w') as f:
    print(' , Without LFE, With LFE', file=f)
    print(f"{'GPAW-linear response'}, {epsNLF:.6f}, {epsLF:.6f}", file=f)
    print(f"{'[1]'}, {epsrefNLF:.6f}, {epsrefLF:.6f}", file=f)
    print(f"{'Exp.'}, {11.9:.6f}, {11.9:.6f}", file=f)

if world.rank == 0:
    Path(f'{base_dir}{base_name}.gpw').unlink()