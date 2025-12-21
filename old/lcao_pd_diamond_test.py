from ase.build import bulk
from ase.parallel import parprint, paropen
from gpaw import GPAW, FermiDirac

a = 3.567
atoms = bulk('C', 'diamond', a=a)

calc = GPAW(mode='lcao',
            basis='dzp',
            kpts={'size': (8, 8, 8), 'gamma': True},
            xc='LDA',
            nbands='nao',
            occupations=FermiDirac(0.0),
            txt='C_lcao_groundstate.txt')

atoms.calc = calc
atoms.get_potential_energy()
calc.write('C_lcao_groundstate.gpw', mode='all')
calc2 = calc.fixed_density(txt='C_lcao_groundstate2.txt')
calc2.diagonalize_full_hamiltonian()
calc2.write('C_lcao_groundstate2.gpw', mode='all')

# parprint(calc2.wfs.pd)

from gpaw.response.g0w0 import G0W0
import numpy as np

gw = G0W0('C_lcao_groundstate2.gpw',
          integrate_gamma='WS',
          ecut=200,
          kpts=[0],
          eta=0.1,
          bands=(3, 5),
          # evaluate_sigma=np.linspace(-50, 75, 500),
          filename='C-g0w0-lcao'
          )

gw.calculate()

