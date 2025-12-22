import numpy as np
import matplotlib.pyplot as plt


class NaType:
    INTERSTITIAL_TETRAHEDRAL = "na.int.tetra."
    SUBSTITUTIONAL = "na.sub."
    BULKSi = ""


na_type = NaType.BULKSi
charge = 0
sc_size = 3
base_path = f"/scratch/project_2016203/si.bulk.cubic.{na_type}sc{sc_size}/"
base_path = f"./data/si.bulk.cubic.{na_type}sc{sc_size}/"

dos_pw = np.loadtxt(f'{base_path}pw_dos_q{charge}.dat')
dos_lcao = np.loadtxt(f'{base_path}lcao_dos_q{charge}.dat')

plt.figure(figsize=(10,6))
plt.plot(dos_pw[:,0], dos_pw[:,1], label='PW DOS', color='blue', linestyle='-')
plt.plot(dos_lcao[:,0], dos_lcao[:,1], label='LCAO DOS', color='orange', linestyle='-')
plt.axvline(0, color='black', linestyle='--', label='Fermi Level')
plt.xlabel('Energy [eV]')
plt.ylabel('Density of States [states/eV]')
plt.title('Density of States Comparison: PW vs LCAO')
plt.legend()
plt.grid()
plt.show()