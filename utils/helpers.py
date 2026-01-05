import json
import os
import numpy as np

from ase.dft.bandgap import bandgap
from ase.parallel import paropen


def read_calc_info(base_dir, base_name):
    with paropen(f'{base_dir}calc_data_{base_name}.json', 'r') as f:
        calc_data = json.load(f)
    return calc_data
    


def write_calc_info(calc, base_dir, base_name, e_pot=None, n_atoms=None):
    nbands = calc.get_number_of_bands()
    eps = []
    total_kpts = int(calc.wfs.kd.nibzkpts)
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
    vb_range = (int(0 if vbm - 6 < 0 else vbm - 6), int(vbm + 1))
    cb_range = (int(cbm), int(nbands if cbm + 6 > nbands else cbm + 6))

    # bandgap
    direct_bg, _, _ = bandgap(calc, direct=True)
    indirect_bg, _, _ = bandgap(calc, direct=False)
    
    # potential energy
    if e_pot is None:
        e_pot = calc.get_potential_energy()
    if n_atoms is None:
        n_atoms = len(calc.atoms)
    
    calc_data = {
        'GPAW file': base_name,
        'Fermi': float(fermi),
        'HOMO': float(homo),
        'LUMO': float(lumo),
        'VBM': int(vbm),
        'CBM': int(cbm),
        'nbands': int(nbands),
        'total kpts': int(total_kpts),
        'BSE VB range': vb_range,
        'BSE CB range': cb_range,
        'Direct bandgap': float(direct_bg),
        'Indirect bandgap': float(indirect_bg),
        'Potential energy': float(e_pot),
        'Potential energy per atom': float(e_pot / n_atoms),
    }
        
    with paropen(f'{base_dir}calc_data_{base_name}.json', 'w') as f:
        json.dump(calc_data, f)
            
            
def read_g0w0_bandgap(base_dir):
    """
    if os.path.exists(f'{base_dir}g0w0_bandgap.json'):
        with paropen(f'{base_dir}g0w0_bandgap.json', 'r') as f:
            qp_gap_data = json.load(f)
        return qp_gap_data['Indirect bandgap']
    else:
        return 1.12
    """
    # Always return 1.12 eV as G0W0 is heavy
    return 1.12

            
def write_g0w0_bandgap(g0w0_result, base_dir):
    qp_skn = g0w0_result['qp']           # GW quasiparticle energies
    qp_cbmin = np.amin(qp_skn[0, :, 1])  # GW conduction band minimum
    qp_vbmax = np.amax(qp_skn[0, :, 0])  # GW valence band maximum
    qp_gap = qp_cbmin - qp_vbmax         # GW band gap
    qp_gap_data = {
        'Direct bandgap': float(qp_skn[0, 0, 1] - qp_skn[0, 0, 0]),
        'Indirect bandgap': float(qp_gap)
    }
    
    with paropen(f'{base_dir}g0w0_bandgap.json', 'w') as f:
        json.dump(qp_gap_data, f)
            
            
def get_eshift(base_dir, base_name):
    calc_data = read_calc_info(base_dir, base_name)
    g0w0_gap = read_g0w0_bandgap(base_dir)
    
    eshift = g0w0_gap - calc_data['Indirect bandgap']
    return eshift