# Zhang 2014 - numerical approach
# following the mathematical notebook from the SI
#
# 1. fit dihedral potential (Fig 4)
# 2. p(phi) at 700 K (eq 1, Fig 5a)
# 3. cumulative p_c(phi) (eq 7, Fig 5b)
# 4. sample angles with inverse transform
# 5. build P3HT chain and rotate the inter ring bonds

import numpy as np
import matplotlib.pyplot as plt
from scipy import integrate

# For future reference(to myself)
# P3HT and PFTBT are both polymers, and they are plastics that can conduct electricity and absorb light.

R = 8.314 / 1000   # kJ/(mol K)
T = 700            # We are doing 700K because AI said something like that at this temperature, P3HT melts into some phase.
kT = R * T         # = 5.82 kJ/mol, same as notebook kTval
beta = 1 / kT

# DFT data from the SI notebook (angle in degrees, energy)
P3HT_DFT = [(0, 0), (10, 0.293835), (20, 0.967939), (30, 1.86645), (40, 3.177),
            (50, 4.91823), (60, 6.91593), (70, 8.91844), (80, 10.5465), (90, 11.4081),
            (100, 11.2003), (110, 10.0682), (120, 8.36782), (130, 6.51926), (140, 5.079767),
            (150, 4.36963), (160, 4.04486), (170, 3.80474), (180, 3.82803)]   # kJ/mol

# these two are in kcal/mol in the notebook so multiply by 4.184 later
PFTBT_A_DFT = [(180, 0.551967), (170, 0.557568), (160, 0.57842), (150, 0.743988), (140, 1.15127),
               (130, 1.76722), (120, 2.48711), (110, 3.17616), (100, 3.6976), (90, 3.93171),
               (80, 3.8368), (70, 3.38603), (60, 2.66725), (50, 1.79179), (40, 0.954215),
               (30, 0.334189), (20, 0.0295074), (10, 0), (0, 0.00945115)]   # thiophene - benzothiadiazole

PFTBT_B_DFT = [(180, 0.496007), (170, 0.338429), (160, 0.0933325), (150, 0), (140, 0.17495),
               (130, 0.647714), (120, 1.29963), (110, 1.9583), (100, 2.45073), (90, 2.6726),
               (80, 2.55251), (70, 2.1469), (60, 1.56547), (50, 0.979727), (40, 0.572042),
               (30, 0.409372), (20, 0.469453), (10, 0.615015), (0, 0.652945)]   # thiophene - fluorene



# This loop is here to convert the energies from kcal/mol to kJ/mol
for i in range(len(PFTBT_A_DFT)):
    PFTBT_A_DFT[i] = (PFTBT_A_DFT[i][0], PFTBT_A_DFT[i][1] * 4.184)
for i in range(len(PFTBT_B_DFT)):
    PFTBT_B_DFT[i] = (PFTBT_B_DFT[i][0], PFTBT_B_DFT[i][1] * 4.184)


# eqn 4
# U(phi) = c0 + c1 cos(phi) + c2 cos^2(phi) + ... + c5 cos^5(phi)
def fit_dihedral_potential(data):
    # make the matrix where each row is [1, cos, cos^2, cos^3, cos^4, cos^5]
    A = []
    y = []
    for point in data:
        angle = point[0] * np.pi / 180
        row = []
        for power in range(6):
            row.append(np.cos(angle) ** power)
        A.append(row)
        y.append(point[1])
    A = np.array(A)
    y = np.array(y)
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    return c


def dihedral_potential(phi, c):
    total = 0
    for i in range(len(c)):
        total += c[i] * np.cos(phi) ** i
    return total

# eqn 1
def dihedral_partition_function(c):
    # Z = integral of e^(-beta U) from 0 to 2pi
    Z = integrate.quad(lambda phi: np.exp(-beta * dihedral_potential(phi, c)), 0, 2 * np.pi)[0]
    return Z


def dihedral_probability_distribution(phi, c, Z):
    return np.exp(-beta * dihedral_potential(phi, c)) / Z


# 3. cumulative probability  (eqn7)
# make a table of phi and p_c(phi) by adding up little trapezoids
def cumulative_dihedral_probability(c, Z):
    n = 3601
    phis = np.linspace(0, 2 * np.pi, n)
    pcs = [0]
    for i in range(1, n):
        width = phis[i] - phis[i - 1]
        p_left = dihedral_probability_distribution(phis[i - 1], c, Z)
        p_right = dihedral_probability_distribution(phis[i], c, Z)
        pcs.append(pcs[-1] + (p_left + p_right) / 2 * width)
    pcs = np.array(pcs)
    pcs = pcs / pcs[-1]    # make sure it ends at exactly 1
    return phis, pcs


# 4. inverse transform sampling 

def sample_dihedral_angle(phis, pcs):
    u = np.random.random()
    return np.interp(u, pcs, phis)


# 5. build P3HT chain 
# from the notebook:
# e1 = lcsc (0,0,1)  ring
# e2 = lcc (sin15, 0, cos15)  bond between rings
# e3 = lcsc (0,0,1)  ring
# e4 = lcc (sin-15, 0, cos-15)  bond between rings
# so 2 bonds per monomer
def p3ht_backbone_bonds(n_monomers):
    lcsc = 2.548
    lcc = 1.480
    t = np.pi / 12   # 15 degrees
    e1 = [0, 0, lcsc]
    e2 = [lcc * np.sin(t), 0, lcc * np.cos(t)]
    e3 = [0, 0, lcsc]
    e4 = [lcc * np.sin(-t), 0, lcc * np.cos(-t)]
    unit = [e1, e2, e3, e4]
    bonds = []
    for k in range(2 * n_monomers):
        bonds.append(unit[k % 4])
    return np.array(bonds)


# rotation matrix for rotating by angle phi around some axis (Rodrigues formula)
# same as mathematica RotationMatrix[phi, axis]
def rotation_matrix_about_axis(axis, phi):
    a = axis / np.linalg.norm(axis)
    x, y, z = a[0], a[1], a[2]
    c = np.cos(phi)
    s = np.sin(phi)
    Rm = np.array([
        [c + x * x * (1 - c),     x * y * (1 - c) - z * s, x * z * (1 - c) + y * s],
        [y * x * (1 - c) + z * s, c + y * y * (1 - c),     y * z * (1 - c) - x * s],
        [z * x * (1 - c) - y * s, z * y * (1 - c) + x * s, c + z * z * (1 - c)]])
    return Rm
