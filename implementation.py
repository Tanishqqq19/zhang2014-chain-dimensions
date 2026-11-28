import numpy as np
import math
from scipy import integrate

GAS_CONSTANT = 0.008314          # kJ/(mol K), the per-mole Boltzmann constant
TEMPERATURE = 700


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



def least_squares_formula():
    matrix_A = np.zeros((19,6))
    
    for i in range(0, 181, 10):
        rad = math.radians(i)
        angle1 = math.cos(rad) ** 0
        angle2 = math.cos(rad) ** 1
        angle3 = math.cos(rad) ** 2
        angle4 = math.cos(rad) ** 3
        angle5 = math.cos(rad) ** 4
        angle6 = math.cos(rad) ** 5

        
        angle_row = [angle1, angle2, angle3, angle4, angle5, angle6]
        index = i // 10
        matrix_A[index] = angle_row

    y = np.zeros(19)
    for i in range(19):
        y[i] = P3HT_DFT[i][1]


    formula_complete = np.linalg.inv(matrix_A.T @ matrix_A) @ matrix_A.T @ y

    return formula_complete



def dihedral_potential(phi, c):
    complete_potential = 0
    for i in range(6):
        complete_potential += c[i] * math.cos(phi) ** i

    return complete_potential


def boltzmann_factor(phi, c):

    beta = 1/ (GAS_CONSTANT * TEMPERATURE)
    return math.exp(-1 * beta * dihedral_potential(phi, c))


# c = least_squares_formula()
# print(dihedral_potential(0, c))               # ≈ 0.11  (trans)
# print(dihedral_potential(math.pi/2, c))       # ≈ 11.34 (90°)
# print(boltzmann_factor(math.pi/2, c))         # ≈ 0.14

"""
The reason you need args is because the scipy works by calling the function but at different angles. 
So, you need the args because there are multiple parameters.
"""


def dihedral_probability_distribution(phi, c):    # EQN 1 
    result = integrate.quad(boltzmann_factor, 0, 2 * math.pi, args=(c,))[0]
    
    return boltzmann_factor(phi, c) / result



# print(dihedral_probability_distribution(math.pi / 2, c))  
"""
The function (cumulative_dihedral_probability) basically tells you that given an angle, what's the probablity of that angle
"""

def cumulative_dihedral_probability(phi, distribution, c): # EQN 7 
    result = integrate.quad(distribution, 0, phi, args=(c, ))[0]  
    return result


"""
The function (inverse_cumulative_probability) basically tells you that given a probablity, what's the angle
Say the probability, of a 90 degree twist is 0.3026 and 91 degree is 0.3035
In this function, we do linear interpolation.
Interpolating means drawing a straight line between those two rows and reading off the answer, about 90.4° if the probability we are given is 0.3030.
"""
def inverse_cumulative_probability():
