import numpy as np;

# These values of c were read off from figure 4 of the paper
c = [11.341, -1.918, -16.138, 2.621, 6.833, -2.624]

def dihedral_potential(dihedral_angle):
    total = 0
    for i in range(len(c)):
        angle = np.cos(dihedral_angle)
        total += c[i] * angle ** i

    return total


print(dihedral_potential(np.pi/2))

def dihedral_probability_distribution(dihedral_angle):
    BOLTZMANN_CONSTANT = 1.38 * 10 ** -23
    NA = 6.022e23
    TEMPERATURE = 700
    beta = 1/(BOLTZMANN_CONSTANT * TEMPERATURE)

    dihedral_potential_converted = dihedral_potential(dihedral_angle) * 1000 / NA  

    boltzmann_factor = np.e**(-1 * beta * dihedral_potential_converted)


    n_slices = 2000
    width = 2 * np.pi / n_slices         

    Z = 0
    for k in range(n_slices):
        phi_prime = k * width
        U_J = dihedral_potential(phi_prime) * 1000 / NA   
        Z += np.exp(-beta * U_J) * width

    return boltzmann_factor/Z



def cumulative_dihedral_probability(dihedral_angle):
    n_slices = 200
    width = dihedral_angle / n_slices         

    total = 0
    for k in range(n_slices):
        phi_prime = k * width
        total += dihedral_probability_distribution(phi_prime) * width   

    return total


# next step was to “applying the inverse function to uniformly distributed values of p_c.”