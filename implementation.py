import numpy as np
import math
import matplotlib.pyplot as plt    
from scipy import integrate
from scipy.spatial.transform import Rotation


GAS_CONSTANT = 8.314462618e-3          # kJ/(mol K), the per-mole Boltzmann constant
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
    
    for i in range(19):
        cosine_angle = math.cos(math.radians(i * 10))
        matrix_A[i] = [cosine_angle ** power for power in range(6)]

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


"""
The reason you need args is because the scipy works by calling the function but at different angles. 
So, you need the args because there are multiple parameters.
"""


def dihedral_probability_distribution(phi, c):    # EQN 1 
    result = integrate.quad(boltzmann_factor, 0, 2 * math.pi, args=(c,))[0] # the integral calls boltzmann_factor function like boltzmann_factor(the varying phi, c)
    
    return boltzmann_factor(phi, c) / result



# print(dihedral_probability_distribution(math.pi / 2, c))  
"""
The function (cumulative_dihedral_probability) basically tells you that given an angle, what's the probablity of that angle from 0 to phi
"""


def cumulative_dihedral_probability(phi, c): # EQN 7 
    result = integrate.quad(dihedral_probability_distribution, 0, phi, args=(c, ))[0]  # the integral calls dihedral_probability_distribution function like dihedral_probability_distribution(the varying phi, c)
    return result


"""
The function (inverse_cumulative_probability) basically tells you that given a probablity, what's the angle
Say the probability, of a twist upto 90 degree twist is 0.3026 and upto 91 degree is 0.3035
In this function, we do linear interpolation.
Interpolating means drawing a straight line between those two rows and reading off the answer, about 90.4° if the probability we are given is 0.3030.
"""
def inverse_cumulative_probability(u, angles_deg, p_c): 
    # here u is the probability from 0 to 1 you want to enter into the function whose angle you want to find out
    return np.interp(u, p_c, angles_deg)     


"""
WHY WE NEED THIS TABLE (eq 7 table)

To build random chains we need random dihedral angles that follow p(phi).
We do this with inverse transform sampling: pick a random u between 0 and 1,
then find the angle phi where p_c(phi) = u.

Problem: there is no formula that goes from probability back to angle.
Eq 7 (p_c) is an integral, and we can't rearrange p_c(phi) = u to solve for phi.

Solution (from the paper: "constructed by interpolating a table of values
{phi_i, p_c(phi_i)}", and the SI notebook's pIntTable):
  1. Compute p_c at every whole degree from 0 to 360 ONCE (361 integrals).
  2. Store the angles and the p_c values in two NumPy arrays (row i goes with row i).
  3. To get an angle for any u, read the table BACKWARD with np.interp
     (linear interpolation between the two nearest rows).

Why arrays and not a dictionary: a random u is never exactly a key in the table,
so we need np.interp to fill in between rows, and np.interp needs sorted arrays.

Why it's fast: the slow part (integrals) happens only 361 times here. After that,
each of the 250,000 random angles (25 per chain x 10,000 chains) is just a quick
interpolation, with no integrals.
"""


def build_cumulative_table(c):
    angles_deg = np.arange(0, 361)                 # 0, 1, 2, ..., 360 degrees
    p_c = np.zeros(361)
    for i in range(361):
        phi = math.radians(angles_deg[i])          # the phi works in radians
        p_c[i] = cumulative_dihedral_probability(phi, c)
        # quad varies phi itself; c is passed down through args to dihedral_potential, which uses it
    return angles_deg, p_c


c = least_squares_formula()
angles_deg, p_c = build_cumulative_table(c)       

# print(angles_deg, p_c)


def plot_probability_distribution(): # This is the graph of eqn1

    grid_deg = np.linspace(0, 360, 721)              # 721 angles from 0 to 360, every 0.5°, for a smooth curve

    p_values = []
    for angle in grid_deg:
        p = dihedral_probability_distribution(math.radians(angle), c)   # eq 1 works in radians
        p_values.append(p * math.pi / 180)           # per radian → per degree, to match the notebook's plot

    plt.plot(grid_deg, p_values, color="red")
    plt.xlabel("Dihedral angle φ (degrees)")
    plt.ylabel("Probability per degree")
    plt.title("Eq 1: how likely each twist angle is for P3HT")
    plt.xticks([0, 90, 180, 270, 360])
    plt.yticks([0.000, 0.002, 0.004, 0.006, 0.008])
    plt.xlim(0, 360)
    plt.grid(alpha=0.3)
    plt.savefig("eq1_P3HT_probability.png", dpi=150)   
    plt.close()                                        
# plot_probability_distribution()


def plot_graphs_tocheck(): # This is the graph of eqn7
    plt.plot(angles_deg, p_c)
    plt.xlabel("Dihedral angle (degrees)")
    plt.ylabel("Cumulative probability")
    plt.title("Eq 7 test for P3HT")
    plt.xticks([0, 90, 180, 270, 360])     
    plt.yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    plt.xlim(0, 360)                       
    plt.ylim(0, 1)                       
    plt.grid(alpha=0.3)                    
    plt.savefig("eq7_P3HT_cumulative.png", dpi=150)
    plt.close()
# plot_graphs_tocheck()

"""
This code helps generate 25 dihedral angles.
This is basically polymer generation.
We created random probabilities from 0 to 1 and then used the inverse formula to create 25 angles
"""
def polymer_generation(angles, p_c):  
    randomised_chains = np.random.random((10000,25))
    return inverse_cumulative_probability(randomised_chains, angles, p_c) # Here the angles and p_c are from the cumulative table

# print(polymer_generation(angles_deg, p_c))

"""We now need to create the trans backbone"""


"""
all_trans_backbone: the straight starting chain (every dihedral = 0, i.e. all trans).
From the SI notebook (e[1]–e[4] and chain[n]):
  each P3HT monomer = one ring (2.548 Å, along z) + one inter-ring bond (1.480 Å, tilted 15°).
  Inter-ring bonds alternate +15° and -15°, so the chain zigzags but runs straight overall.
  25 monomers = 50 bond vectors (the notebook's chain[50]).
The 15° deflection angle is fixed here and never changes.
"""
def all_trans_backbone():
    ring_length = 2.548                      
    bond_length = 1.480                      
    deflection  = math.pi / 12             

    ring      = [0, 0, ring_length]
    bond_up   = [bond_length * math.sin(deflection),  0, bond_length * math.cos(deflection)]
    bond_down = [bond_length * math.sin(-deflection), 0, bond_length * math.cos(-deflection)]
    pattern   = [ring, bond_up, ring, bond_down]           

    bonds = np.zeros((50, 3))                   # 50 rows (sticks) × 3 columns (x, y, z)
    for k in range(50):
        bonds[k] = pattern[k % 4]

    return bonds


"""
rotate_everything_after: apply ONE dihedral twist.
Spins every bond AFTER bond k around bond k by phi (radians).
Bond k itself and everything before it stay put.
"""
def rotate_everything_after(bonds, k, phi):
    axis  = bonds[k] / np.linalg.norm(bonds[k])            
    twist = Rotation.from_rotvec(phi * axis)               
    bonds[k+1:] = twist.apply(bonds[k+1:])                 


"""
random_chain: build one random P3HT chain.
Start from a fresh copy of the straight backbone, then twist at every inter-ring bond
Each twist works on the already-twisted chain, so the twists add up along the chain.
The 25th twist is at the last bond, with nothing after it, so it has no effect.
"""
def random_chain(backbone, chain_angles_deg):
    bonds = backbone.copy()                                
    inter_ring_bonds = range(1, len(bonds), 2)             
    for k, phi_deg in zip(inter_ring_bonds, chain_angles_deg):
        rotate_everything_after(bonds, k, math.radians(phi_deg))
    return bonds


backbone = all_trans_backbone()                      
dihedral_angles = polymer_generation(angles_deg, p_c)      

chain = random_chain(backbone, dihedral_angles[0])          

# print(backbone)

"""
finds the cosine of the inter ring vectors from ring 1, 2, 3, 4 .... 24

"""


def find_angle_each_monomer(bonds):
    first_bond = bonds[1]
    correlations = []
    for i in range(1, len(bonds), 2):
        cos_angle = np.dot(first_bond, bonds[i]) / (np.linalg.norm(first_bond) * np.linalg.norm(bonds[i]))
        correlations.append(cos_angle)

    return np.array(correlations)


def average_correlations(backbone, dihedral_angles):
    cos_table = np.zeros((10000, 25))

    for i in range(10000):
        chain = random_chain(backbone, dihedral_angles[i])
        cos_table[i] = find_angle_each_monomer(chain)       

    return cos_table.mean(axis=0)           
    
 

def persistence_length(correlation): # EQN 8 implementation
    n = np.arange(len(correlation))                             
    slope, intercept = np.polyfit(n, np.log(correlation), 1)    
    Np = -1 / slope
    return Np, slope, intercept


"""
plot_correlation_fit - eqn 8 implemented
"""
def plot_correlation_fit(correlation, slope, intercept, Np):
    n = np.arange(len(correlation))
    plt.scatter(n, np.log(correlation), color="red", label="simulation")
    plt.plot(n, intercept + slope * n, color="black", label=f"fit: Np = {Np:.2f}")
    plt.xlabel("Repeat units n")
    plt.ylabel("log <v0·vn>")
    plt.title("P3HT tangent correlation (eq 8)")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.savefig("P3HT_correlation_fit.png", dpi=150)
    plt.close()



def validate_sampling():
    samples = dihedral_angles.flatten()                        

    counts, edges = np.histogram(samples, bins=72, range=(0, 360), density=True)
    centers = (edges[:-1] + edges[1:]) / 2

    expected = np.array([dihedral_probability_distribution(math.radians(a), c) for a in centers]) * math.pi / 180

    max_error = np.max(np.abs(counts - expected))
    

    plt.bar(centers, counts, width=5, alpha=0.6, color="green", label="250,000 sampled angles")
    plt.plot(centers, expected, color="red", label="Boltzmann p(φ), eq 1")
    plt.xlabel("Dihedral angle φ (degrees)"); plt.ylabel("Probability per degree")
    plt.xticks([0, 90, 180, 270, 360]); plt.legend(); plt.grid(alpha=0.3)
    plt.title("Validation: sampled dihedrals follow the Boltzmann distribution")
    plt.savefig("validation_sampling_histogram.png", dpi=150); plt.close()

    print("largest histogram vs Boltzmann difference:", max_error)  
    print("peak at trans:", counts[0], " notebook plot ≈ 0.006")
    print("fraction below 180°:", (samples < 180).mean(), " expected 0.5")


def validate_persistence_length(n_repeats):
    results = []
    for seed in range(n_repeats):
        np.random.seed(seed)                                   
        angles = polymer_generation(angles_deg, p_c)
        corr = average_correlations(backbone, angles)
        Np, slope, intercept = persistence_length(corr)
        results.append(Np)
        print(f"seed {seed}: slope = {slope:.5f}, Np = {Np:.3f}")

    return (f"Np = {np.mean(results):.2f} ± {np.std(results):.2f}   (notebook: 10.3279)")


"""
plot_dihedral_potential: validation of the fit (notebook p.1 / paper Fig 4).
"""
def plot_dihedral_potential():
    dft_angles   = [point[0] for point in P3HT_DFT]
    dft_energies = [point[1] for point in P3HT_DFT]

    grid_deg = np.linspace(0, 180, 361)
    fitted = [dihedral_potential(math.radians(a), c) for a in grid_deg]

    fit_at_points = [dihedral_potential(math.radians(a), c) for a in dft_angles]
    max_gap = max(abs(f - e) for f, e in zip(fit_at_points, dft_energies))
    print(f"largest fit vs DFT difference: {max_gap:.3f} kJ/mol")

    plt.scatter(dft_angles, dft_energies, color="red", label="DFT data (notebook)")
    plt.plot(grid_deg, fitted, color="red", linestyle="--", label="cosine-series fit")
    plt.xlabel("Dihedral angle (degrees)")
    plt.ylabel("Dihedral potential (kJ/mol)")
    plt.title("Validation: P3HT dihedral potential fit")
    plt.xticks([0, 45, 90, 135, 180])
    plt.legend()
    plt.grid(alpha=0.3)
    plt.savefig("validation_dihedral_potential.png", dpi=150)
    plt.close()


"""
plot_mean_square_distance: <R²> vs N (notebook p.5 / paper Fig 8).
"""
def plot_mean_square_distance():
    R2_sum = np.zeros(25)
    for i in range(len(dihedral_angles)):
        chain = random_chain(backbone, dihedral_angles[i])
        for N in range(1, 26):
            end_to_end = chain[:2 * N].sum(axis=0)        # end-to-end vector of the first N monomers
            R2_sum[N - 1] += end_to_end @ end_to_end      # squared length (Å²)

    R2_nm2 = R2_sum / len(dihedral_angles) * 0.01         # average, then Å² → nm²
    print(f"<R²> at N = 25: {R2_nm2[-1]:.1f} nm²   (notebook plot ≈ 53 nm²)")

    plt.plot(range(1, 26), R2_nm2, "o-", color="red")
    plt.xlabel("Degree of polymerization N")
    plt.ylabel("<R²> (nm²)")
    plt.title("Validation: P3HT <R²> vs N")
    plt.xticks([1, 5, 10, 15, 20, 25])
    plt.grid(alpha=0.3)
    plt.savefig("validation_R2_vs_N.png", dpi=150)
    plt.close()


plot_dihedral_potential()
plot_mean_square_distance()   

validate_sampling()
print(validate_persistence_length(5))

backbone = all_trans_backbone()                         
dihedral_angles = polymer_generation(angles_deg, p_c)          

correlation = average_correlations(backbone, dihedral_angles)
Np, slope, intercept = persistence_length(correlation)
plot_correlation_fit(correlation, slope, intercept, Np)

print("first values:", correlation[:3])    
print("fit:", intercept, slope)            
print("Np:", Np)                           