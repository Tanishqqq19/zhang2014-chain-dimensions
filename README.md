# Reproducing Zhang et al. (2014): Persistence Length of P3HT from DFT Dihedral Potentials

A from scratch Python reimplementation of the numerical method in **Zhang, Gomez and Milner, "Predicting Chain Dimensions of Semiflexible Polymers from Dihedral Potentials," *Macromolecules* 47, 6453 (2014)**, applied to the conjugated polymer P3HT. Starting from only the DFT torsional energy between neighboring thiophene rings, it generates 10,000 random 3D chains and predicts the persistence length N<sub>p</sub> and the mean square end to end distance ⟨R²⟩. Every step is validated against the paper's Supporting Information notebook.

![Tangent correlation fit](P3HT_correlation_fit.png)

**Result: N<sub>p</sub> = 10.38 ± 0.10 repeat units over 5 random seeds (SI notebook: 10.33), or l<sub>p</sub> ≈ 4.1 nm (paper: 4.0 nm). ⟨R²⟩ = 53.0 nm² at N = 25 (SI notebook: ≈ 53 nm²).**

## Validation summary

| Step | SI notebook | This implementation | Result |
|---|---|---|---|
| Fit coefficients c<sub>0</sub> to c<sub>5</sub> | Printed fit output | Identical to all digits shown | Exact |
| kT at 700 K | 5.82013 kJ/mol | 5.82012 kJ/mol | Match |
| ∫ p(φ) dφ over 0 to 2π; p<sub>c</sub> at 0°, 180°, 360° | 1; 0, 0.5, 1 | 1.000000; 0, 0.5000, 1.0000 | Exact |
| Sampled dihedrals vs Boltzmann p(φ) | Should match | Largest gap 1.1 × 10⁻⁴ per degree (peak 0.0062) | Match |
| Chain geometry | 2.548 Å, 1.480 Å, ±15° | All checks pass, second correlation = cos 30° = 0.8660 | Pass |
| Persistence length N<sub>p</sub> | 10.33 repeat units | 10.38 ± 0.10 (5 seeds × 10,000 chains) | Within 1 std |
| ⟨R²⟩ at N = 25 | ≈ 53 nm² (read from plot) | 53.0 nm² | Match |

## Results

### 1. Dihedral potential fit

![Dihedral potential fit](validation_dihedral_potential.png)

The dashed cosine series fit runs through all 19 DFT points from 0° to 180°, with a largest gap of 0.14 kJ/mol, small next to kT = 5.82 kJ/mol. The energy is lowest at 0° (trans), rises to a barrier of about 11.4 kJ/mol just past 90°, then drops to a flat shoulder of about 3.8 to 4 kJ/mol between 160° and 180° (cis). So neighboring rings prefer to lie flat, trans more strongly than cis, and twisting them perpendicular costs the most energy.

| Coefficient | This implementation | SI notebook |
|---|---|---|
| c<sub>0</sub> | 11.3358 | 11.3358 |
| c<sub>1</sub> | −1.94666 | −1.94666 |
| c<sub>2</sub> | −16.3671 | −16.3671 |
| c<sub>3</sub> | 2.73238 | 2.73238 |
| c<sub>4</sub> | 7.04336 | 7.04336 |
| c<sub>5</sub> | −2.68280 | −2.6828 |

### 2. Dihedral probability distribution (Eq. 1)

![Eq. 1 probability distribution](eq1_P3HT_probability.png)

Converting that energy into a Boltzmann probability at 700 K gives the full 0° to 360° picture. The tallest peaks are at 0° and 360° (trans, about 0.0062 per degree), there is a broad, flat second peak around 180° (cis, about 0.0032 per degree, roughly half as likely), and the minima at about 95° and 265° (about 0.0009 per degree) line up with the energy barrier. The distribution integrates to 1.000000 over 0 to 2π.

### 3. Cumulative distribution (Eq. 7)

![Eq. 7 cumulative distribution](eq7_P3HT_cumulative.png)

The cumulative probability is steep where angles are likely (near 0°, 180° and 360°) and almost flat near 90° and 270°, where they are rare. It passes through 0.30 at 90°, exactly 0.5000 at 180° (as the notebook's mirror symmetry requires) and 0.70 at 270°, so about 60% of all twists fall on the trans side. This curve is tabulated once at every whole degree and read backward to turn uniform random numbers into dihedral angles.

### 4. Sampled angles match the Boltzmann distribution

![Sampling histogram](validation_sampling_histogram.png)

The green histogram of all 250,000 sampled angles (25 per chain × 10,000 chains, 5° bins) sits right on the red Eq. 1 curve across the whole range: the trans peaks, the flat cis plateau and both minima. The largest gap between them is 1.1 × 10⁻⁴ per degree, and 49.86% of the angles fall below 180° (expected 50%).

### 5. Mean square end to end distance

![R² vs N](validation_R2_vs_N.png)

⟨R²⟩ rises from 0.16 nm² for a single monomer to about 12 nm² at N = 10, 38 nm² at N = 20 and 53.0 nm² at N = 25, matching the notebook's ≈ 53 nm². The curve bends upward because a 25 monomer chain is only about 2.4 persistence lengths long, so it still behaves partly like a stiff rod, where ⟨R²⟩ grows faster than linearly with N. This is the same trend as the paper's Fig. 8.

### 6. Persistence length (Eq. 8)

The plot at the top shows the log of the tangent correlation ⟨v<sub>0</sub>·v<sub>n</sub>⟩ against the number of repeat units n. The red simulation points fall on a straight line from 0 at n = 0 to about −2.3 at n = 24, so the correlation decays exponentially, as the wormlike chain model predicts. The first two values are exactly 1.000 and 0.866 (cos 30°), as the geometry requires. The slope gives N<sub>p</sub>: after about 10 repeat units, the chain has lost about 63% (1 − 1/e) of its memory of its starting direction.

The plot shows a single run (N<sub>p</sub> = 10.61). Because the chains are random, N<sub>p</sub> varies slightly between runs, so the script repeats the full 10,000 chain calculation over 5 random seeds: **N<sub>p</sub> = 10.38 ± 0.10 repeat units**, within one standard deviation of the notebook's 10.33. With 0.398 nm per repeat unit, that is **l<sub>p</sub> ≈ 4.1 nm**, compared with 4.0 nm in the paper and 3.0 nm from experiment.

## About

I built this as part of my persistence length research with The Jackson Group at UIUC. The goal was to reproduce the paper's numerical approach and validate each stage against the SI notebook, as groundwork for extending the method to other polymers. The scope is P3HT and the numerical approach only.

## Running it

```bash
pip install -r requirements.txt
python implementation.py
```

All six plots are saved to the current directory, and the validation checks (fit error, histogram error, ⟨R²⟩ at N = 25, N<sub>p</sub> over 5 seeds) are printed to the terminal. Chains are built in plain Python loops, so a full run takes a while.

## How it works

1. Fit the DFT dihedral potential with U(φ) = Σ c<sub>n</sub> cos<sup>n</sup>φ (n = 0 to 5) by linear least squares, c = (AᵀA)⁻¹Aᵀy.
2. Convert it to a Boltzmann probability p(φ) at 700 K (Eq. 1), normalized with `scipy.integrate.quad`.
3. Tabulate the cumulative probability (Eq. 7) at 361 angles from 0° to 360°.
4. Sample dihedral angles by inverse transform sampling, interpolating the table with `np.interp`.
5. Build each chain from a straight all trans backbone (25 monomers, each a 2.548 Å ring plus a 1.480 Å inter ring bond deflected ±15°) and apply each twist by rotating every later bond about the inter ring bond (`scipy.spatial.transform.Rotation`).
6. Average the tangent correlation over 10,000 chains and fit ln⟨v<sub>0</sub>·v<sub>n</sub>⟩ = −n / N<sub>p</sub> (Eq. 8), so N<sub>p</sub> = −1/slope.

## Reference

W. Zhang, E. D. Gomez and S. T. Milner, "Predicting Chain Dimensions of Semiflexible Polymers from Dihedral Potentials," *Macromolecules* 47, 6453 (2014). [doi:10.1021/ma500923r](https://doi.org/10.1021/ma500923r)
