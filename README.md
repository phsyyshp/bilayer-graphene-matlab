# Bilayer graphene in MATLAB

Research scripts for studying the band structure, electronic response and superconducting pairing of Bernal-stacked bilayer graphene. The original calculations date from 2023.

## Start with the bands

Open [four_band_model.m](matlab/four_band_model.m) to see how an interlayer potential changes the low-energy bands. The script assembles a four-band Hamiltonian from two layer blocks and an interlayer hopping matrix. It computes the eigenvalues symbolically, converts them to numerical functions and plots energy cuts and contours in momentum space.

For the two-band description, [bernal_diagonalization.m](matlab/bernal_diagonalization.m) writes the Hamiltonian in the Pauli basis,

$$
H(\mathbf{k}) = h_1(\mathbf{k})\sigma_x + h_2(\mathbf{k})\sigma_y + v\sigma_z.
$$

The script obtains the eigenvectors and eigenvalues with `eig` and plots the two branches. A useful check on the plotted spectrum is that the splitting at zero momentum is $2|v|$, since both in-plane coefficients vanish there.

## Other calculations

| Topic | Source | What to look for |
| --- | --- | --- |
| Pauli decomposition | [paulidecomp.m](matlab/paulidecomp.m) | Extracts the identity and three Pauli coefficients of a two-by-two matrix. |
| Polarization | [polarization_tensor_v5.m](matlab/polarization_tensor_v5.m) | Numerically diagonalizes the four-band model and evaluates a particle–hole response integrand on a momentum grid. |
| Random phase approximation | [rpascripting.m](matlab/rpascripting.m) | Distributes independent calculations across a `parfor` loop and assembles the resulting matrix. |
| Triplet pairing | [spectriplet.m](matlab/spectriplet.m) | Constructs a Bogoliubov–de Gennes Hamiltonian using Kronecker products, reorders the basis and selects an eight-dimensional block. |

## Running the band examples

Start a fresh MATLAB session in the repository root with Symbolic Math Toolbox installed. Run the following commands to plot the two-band spectrum.

```matlab
cd matlab
bernal_diagonalization
```

For the four-band calculation, run `four_band_model` from the same folder in a fresh workspace. Compare cuts only after checking the units and parameter values in each script.

## Research notes

- [Fermi surface finder](matlab/cutoff_model/fermi_surface_finder.m) uses root finding to locate points on a constant-energy contour.
- [Linearized gap equation](matlab/integratelinearizedgapeqpolar.m) uses polar coordinates to integrate along the Fermi contour and construct a pairing kernel.
- Keep the model folders separate on the MATLAB path. Some functions share names across models.
- Parallel RPA calculations use Parallel Computing Toolbox. Some exploratory scripts reference external MEX functions that are not bundled here. Code after an early `return` is outside the default calculation.

## Project history

The MATLAB calculations date from April 2023. This edition preserves the original research code and commit timestamps. Documentation has been edited for this edition. Two later revisions affected only an unrelated plot and remain as empty commits after filtering.
