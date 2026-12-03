# MoS₂ Exciton Simulation

A MATLAB-based numerical simulation of the ground-state exciton in monolayer molybdenum disulfide (MoS₂), using the Rytova–Keldysh interaction potential and a radial Schrödinger equation solver.

## Overview

This project calculates the ground-state energy, exciton binding energy, radial wavefunction, and radial probability density of an electron–hole pair in monolayer MoS₂.

The electron–hole interaction is described by the Rytova–Keldysh potential, which accounts for non-local dielectric screening in two-dimensional materials. The radial Schrödinger equation is solved numerically using a generalized eigenvalue formulation and a finite-volume discretization.

The project also investigates the dependence of the exciton binding energy on the dielectric environment and evaluates numerical convergence with respect to grid resolution and computational domain size.

## Exciton Schematic

![MoS2 Exciton Schematic](Results/schematic.png)

## Physical Model

### 1. Rytova–Keldysh Interaction Potential

The electron–hole interaction is modeled using

$$
V_{\mathrm{RK}}(r)= -\frac{\pi e^2}{2\kappa r_0}
\left[ H_0\left(\frac{r}{r_0}\right) - Y_0\left(\frac{r}{r_0}\right)
\right]
$$

where:

- $r$ is the electron–hole separation.
- $\kappa$ is the effective dielectric constant of the surrounding environment.
- $r_0$ is the screening length.
- $H_0$ and $Y_0$ are the zeroth-order Struve and Bessel functions of the second kind, respectively.

The potential is evaluated numerically using an integral representation.

### 2. Radial Schrödinger Equation

For the exciton ground state with zero angular momentum, the radial equation is

The radial Schrödinger equation for the exciton ground state is

$$
-\frac{\hbar^2}{2\mu} \left[ \frac{d^2\psi}{dr^2} + \frac{1}{r}\frac{d\psi}{dr}
\right] + V_{\mathrm{RK}}(r)\psi(r) = E\psi(r).
$$

where the reduced mass is

$$
\mu=\frac{m_e m_h}{m_e+m_h}.
$$

The ground-state energy is obtained from the lowest eigenvalue of the discretized Hamiltonian.

The exciton binding energy is defined as

$$
E_b=-E_0,
$$

where $E_0$ is the ground-state energy and the zero of energy corresponds to an unbound electron-hole pair.

### 3. Radial Probability Density

The radial probability density is calculated as

$$
P(r)=2\pi r|\psi(r)|^2.
$$

with the normalization condition

$$
\int_0^\infty P(r)\,dr=1.
$$

The position of the maximum of $P(r)$ represents the most probable electron–hole separation.

## Simulation Parameters

| $$Parameter$$ | $$Value$$ |
|---|---:|
| $$Material$$ | $$MoS₂$$ |
| $$Electron effective mass$$ | \$$(0.47m_0$$\) |
| $$Hole effective mass$$ | \$$(0.54m_0$$\) |
| $$Reduced mass$$ | \$$(0.2513m_0$$\) |
| $$Dielectric constant,$$ \(\$$kappa$$\) | 2.45 |
| $$Screening length,$$ \($$r_0$$\) | 3.30 nm |
| $$Maximum radial distance$$ | 100 nm |
| $$Number of grid points$$ | 5000 |

## Numerical Results

For the parameter set above, the simulation gives the following ground-state results:

| $$Quantity$$ | $$Numerical result$$ |
|---|---:|
| $$Ground-state energy$$ | $$-0.20495180 eV$$ |
| $$Exciton binding energy$$ | $$204.95180 meV$$ |
| $$Wavefunction normalization$$ | $$1.00000000$$ |
| $$Radial probability integral$$ | $$1.00000000$$ |
| $$Most probable separation$$ | $$0.8500 nm$$ |

These values correspond to the numerical settings listed above.

## Results and Visualizations

### 1. Interaction Potential

![Rytova-Keldysh Interaction Potential](Results/01_Interaction_Potential.png)

### 2. Ground-State Wavefunction

<p align="center">
  <img src="Results/02_Ground_State_Wavefunction.png" width="400">
</p>

### 3. Radial Probability Density

<p align="center">
  <img src="(Results/03_Radial_Probability_Density.png" width="400">
</p>

### 4. Binding Energy vs. Dielectric Constant

<p align="center">
  <img src="(Results/04_Binding_Energy_vs_Kappa.png" width="400">
</p>

### 5. Numerical Convergence

<p align="center">
  <img src="(Results/05_Numerical_Convergence.png" width="400">
</p>
### 6. Relative Convergence Error

<p align="center">
  <img src="(Results/06_Relative_Convergence_Error.png" width="400">
</p>

### 7. Domain-Size Convergence

<p align="center">
  <img src="(Results/Results/07_Domain_Size_Convergence.png" width="400">
</p>
## Numerical Convergence

Two numerical convergence tests are included.

**Grid-resolution convergence:** The number of radial grid points is varied while keeping the maximum radial distance fixed at 100 nm.

**Domain-size convergence:** The maximum radial distance is varied while maintaining an approximately constant radial grid spacing of 0.02 nm.

The calculations provide a numerical assessment of the stability of the computed binding energy with respect to these discretization parameters.

## Project Structure

```text
MoS2-Exciton-Simulation/
│
├── MoS2_Exciton_Simulation.m
├── README.md
├── LICENSE
│
└── Results/
    ├── schematic.png
    ├── 01_Interaction_Potential.png
    ├── 02_Ground_State_Wavefunction.png
    ├── 03_Radial_Probability_Density.png
    ├── 04_Binding_Energy_vs_Kappa.png
    ├── 05_Numerical_Convergence.png
    ├── 06_Relative_Convergence_Error.png
    ├── 07_Domain_Size_Convergence.png
    └── Exciton_Results.mat
```

## Requirements

- MATLAB
- MATLAB functions and capabilities: `eigs`, `spdiags`, `sparse`, `table` is not required, and `exportgraphics`.

No external toolbox is required for the numerical integration and eigenvalue calculation used in the main simulation.

## How to Run

1. Clone or download this repository.
2. Open MATLAB.
3. Set the project directory as the current working directory.
4. Run:

```matlab
MoS2_Exciton_Simulation
```

The script performs the simulation, generates the figures, and saves the numerical results in the `Results` directory.

## Saved Numerical Data

The file `Exciton_Results.mat` contains the main simulation outputs, including:

- Physical parameters and effective masses.
- Radial coordinate and interaction potential.
- Ground-state wavefunction.
- Radial probability density.
- Ground-state energy and binding energy.
- Dielectric-constant dependence.
- Grid-resolution convergence data.
- Domain-size convergence data.

The saved data can be loaded in MATLAB using:

```matlab
load('Results/Exciton_Results.mat');
```
## Author

**Douman**  
PhD Student in Photonics  
University of Tabriz

Research Interests: Photonic Crystals, Nonlinear Optics, Excitonic Physics, and Scientific Computing.

## License

This project is distributed under the MIT License.
