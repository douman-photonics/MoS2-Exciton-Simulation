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

\[
V_{\mathrm{RK}}(r)=
-\frac{\pi e^2}{2\kappa r_0}
\left[
H_0\left(\frac{r}{r_0}\right)
-
Y_0\left(\frac{r}{r_0}\right)
\right],
\]

where:

- \(r\) is the electron–hole separation.
- \(\kappa\) is the effective dielectric constant of the surrounding environment.
- \(r_0\) is the screening length.
- \(H_0\) and \(Y_0\) are the zeroth-order Struve and Bessel functions of the second kind, respectively.

The potential is evaluated numerically using an integral representation.

### 2. Radial Schrödinger Equation

For the exciton ground state with zero angular momentum, the radial equation is

\[
-\frac{\hbar^2}{2\mu}
\left[
\frac{d^2\psi}{dr^2}
+
\frac{1}{r}\frac{d\psi}{dr}
\right]
+
V_{\mathrm{RK}}(r)\psi(r)
=
E\psi(r),
\]

where the reduced mass is

\[
\mu=\frac