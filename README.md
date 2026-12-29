# Numerical Quantum Mechanics

A computational study of one-dimensional quantum systems using finite-difference methods and numerical linear algebra.

This project numerically solves the time-independent Schrödinger equation for:

1. **Infinite Potential Well**
2. **Quantum Harmonic Oscillator**

The numerical results are compared with analytical solutions to study energy eigenvalues, wavefunctions, expectation values, uncertainties, and numerical convergence.

---

## Objectives

The main objectives of this project are:

- Solve the time-independent Schrödinger equation numerically.
- Construct the Hamiltonian using finite-difference methods.
- Calculate energy eigenvalues and eigenstates.
- Compare numerical and analytical energy levels.
- Compare numerical and analytical wavefunctions.
- Calculate expectation values of position and momentum.
- Calculate position and momentum uncertainties.
- Verify the Heisenberg uncertainty principle.
- Study numerical convergence with grid resolution.
- Investigate how numerical error changes for higher quantum states.

---

# 1. Numerical Method

The time-independent Schrödinger equation is
```math
$$
\hat{H}\psi(x)=E\psi(x)
$$
```
where the Hamiltonian is

```math
\hat{H}
=
-\frac{\hbar^2}{2m}\frac{d^2}{dx^2}
+
V(x)
```

The second derivative is approximated using the central finite-difference formula:

```math
\frac{d^2\psi}{dx^2}
\approx
\frac{\psi_{i+1}-2\psi_i+\psi_{i-1}}
{(\Delta x)^2}
```

This produces a tridiagonal Hamiltonian matrix.

The numerical eigenvalue problem is then

```math
H\mathbf{\psi}=E\mathbf{\psi}
```

The eigenvalues represent the allowed energy levels, while the corresponding eigenvectors represent the numerical wavefunctions.

---

# 2. Infinite Potential Well

## Physics

The infinite square well is defined by


$$
V(x)=
\left \{
\begin{array}{11}
0, & 0<x<L \\
\infty, & \text{otherwise}
\end{array}
\right.
$$

The wavefunction must satisfy the boundary conditions

```math
\psi(0)=0
```

and

```math
\psi(L)=0
```

The analytical energy levels are
```math
$$
E_n=
\frac{n^2\pi^2\hbar^2}{2mL^2}
$$
```
with

```math
n=1,2,3,\ldots
```

The analytical wavefunctions are
```math
$$
\psi_n(x)
=
\sqrt{\frac{2}{L}}
\sin\left(\frac{n\pi x}{L}\right)
$$
```
---

## Numerical Setup

For the numerical calculation:

```text
Grid points: 500
Grid spacing: 0.002004008016032064
Hamiltonian size: 498 × 498
```

Dimensionless units were used:

```text
hbar = 1
m = 1
L = 1
```

---

## Energy Results

| n | Numerical Energy | Analytical Energy | Error |
|---:|---:|---:|---:|
| 1 | 4.934786 | 4.934802 | 0.000330% |
| 2 | 19.738948 | 19.739209 | 0.001321% |
| 3 | 44.411900 | 44.413220 | 0.002973% |
| 4 | 78.952663 | 78.956835 | 0.005285% |
| 5 | 123.359868 | 123.370055 | 0.008257% |

The numerical energies agree very closely with the analytical solution.

The error increases gradually for higher states because higher-energy wavefunctions contain more spatial oscillations and are more sensitive to the finite grid resolution.

---

## Infinite Well Convergence

The ground-state energy was calculated for different numbers of grid points.

| Grid points N | Numerical Energy | Error |
|---:|---:|---:|
| 50 | 4.933112 | 0.034250% |
| 100 | 4.934388 | 0.008391% |
| 200 | 4.934700 | 0.002077% |
| 500 | 4.934786 | 0.000330% |
| 1000 | 4.934798 | 0.000082% |

The error decreases strongly as the grid becomes finer.

This demonstrates numerical convergence toward the analytical solution.

---

# 3. Expectation Values — Infinite Well

For the ground state, the numerical calculation gives:

| Quantity | Numerical | Analytical |
|---|---:|---:|
| `<x>` | 0.500000 | 0.500000 |
| `<x²>` | 0.282673 | 0.282673 |
| `<p>` | 0 | 0 |
| `<p²>` | 9.869474 | 9.869604 |

For the infinite well ground state,

```math
\langle x\rangle=\frac{L}{2}
```

and

```math
\langle x^2\rangle
=
L^2
\left(
\frac{1}{3}
-
\frac{1}{2\pi^2}
\right)
```

The momentum expectation value is

```math
\langle p\rangle=0
```

and

```math
\langle p^2\rangle
=
\frac{\hbar^2\pi^2}{L^2}
```

The numerical uncertainties were

```text
Delta x = 0.180756
Delta p = 3.141572
Delta x Delta p = 0.567858
```

compared with the analytical value

```text
Delta x Delta p = 0.567862
```

The result satisfies the Heisenberg uncertainty relation:

```math
\Delta x\,\Delta p
\geq
\frac{\hbar}{2}
```

---

# 4. Quantum Harmonic Oscillator

## Physics

The one-dimensional harmonic oscillator has the potential

$$
V(x)=\frac{1}{2}m\omega^2x^2
$$

The Schrödinger equation is

```math
\left[
-\frac{\hbar^2}{2m}
\frac{d^2}{dx^2}
+
\frac{1}{2}m\omega^2x^2
\right]
\psi(x)
=
E\psi(x)
```

Unlike the infinite potential well, the harmonic oscillator has a smoothly varying potential.

---

## Analytical Energy Levels

The exact energy levels are

$$
E_n=
\left(n+\frac{1}{2}\right)\hbar\omega
$$

with

```math
n=0,1,2,3,\ldots
```

For the dimensionless parameters

```text
hbar = 1
m = 1
omega = 1
```

the expected energy levels are

```text
E0 = 0.5
E1 = 1.5
E2 = 2.5
E3 = 3.5
E4 = 4.5
```

---

## Numerical Setup

```text
Grid range: -5 to +5
Grid points: 500
Hamiltonian size: 498 × 498
```

The harmonic oscillator potential is included directly on the diagonal of the Hamiltonian matrix.

The Hamiltonian therefore contains both kinetic and potential-energy contributions.

---

## Harmonic Oscillator Energy Results

| n | Numerical Energy | Analytical Energy | Error |
|---:|---:|---:|---:|
| 0 | 0.499987 | 0.500000 | 0.002510% |
| 1 | 1.499937 | 1.500000 | 0.004183% |
| 2 | 2.499837 | 2.500000 | 0.006523% |
| 3 | 3.499687 | 3.500000 | 0.008930% |
| 4 | 4.499498 | 4.500000 | 0.011155% |

The numerical energy levels reproduce the expected equally spaced harmonic-oscillator spectrum with very small errors.

---

# 5. Harmonic Oscillator Convergence

The ground-state energy was calculated using different grid resolutions.

| Grid points N | Numerical Energy | Error |
|---:|---:|---:|
| 50 | 0.49869504 | 0.260991% |
| 100 | 0.49968095 | 0.063810% |
| 200 | 0.49992108 | 0.015785% |
| 500 | 0.49998745 | 0.002510% |
| 1000 | 0.49999687 | 0.000626% |

The error decreases rapidly as the number of grid points increases.

This demonstrates the convergence of the finite-difference numerical solution.

---

# 6. Harmonic Oscillator Wavefunctions

The analytical harmonic-oscillator wavefunctions have the form
```math
$$
\psi_n(x)
=
\frac{1}
{\sqrt{2^n n!\sqrt{\pi}}}
e^{-x^2/2}
H_n(x)
$$
```
for the dimensionless system used in this project, where `H_n(x)` represents the Hermite polynomial.

The numerical wavefunctions were obtained directly from the eigenvectors of the Hamiltonian matrix.

The numerical and analytical wavefunctions show excellent agreement.

An important physical property is the number of nodes:

```text
n = 0 → 0 nodes
n = 1 → 1 node
n = 2 → 2 nodes
n = 3 → 3 nodes
n = 4 → 4 nodes
```

---

# 7. Harmonic Oscillator Expectation Values

For the ground state, the analytical expectation values are

```math
\langle x\rangle=0
```

```math
\langle x^2\rangle
=
\frac{\hbar}{2m\omega}
```

```math
\langle p\rangle=0
```

```math
\langle p^2\rangle
=
\frac{m\hbar\omega}{2}
```

The numerical results were:

| Quantity | Numerical | Analytical | Error |
|---|---:|---:|---:|
| `<x>` | 0.000000 | 0 | ~0% |
| `<x²>` | 0.499975 | 0.500000 | 0.005021% |
| `<p>` | 0 | 0 | ~0% |
| `<p²>` | 0.499925 | 0.500000 | 0.015059% |
| `Δx` | 0.707089 | 0.707107 | 0.002510% |
| `Δp` | 0.707054 | 0.707107 | 0.007530% |
| `ΔxΔp` | 0.499950 | 0.500000 | 0.010040% |

The uncertainty product is extremely close to the Heisenberg lower bound:
```math
$$
\Delta x\Delta p
=
\frac{\hbar}{2}
$$
```
for the ground state.

Thus, the harmonic oscillator ground state is a **minimum-uncertainty state**.

---

# 8. Energy Error vs Quantum Number

The numerical energy error was also examined for the first five harmonic-oscillator states.

| n | Energy Error |
|---:|---:|
| 0 | 0.002510% |
| 1 | 0.004183% |
| 2 | 0.006523% |
| 3 | 0.008930% |
| 4 | 0.011155% |

The error increases gradually with quantum number.

Higher-energy states have more oscillatory wavefunctions, making them more sensitive to the finite spatial resolution of the numerical grid.

---

# 9. Results Summary

### Infinite Potential Well

- Numerical energy levels agree with analytical values to better than `0.01%` for the first five states.
- Ground-state energy error decreases from `0.034250%` at `N=50` to `0.000082%` at `N=1000`.
- Numerical wavefunctions reproduce the analytical sinusoidal states.
- Expectation values and uncertainty agree closely with analytical results.

### Harmonic Oscillator

- Numerical energy levels reproduce the expected spectrum accurately.
- Ground-state energy error decreases from `0.260991%` at `N=50` to `0.000626%` at `N=1000`.
- Numerical wavefunctions agree closely with analytical Hermite-Gaussian wavefunctions.
- The ground-state uncertainty product is approximately `hbar/2`.
- Numerical errors increase gradually for higher quantum states.

---

# 10. Repository Structure

```text
Numerical-Quantum-Mechanics/
│
├── figures/
│   ├── convergence_ground_state.png
│   ├── har_osc_wavefunc.png
│   ├── num_vs_ana_har_osc_wavefunc.png
│   ├── num_vs_analyt_wavefunc.png
│   ├── num_wavefunction.png
│   └── potential.png
│
├── harmonic-osc.py
├── infinite-pot-well.py
├── requirements.txt
├── results.txt
└── README.md
```

---

# 11. Figures

The `figures/` directory contains plots showing:

- Harmonic oscillator potential
- Numerical wavefunctions
- Numerical vs analytical wavefunctions
- Ground-state energy convergence
- Harmonic oscillator wavefunction comparison

---

# 12. Requirements

The project uses:

```text
numpy
matplotlib
scipy
```

Install the required packages with:

```bash
python -m pip install -r requirements.txt
```

---

# 13. Key Computational Concepts

This project demonstrates practical applications of:

- Finite-difference methods
- Numerical differential equations
- Matrix construction
- Tridiagonal Hamiltonians
- Eigenvalue decomposition
- Numerical linear algebra
- Numerical normalization
- Expectation-value calculations
- Numerical differentiation
- Convergence analysis
- Error analysis
- Quantum uncertainty

---

# 14. Conclusion

This project demonstrates how analytical quantum-mechanical problems can be converted into numerical matrix problems and solved computationally.

The finite-difference method successfully reproduces the known solutions of both the infinite potential well and the quantum harmonic oscillator.

The close agreement between numerical and analytical results, together with the convergence studies, demonstrates that the numerical implementation is reliable and that increasing the spatial resolution systematically improves the accuracy of the calculated physical quantities.

The project provides a foundation for extending the numerical framework to more complicated quantum systems where analytical solutions are not available.
