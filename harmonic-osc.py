import numpy as np
import matplotlib.pyplot as plt
from scipy.special import eval_hermite, factorial

# Physical parameters
hbar = 1.0
m = 1.0
omega = 1.0

# Numerical grid
x_max = 5.0
N = 500

x = np.linspace(-x_max, x_max, N)

# Harmonic oscillator potential
V = 0.5 * m * omega**2 * x**2

# Plot
plt.figure(figsize=(8, 5))
plt.plot(x, V)

plt.xlabel("x")
plt.ylabel("V(x)")
plt.title("Harmonic Oscillator Potential")

plt.grid()
plt.show()

dx = x[1] - x[0]

# Interior points
x_interior = x[1:-1]
V_interior = V[1:-1]

N_interior = len(x_interior)

# Hamiltonian
H = np.zeros((N_interior, N_interior))

factor = hbar**2 / (2 * m * dx**2)

for i in range(N_interior):

    # Diagonal: kinetic + potential
    H[i, i] = 2 * factor + V_interior[i]

    # Lower diagonal
    if i > 0:
        H[i, i-1] = -factor

    # Upper diagonal
    if i < N_interior - 1:
        H[i, i+1] = -factor

print("Hamiltonian shape:", H.shape)

# Solve the eigenvalue problem
eigenvalues, eigenvectors = np.linalg.eigh(H)

# Sort the eigenvalues
indices = np.argsort(eigenvalues)
eigenvalues = eigenvalues[indices]
eigenvectors = eigenvectors[:, indices]

# Print the first five energy levels
print("\nFirst five numerical energy levels:")

for n in range(5):
    print(f"E_{n} = {eigenvalues[n]:.6f}")

# Analytical energy levels
n_values = np.arange(0, 6)

analytical_energies = (
    (n_values + 1/2)*hbar*omega
)

print("\nComparison of energy levels:")

for i in range(5):
    numerical = eigenvalues[i]
    analytical = analytical_energies[i]

    error = abs(numerical - analytical) / analytical * 100

    print(
        f"n={i}: "
        f"Numerical={numerical:.6f}, "
        f"Analytical={analytical:.6f}, "
        f"Error={error:.6f}%"
    )

# Plot the first three numerical wavefunctions

numerical_wavefunctions = []

plt.figure(figsize=(8, 5))

for n in range(5):

    psi_interior = eigenvectors[:, n]

    psi = np.zeros(N)
    psi[1:-1] = psi_interior

    # Normalize
    norm = np.sqrt(np.trapezoid(psi**2, x))
    psi = psi / norm

    numerical_wavefunctions.append(psi)

    plt.plot(x, psi, label=f"n={n+1}")

plt.xlabel("x")
plt.ylabel("Wavefunction ψ(x)")
plt.title("Numerical Wavefunctions: Harmonic Oscillator")
plt.legend()
plt.grid()
plt.show()

# Compare numerical and analytical wavefunctions

plt.figure(figsize=(9, 6))

for n in range(5):

    # Numerical wavefunction
    psi_numerical = numerical_wavefunctions[n]

    # Analytical wavefunction
    normalization = 1 / np.sqrt(
        2**n * factorial(n) * np.sqrt(np.pi)
    )

    psi_analytical = (
        normalization
        * np.exp(-x**2 / 2)
        * eval_hermite(n, x)
    )

    # Fix arbitrary sign of numerical eigenvector
    overlap = np.trapezoid(
        psi_numerical * psi_analytical,
        x
    )

    if overlap < 0:
        psi_numerical = -psi_numerical

    plt.plot(
        x,
        psi_numerical,
        label=f"Numerical n={n}"
    )

    plt.plot(
        x,
        psi_analytical,
        "--",
        label=f"Analytical n={n}"
    )

plt.xlabel("x")
plt.ylabel("Wavefunction ψ(x)")
plt.title("Numerical vs Analytical Harmonic Oscillator Wavefunctions")
plt.legend()
plt.grid()
plt.show()

N_values = [50, 100, 200, 500, 1000]

errors = []

for N_test in N_values:

    # Grid
    x_test = np.linspace(-x_max, x_max, N_test)
    dx_test = x_test[1] - x_test[0]

    # Potential
    V_test = 0.5 * m * omega**2 * x_test**2

    # Interior points
    V_interior_test = V_test[1:-1]
    N_interior_test = N_test - 2

    # Hamiltonian
    H_test = np.zeros(
        (N_interior_test, N_interior_test)
    )

    factor_test = hbar**2 / (
        2 * m * dx_test**2
    )

    for i in range(N_interior_test):

        H_test[i, i] = (
            2 * factor_test
            + V_interior_test[i]
        )

        if i > 0:
            H_test[i, i-1] = -factor_test

        if i < N_interior_test - 1:
            H_test[i, i+1] = -factor_test

    # Calculate eigenvalues
    eigenvalues_test = np.linalg.eigvalsh(H_test)

    # Ground-state energy
    numerical_energy = eigenvalues_test[0]

    # Analytical ground-state energy
    analytical_energy = 0.5 * hbar * omega

    # Percentage error
    error = (
        abs(numerical_energy - analytical_energy)
        / analytical_energy
        * 100
    )

    errors.append(error)

    print(
        f"N = {N_test}, "
        f"Energy = {numerical_energy:.8f}, "
        f"Error = {error:.6e}%"
    )


# calculating uncertainity of x and p

# Choose the quantum state
n = 0

psi = numerical_wavefunctions[n]
normalization = np.trapezoid(psi**2, x)
# <x>
mean_x = np.trapezoid(psi * x * psi, x)

# <x^2>
mean_x2 = np.trapezoid(psi * x**2 * psi, x)

# Calculate dψ/dx
dpsi_dx = np.gradient(psi, x)

# Mean momentum <p>
mean_p = -1j * hbar * np.trapezoid(
    psi * dpsi_dx,
    x
)


# Calculate the second derivative d²ψ/dx²
d2psi_dx2 = np.gradient(np.gradient(psi, x), x)

# Mean p²
mean_p2 = -hbar**2 * np.trapezoid(
    psi * d2psi_dx2,
    x
)

# Position uncertainty
delta_x = np.sqrt(mean_x2 - mean_x**2)

# Momentum uncertainty
delta_p = np.sqrt(
    np.real(mean_p2)- np.real(mean_p)**2
)

# Uncertainty product
uncertainty_product = delta_x * delta_p

# Analytical expectation values for n = 1
n=0
mean_x_analytical = 0

mean_x2_analytical = (n + 0.5)*hbar/m*omega 

mean_p_analytical = 0

mean_p2_analytical = (n + 0.5)*m*hbar*omega

delta_x_analytical = np.sqrt(mean_x2_analytical - (mean_x_analytical**2))

delta_p_analytical = np.sqrt(mean_p2_analytical - (mean_p_analytical**2))

uncertainty_analytical = delta_x_analytical * delta_p_analytical 


# Print comparison

print("Expectation value comparison\n")

print(f"<x>   : Numerical = {np.real(mean_x):.6f}, "
      f"Analytical = {mean_x_analytical:.6f}")

print(f"<x^2> : Numerical = {mean_x2:.6f}, "
      f"Analytical = {mean_x2_analytical:.6f}")

print(f"<p>   : Numerical = {np.real(mean_p):.6e}, "
      f"Analytical = {mean_p_analytical:.6e}")

print(f"<p^2> : Numerical = {np.real(mean_p2):.6f}, "
      f"Analytical = {mean_p2_analytical:.6f}")

print("\nUncertainty comparison\n")

print(f"Delta x : Numerical = {delta_x:.6f}, "
      f"Analytical = {delta_x_analytical:.6f}")

print(f"Delta p : Numerical = {delta_p:.6f}, "
      f"Analytical = {delta_p_analytical:.6f}")

print(f"Delta x Delta p : Numerical = {uncertainty_product:.6f}, "
      f"Analytical = {uncertainty_analytical:.6f}")

print(f"hbar/2 = {hbar/2:.6f}")

# Percentage errors

error_x = abs(np.real(mean_x) - mean_x_analytical)

error_x2 = abs(mean_x2 - mean_x2_analytical) / abs(mean_x2_analytical) * 100

error_p = abs(np.real(mean_p) - mean_p_analytical)

error_p2 = abs(np.real(mean_p2) - mean_p2_analytical) / abs(mean_p2_analytical) * 100

error_delta_x = abs(delta_x - delta_x_analytical) / abs(delta_x_analytical) * 100

error_delta_p = abs(delta_p - delta_p_analytical) / abs(delta_p_analytical) * 100

error_uncertainty = abs(uncertainty_product - uncertainty_analytical) / abs(uncertainty_analytical) * 100


print("\nPercentage errors\n")

print(f"<x>       error = {error_x:.6e}")
print(f"<x^2>     error = {error_x2:.6f}%")
print(f"<p>       error = {error_p:.6e}")
print(f"<p^2>     error = {error_p2:.6f}%")
print(f"Delta x   error = {error_delta_x:.6f}%")
print(f"Delta p   error = {error_delta_p:.6f}%")
print(f"Delta x Delta p error = {error_uncertainty:.6f}%")

# Compare numerical and analytical energy levels

n_values = np.arange(0, 5)

analytical_energies = (
    (n_values + 0.5) * hbar * omega
)

print("\nEnergy comparison")

for n in range(5):

    numerical = eigenvalues[n]
    analytical = analytical_energies[n]

    error = abs(numerical - analytical) / analytical * 100

    print(
        f"n={n}: "
        f"Numerical={numerical:.6f}, "
        f"Analytical={analytical:.6f}, "
        f"Error={error:.6f}%"
    )

