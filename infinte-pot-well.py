import numpy as np
import matplotlib.pyplot as plt

# Physical parameters
hbar = 1.0
m = 1.0
L = 1.0

# Numerical grid
N = 500
x = np.linspace(0, L, N)

dx = x[1] - x[0]

print("Grid points:", N)
print("Grid spacing:", dx)

# Interior grid points
x_interior = x[1:-1]
N_interior = len(x_interior)

# Hamiltonian matrix
H = np.zeros((N_interior, N_interior))

factor = hbar**2 / (2 * m * dx**2)

for i in range(N_interior):
    H[i, i] = 2 * factor

    if i > 0:
        H[i, i - 1] = -factor

    if i < N_interior - 1:
        H[i, i + 1] = -factor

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
    print(f"E{n+1} =", eigenvalues[n])

# Analytical energy levels
n_values = np.arange(1, 6)

analytical_energies = (
    n_values**2 * np.pi**2 * hbar**2
    / (2 * m * L**2)
)

print("\nComparison of energy levels:")

for i in range(5):
    numerical = eigenvalues[i]
    analytical = analytical_energies[i]

    error = abs(numerical - analytical) / analytical * 100

    print(
        f"n={i+1}: "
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
plt.title("Numerical Wavefunctions: Infinite Square Well")
plt.legend()
plt.grid()
plt.show()

# Compare numerical and analytical wavefunctions

plt.figure(figsize=(8, 5))

for n in range(1, 4):

    # Get the already calculated numerical wavefunction
    psi_numerical = numerical_wavefunctions[n-1]

    # Analytical wavefunction
    psi_analytical = np.sqrt(2/L) * np.sin(n * np.pi * x / L)

    # Match the sign
    if np.sum(psi_numerical * psi_analytical) < 0:
        psi_numerical = -psi_numerical

    plt.plot(x, psi_numerical, label=f"Numerical n={n}")
    plt.plot(x, psi_analytical, "--", label=f"Analytical n={n}")

plt.xlabel("x")
plt.ylabel("Wavefunction ψ(x)")
plt.title("Numerical vs Analytical Wavefunctions")
plt.legend()
plt.grid()
plt.show()


# Energy Error
N_values = [50, 100, 200, 500, 1000]

errors = []

for N_test in N_values:

    x_test = np.linspace(0, L, N_test)
    dx_test = x_test[1] - x_test[0]

    N_interior = N_test - 2

    H_test = np.zeros((N_interior, N_interior))

    factor_test = hbar**2 / (2 * m * dx_test**2)

    for i in range(N_interior):

        H_test[i, i] = 2 * factor_test

        if i > 0:
            H_test[i, i-1] = -factor_test

        if i < N_interior - 1:
            H_test[i, i+1] = -factor_test

    eigenvalues_test = np.linalg.eigvalsh(H_test)

    numerical_energy = eigenvalues_test[0]

    analytical_energy = np.pi**2 * hbar**2 / (2 * m * L**2)

    error = abs(numerical_energy - analytical_energy) / analytical_energy * 100

    errors.append(error)

    print(
        f"N = {N_test}, "
        f"Energy = {numerical_energy:.6f}, "
        f"Error = {error:.6f}%"
    )

plt.figure(figsize=(7, 5))

plt.loglog(N_values, errors, "o-", label="Numerical error")

plt.xlabel("Number of grid points N")
plt.ylabel("Energy error (%)")
plt.title("Convergence of Numerical Ground-State Energy")

plt.grid(True, which="both")
plt.legend()
plt.show()

# calculating uncertainity of x and p

# Choose the quantum state
n = 1

psi = numerical_wavefunctions[n-1]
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

mean_x_analytical = L / 2

mean_x2_analytical = L**2*(1/3 - 1/(2 * np.pi**2)) 

mean_p_analytical = 0

mean_p2_analytical = hbar**2 * np.pi**2 / L**2

delta_x_analytical = np.sqrt(mean_x2_analytical - (mean_x_analytical**2))

delta_p_analytical = np.sqrt(mean_p2_analytical - (mean_p_analytical**2))

uncertainty_analytical = delta_x_analytical * delta_p_analytical 


# Print comparison

print("Expectation value comparison\n")

print(f"<x>   : Numerical = {mean_x:.6f}, "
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

error_x = abs(mean_x - mean_x_analytical) / abs(mean_x_analytical) * 100

error_x2 = abs(mean_x2 - mean_x2_analytical) / abs(mean_x2_analytical) * 100

error_p = abs(np.real(mean_p) - mean_p_analytical)

error_p2 = abs(np.real(mean_p2) - mean_p2_analytical) / abs(mean_p2_analytical) * 100

error_delta_x = abs(delta_x - delta_x_analytical) / abs(delta_x_analytical) * 100

error_delta_p = abs(delta_p - delta_p_analytical) / abs(delta_p_analytical) * 100

error_uncertainty = abs(uncertainty_product - uncertainty_analytical) / abs(uncertainty_analytical) * 100


print("\nPercentage errors\n")

print(f"<x>       error = {error_x:.6e}%")
print(f"<x^2>     error = {error_x2:.6f}%")
print(f"<p>       absolute error = {error_p:.6e}")
print(f"<p^2>     error = {error_p2:.6f}%")
print(f"Delta x   error = {error_delta_x:.6f}%")
print(f"Delta p   error = {error_delta_p:.6f}%")
print(f"Delta x Delta p error = {error_uncertainty:.6f}%")

