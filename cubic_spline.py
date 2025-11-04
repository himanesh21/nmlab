import numpy as np
import sympy as sp


# --- Cubic Spline Interpolation Function ---
def cubic_spline_interpolation(x, y, bc_type="natural", M0=0, Mn=0):
    n = len(x)
    h = np.diff(x)

    # Step 1: Setup system for solving second derivatives (c)
    alpha = np.zeros(n)
    for i in range(1, n - 1):
        alpha[i] = (3 / h[i]) * (y[i + 1] - y[i]) - (3 / h[i - 1]) * (y[i] - y[i - 1])

    l = np.ones(n)
    mu = np.zeros(n)
    z = np.zeros(n)

    # Apply boundary conditions
    if bc_type == "natural":
        l[0] = 1
        mu[0] = 0
        z[0] = 0
        l[-1] = 1
        z[-1] = 0
    elif bc_type == "clamped":
        alpha[0] = 3 * ((y[1] - y[0]) / h[0] - M0)
        alpha[-1] = 3 * (Mn - (y[-1] - y[-2]) / h[-1])
        l[0] = 2 * h[0]
        mu[0] = 0.5
        z[0] = alpha[0] / l[0]

    for i in range(1, n - 1):
        l[i] = 2 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1]
        mu[i] = h[i] / l[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]

    c = np.zeros(n)
    b = np.zeros(n - 1)
    d = np.zeros(n - 1)

    for j in reversed(range(n - 1)):
        c[j] = z[j] - mu[j] * c[j + 1]
        b[j] = ((y[j + 1] - y[j]) / h[j]) - (h[j] * (c[j + 1] + 2 * c[j]) / 3)
        d[j] = (c[j + 1] - c[j]) / (3 * h[j])

    a = y[:-1]
    return a, b, c[:-1], d


# --- Function to print cubic spline segments ---
def print_spline_equations(x, a, b, c, d):
    xi = sp.Symbol("x")
    print("\nCubic Spline Segments:")
    for i in range(len(a)):
        dx = xi - x[i]
        spline_expr = a[i] + b[i] * dx + c[i] * dx**2 + d[i] * dx**3
        spline_expr = sp.simplify(spline_expr)
        print(f"Spline segment {i+1} on [{x[i]}, {x[i+1]}]:")
        sp.pprint(spline_expr)
        print()


# --- Main Program ---
print("=== Cubic Spline Interpolation ===")
x = [float(val) for val in input("Enter x values separated by space: ").split()]
y = [float(val) for val in input("Enter y values separated by space: ").split()]

bc_type = input("Enter boundary condition (natural/clamped): ").strip().lower()
M0 = Mn = 0
if bc_type == "clamped":
    M0 = float(input("Enter first derivative at x0 (M0): "))
    Mn = float(input("Enter first derivative at xn (Mn): "))

a, b, c, d = cubic_spline_interpolation(np.array(x), np.array(y), bc_type, M0, Mn)
print_spline_equations(x, a, b, c, d)
