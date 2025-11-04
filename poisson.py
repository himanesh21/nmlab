import numpy as np


def poisson_solver():
    print("=== Generalized Poisson Equation Solver ===")
    nx = int(input("Enter number of grid points in x-direction: "))
    ny = int(input("Enter number of grid points in y-direction: "))
    tol = float(input("Enter tolerance for convergence: "))
    max_iter = int(input("Enter maximum iterations: "))

    # Define grid and spacing
    x = np.linspace(0, 1, nx)
    y = np.linspace(0, 1, ny)
    h = float(input("Enter grid spacing h: "))

    u = np.zeros((ny, nx))

    # Input boundary conditions
    print("Enter boundary values:")
    u[0, :] = list(map(float, input(f"Top boundary (y=0) {nx} values: ").split()))
    u[-1, :] = list(map(float, input(f"Bottom boundary (y=max) {nx} values: ").split()))
    u[:, 0] = list(map(float, input(f"Left boundary (x=0) {ny} values: ").split()))
    u[:, -1] = list(map(float, input(f"Right boundary (x=max) {ny} values: ").split()))

    # Source term f(x, y)
    f_input = input(
        "Enter source term f(x, y) in Python syntax using x and y (example: -10*(x**2 + y**2 + 10)): "
    )

    f = np.zeros((ny, nx))
    for i in range(ny):
        for j in range(nx):
            f[i, j] = eval(f_input, {"x": x[j], "y": y[i], "np": np})

    for it in range(max_iter):
        u_old = u.copy()
        for i in range(1, ny - 1):
            for j in range(1, nx - 1):
                u[i, j] = 0.25 * (
                    u_old[i + 1, j]
                    + u_old[i - 1, j]
                    + u_old[i, j + 1]
                    + u_old[i, j - 1]
                    - h**2 * f[i, j]
                )
        if np.max(np.abs(u - u_old)) < tol:
            break

    print("\nSolution (Poisson Equation):")
    print(np.round(u, 4))


poisson_solver()
