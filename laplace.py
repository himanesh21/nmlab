import numpy as np


def laplace_solver():
    print("=== Generalized Laplace Equation Solver ===")
    nx = int(input("Enter number of grid points in x-direction: "))
    ny = int(input("Enter number of grid points in y-direction: "))
    tol = float(input("Enter tolerance for convergence: "))
    max_iter = int(input("Enter maximum iterations: "))

    u = np.zeros((ny, nx))

    print("Enter boundary values:")
    u[0, :] = list(map(float, input(f"Top boundary (y=0) {nx} values: ").split()))
    u[-1, :] = list(map(float, input(f"Bottom boundary (y=max) {nx} values: ").split()))
    u[:, 0] = list(map(float, input(f"Left boundary (x=0) {ny} values: ").split()))
    u[:, -1] = list(map(float, input(f"Right boundary (x=max) {ny} values: ").split()))

    for it in range(max_iter):
        u_old = u.copy()
        for i in range(1, ny - 1):
            for j in range(1, nx - 1):
                u[i, j] = 0.25 * (
                    u_old[i + 1, j]
                    + u_old[i - 1, j]
                    + u_old[i, j + 1]
                    + u_old[i, j - 1]
                )
        if np.max(np.abs(u - u_old)) < tol:
            break

    print("\nSolution (Laplace Equation):")
    print(np.round(u, 4))


laplace_solver()
