import numpy as np


def solve_laplace_poisson():
    print("=== Laplace / Poisson Equation Solver using Gauss–Jacobi Method ===")

    nx = int(input("Enter number of grid points in x-direction: "))
    ny = int(input("Enter number of grid points in y-direction: "))
    h = float(input("Enter grid spacing h: "))
    tol = float(input("Enter tolerance for convergence: "))
    max_iter = int(input("Enter maximum iterations: "))

    # Initialize grid
    u = np.zeros((ny, nx))

    print("\nEnter boundary values:")
    u[0, :] = list(map(float, input(f"Top boundary (y=0) - {nx} values: ").split()))
    u[-1, :] = list(
        map(float, input(f"Bottom boundary (y=max) - {nx} values: ").split())
    )
    u[:, 0] = list(map(float, input(f"Left boundary (x=0) - {ny} values: ").split()))
    u[:, -1] = list(
        map(float, input(f"Right boundary (x=max) - {ny} values: ").split())
    )

    print("\nSelect Equation Type:")
    print("1. Laplace Equation (del²u = 0)")
    print("2. Poisson Equation (del²u = f(x, y))")
    choice = int(input("Enter choice (1 or 2): "))

    f = np.zeros((ny, nx))
    if choice == 2:
        expr = input("Enter f(x, y) (e.g., 8*x**2*y**2 or -10*(x**2 + y**2 + 10)): ")
        for i in range(ny):
            for j in range(nx):
                x = j * h
                y = i * h
                f[i, j] = eval(expr, {"x": x, "y": y, "np": np})

    # Gauss–Jacobi Iteration
    for it in range(max_iter):
        u_old = u.copy()
        for i in range(1, ny - 1):
            for j in range(1, nx - 1):
                u[i, j] = 0.25 * (
                    u_old[i + 1, j]
                    + u_old[i - 1, j]
                    + u_old[i, j + 1]
                    + u_old[i, j - 1]
                    - (h**2 * f[i, j])
                )
        if np.max(np.abs(u - u_old)) < tol:
            print(f"\nConverged in {it+1} iterations.\n")
            break

    print("Final Solution Grid:")
    print(np.round(u, 4))


solve_laplace_poisson()
