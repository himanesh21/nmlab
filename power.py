def power_method(A, x, n, tol=1e-10, max_iter=1000):
    """
    Find the dominant eigenvalue and eigenvector using the Power Method.
    A : square matrix (list of lists)
    x : initial guess for eigenvector
    n : size of matrix
    tol : convergence tolerance
    max_iter : maximum iterations
    """
    lambda_old = 0

    for iter in range(max_iter):
        # Multiply matrix A by vector x
        y = [sum(A[i][j] * x[j] for j in range(n)) for i in range(n)]

        # Approximate eigenvalue
        lambda_new = max(abs(val) for val in y)

        # Normalize eigenvector
        x = [val / lambda_new for val in y]

        # Check convergence
        if abs(lambda_new - lambda_old) < tol:
            return lambda_new, x

        lambda_old = lambda_new

    return lambda_new, x


# --- Main Program ---
print("POWER METHOD FOR DOMINANT EIGENVALUE AND EIGENVECTOR")

n = int(input("Enter the size of the square matrix: "))

A = []
for i in range(n):
    row = list(
        map(float, input(f"Enter row {i+1} values separated by space: ").split())
    )
    A.append(row)

# Initial guess (can also let user input)
x0 = list(
    map(
        float,
        input(f"Enter initial guess vector of size {n}, separated by space: ").split(),
    )
)

eigenValue, eigenVector = power_method(A, x0, n)

print(f"\nDominant Eigenvalue: {eigenValue:.6f}")
print("Corresponding Eigenvector:")
for val in eigenVector:
    print(f"{val:.6f}")
