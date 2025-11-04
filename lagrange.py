from sympy import symbols, simplify, pprint


# --- Lagrange Interpolation Function ---
def lagrange_polynomial(x_vals, y_vals):
    x = symbols("x")
    n = len(x_vals)
    polynomial = 0

    for i in range(n):
        term = y_vals[i]
        for j in range(n):
            if i != j:
                term *= (x - x_vals[j]) / (x_vals[i] - x_vals[j])
        polynomial += term

    return simplify(polynomial)


# --- Main Program ---
print("=== Lagrange Polynomial Interpolation ===")
x_vals = [float(val) for val in input("Enter x values separated by space: ").split()]
y_vals = [
    float(val)
    for val in input("Enter corresponding y values separated by space: ").split()
]

# Create polynomial
poly = lagrange_polynomial(x_vals, y_vals)
print("\nLagrange Polynomial:")
pprint(poly)

# Find f(x) at one or more points
x = symbols("x")
while True:
    x_val = input("\nEnter x to evaluate f(x) (or 'done' to finish): ")
    if x_val.lower() == "done":
        break
    x_val = float(x_val)
    f_x = poly.evalf(subs={x: x_val})
    print(f"f({x_val}) = {f_x}")
