import math


# Function to evaluate f(x)
def f(x, expr):
    return eval(expr, {"x": x, "math": math})


# Two-point Gaussian Quadrature
def two_point(a, b, expr):
    x1 = -1 / math.sqrt(3)
    x2 = 1 / math.sqrt(3)
    res = ((b - a) / 2) * (
        f(((b - a) / 2) * x1 + (a + b) / 2, expr)
        + f(((b - a) / 2) * x2 + (a + b) / 2, expr)
    )
    return res


# Three-point Gaussian Quadrature
def three_point(a, b, expr):
    x = [-math.sqrt(3 / 5), 0, math.sqrt(3 / 5)]
    w = [5 / 9, 8 / 9, 5 / 9]
    res = 0
    for i in range(3):
        res += w[i] * f(((b - a) / 2) * x[i] + (a + b) / 2, expr)
    res *= (b - a) / 2
    return res


# -------- MAIN PROGRAM --------
print("=== Gaussian Quadrature Method ===")

# Input function and limits
expr = input("Enter the function f(x) (use 'math' for functions, e.g., math.sin(x)) : ")
a = float(input("Enter lower limit of integration: "))
b = float(input("Enter upper limit of integration: "))

res1 = two_point(a, b, expr)
res2 = three_point(a, b, expr)

print(f"\nValue of the integral using 2-Point Gaussian Quadrature: {res1:.6f}")
print(f"Value of the integral using 3-Point Gaussian Quadrature: {res2:.6f}")
