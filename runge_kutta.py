import math


# --- Function to evaluate first-order ODE ---
def f1(x, y, expr):
    return eval(expr, {"x": x, "y": y, "math": math})


# --- Function to evaluate second-order ODE ---
def f2(x, y, yp, expr):
    return eval(expr, {"x": x, "y": y, "yp": yp, "math": math})


# --- Runge-Kutta 4th Order for first-order ODE ---
def rk4_first(expr, x0, y0, h, n_steps):
    x, y = x0, y0
    results = [(x, y)]
    for _ in range(n_steps):
        k1 = h * f1(x, y, expr)
        k2 = h * f1(x + h / 2, y + k1 / 2, expr)
        k3 = h * f1(x + h / 2, y + k2 / 2, expr)
        k4 = h * f1(x + h, y + k3, expr)
        y += (k1 + 2 * k2 + 2 * k3 + k4) / 6
        x += h
        results.append((x, y))
    return results


# --- Runge-Kutta 4th Order for second-order ODE ---
def rk4_second(expr, x0, y0, yp0, h, n_steps):
    x, y, yp = x0, y0, yp0
    results = [(x, y, yp)]
    for _ in range(n_steps):
        k1 = h * yp
        l1 = h * f2(x, y, yp, expr)

        k2 = h * (yp + l1 / 2)
        l2 = h * f2(x + h / 2, y + k1 / 2, yp + l1 / 2, expr)

        k3 = h * (yp + l2 / 2)
        l3 = h * f2(x + h / 2, y + k2 / 2, yp + l2 / 2, expr)

        k4 = h * (yp + l3)
        l4 = h * f2(x + h, y + k3, yp + l3, expr)

        y += (k1 + 2 * k2 + 2 * k3 + k4) / 6
        yp += (l1 + 2 * l2 + 2 * l3 + l4) / 6
        x += h

        results.append((x, y, yp))
    return results


# --- Main Program ---
print("=== Runge-Kutta 4th Order IVP Solver ===")
order = int(input("Enter order of ODE (1 or 2): "))

if order == 1:
    equation = input("Enter first-order ODE (y' = f(x, y)): ")
    expr = equation.split("=")[1]
    x0 = float(input("Enter initial x0: "))
    y0 = float(input("Enter initial y0: "))
    h = float(input("Enter step size h: "))
    n = int(input("Enter number of steps: "))

    points = rk4_first(expr, x0, y0, h, n)
    print("\nResults:")
    print("x\t\ty")
    for x, y in points:
        print(f"{x:.3f}\t\t{y:.6f}")

elif order == 2:
    equation = input("Enter second-order ODE (y'' = f(x, y, y')): ")
    expr = equation.split("=")[1]
    x0 = float(input("Enter initial x0: "))
    y0 = float(input("Enter initial y0: "))
    yp0 = float(input("Enter initial y'(x0): "))
    h = float(input("Enter step size h: "))
    n = int(input("Enter number of steps: "))

    points = rk4_second(expr, x0, y0, yp0, h, n)
    print("\nResults:")
    print("x\t\ty\t\ty'")
    for x, y, yp in points:
        print(f"{x:.3f}\t\t{y:.6f}\t\t{yp:.6f}")

else:
    print("Invalid order! Please enter 1 or 2.")
