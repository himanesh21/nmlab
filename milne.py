import math


# --- Function to evaluate f(x, y) ---
def f(x, y, expr):
    return eval(expr, {"x": x, "y": y, "math": math})


# --- RK4 method to generate initial points ---
def rk4_points(expr, x0, y0, h, n):
    points = [(x0, y0)]
    x, y = x0, y0
    for _ in range(n):
        k1 = h * f(x, y, expr)
        k2 = h * f(x + h / 2, y + k1 / 2, expr)
        k3 = h * f(x + h / 2, y + k2 / 2, expr)
        k4 = h * f(x + h, y + k3, expr)
        y += (k1 + 2 * k2 + 2 * k3 + k4) / 6
        x += h
        points.append((x, y))
    return points


# --- Milne's Predictor-Corrector Method with Iteration ---
def milne_method_iterative(expr, x0, y0, h, steps, tol=1e-5):
    results = []
    # Step 1: Generate first 4 points using RK4
    points = rk4_points(expr, x0, y0, h, 3)
    xs, ys = zip(*points)
    results.extend(list(zip(xs, ys)))
    fs = [f(xs[i], ys[i], expr) for i in range(4)]

    print("\nInitial values from RK4:")
    for i in range(4):
        print(f"x{i}={xs[i]:.2f}, y{i}={ys[i]:.6f}, f{i}={fs[i]:.6f}")

    # Step 2: Compute subsequent points using Milne's predictor-corrector
    for step in range(steps):
        # Predictor
        yp = ys[0] + (4 * h / 3) * (2 * fs[1] - fs[2] + 2 * fs[3])
        xp = xs[3] + h

        # Iterative corrector
        yc_old = ys[3]
        while True:
            fp = f(xp, yp, expr)
            yc_new = ys[2] + (h / 3) * (fs[2] + 4 * fs[3] + fp)
            if abs(yc_new - yc_old) < tol:
                break
            yc_old = yc_new
            yp = yc_new  # Update predictor with new corrector

        print(
            f"\nStep {step+1}: x={xp:.2f}, Predicted y={yp:.6f}, Corrected y={yc_new:.6f}"
        )

        # Update points for next iteration
        xs = xs[1:] + (xp,)
        ys = ys[1:] + (yc_new,)
        fs = [f(xs[i], ys[i], expr) for i in range(4)]
        results.append((xp, yc_new))

    return results


# --- MAIN PROGRAM ---
print("=== Milne Predictor-Corrector Method (Iterative Corrector) ===")
expr = input("Enter f(x, y) = ")
x0 = float(input("Enter initial x0: "))
y0 = float(input("Enter initial y0: "))
h = float(input("Enter step size h: "))
n_steps = int(input("Enter number of steps to compute: "))

results = milne_method_iterative(expr, x0, y0, h, n_steps)

print("\nFinal Results:")
print("x\t\ty")
for x, y in results:
    print(f"{x:.3f}\t\t{y:.6f}")
