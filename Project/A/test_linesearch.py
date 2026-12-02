"""Tests for the Armijo line search, using the functions from the project PDF."""
from linesearch import armijo

print(f"{'test':>28} {'lamb':>12} {'F(lamb)':>12} {'evals':>6}")

# Quadratics F(lamb) = (1 - 10^a * lamb)^2, minimum value 0 at lamb = 10^-a
for a in [2, -2, 5, -5, 10, -10]:
    F = lambda lamb, a=a: (1.0 - 10.0**a * lamb) ** 2
    dF0 = -2.0 * 10.0**a                      # F'(0), computed by hand
    lamb, Fl, n = armijo(F, F(0.0), dF0)
    print(f"{'quadratic a = ' + str(a):>28} {lamb:12.4e} {Fl:12.4e} {n:6d}")

# Optional hard cases (overflow / very flat)
F = lambda lamb: (1.0e58 * lamb - 1.0) ** 100
lamb, Fl, n = armijo(F, F(0.0), -100.0 * 1.0e58)
print(f"{'(1e58*lamb - 1)^100':>28} {lamb:12.4e} {Fl:12.4e} {n:6d}")

F = lambda lamb: (1.0e-58 * lamb - 1.0) ** 2
lamb, Fl, n = armijo(F, F(0.0), -2.0 * 1.0e-58)
print(f"{'(1e-58*lamb - 1)^2':>28} {lamb:12.4e} {Fl:12.4e} {n:6d}")
