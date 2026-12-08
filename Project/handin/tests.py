"""Tests for the line search, the numerical Jacobian and gauss_newton.

Run:  python3 tests.py
"""
import warnings
import numpy as np

import gauss_newton as gn_module
from gauss_newton import gauss_newton, jacobian, gradient_of_f
from linesearch import armijo
from func_gn import phi1, phi2
from grad import grad_c


# =====================================================================
# Line search
# =====================================================================
def test_linesearch():
    """Armijo on the test functions from the project description.

    Quadratics F(lamb) = (1 - 10^a * lamb)^2 have minimum value 0 at
    lamb = 10^-a. The two optional functions test overflow and a very flat
    function. Every accepted lamb must give 0 <= F(lamb) < F(0) = 1.
    """
    cases = []
    for a in [2, -2, 5, -5, 10, -10]:
        F = lambda lamb, a=a: (1.0 - 10.0**a * lamb) ** 2
        cases.append((f"quadratic a = {a}", F, -2.0 * 10.0**a))
    cases.append(("(1e58*lamb - 1)^100",
                  lambda lamb: (1.0e58 * lamb - 1.0) ** 100, -100.0 * 1.0e58))
    cases.append(("(1e-58*lamb - 1)^2",
                  lambda lamb: (1.0e-58 * lamb - 1.0) ** 2, -2.0 * 1.0e-58))

    print(f"  {'test':>26} {'lamb':>12} {'F(lamb)':>12} {'evals':>6}")
    for name, F, dF0 in cases:      # dF0 = F'(0), computed by hand
        lamb, Fl, n = armijo(F, F(0.0), dF0)
        print(f"  {name:>26} {lamb:12.4e} {Fl:12.4e} {n:6d}")
        assert 0 <= Fl < 1, (name, Fl)


# =====================================================================
# Numerical Jacobian and gradient
# =====================================================================
def test_jacobian_simple():
    """Compare the numerical J with the exact J for a small r(x).

    r(x) = [x0^2, x0*x1, sin(x0)]  (m = 3 residuals, n = 2 parameters)
    Exact J = [[2*x0, 0], [x1, x0], [cos(x0), 0]]
    """
    x = np.array([2.0, 0.3])
    r = lambda x: np.array([x[0]**2, x[0]*x[1], np.sin(x[0])])
    J_exact = np.array([[2*x[0], 0], [x[1], x[0]], [np.cos(x[0]), 0]])

    J_num, n_evals = jacobian(r, x, r(x))
    assert J_num.shape == (3, 2)
    assert n_evals == 2 * len(x)
    # Central differences with h = eps^(1/3) give an error of about 1e-10.
    assert np.max(np.abs(J_num - J_exact)) < 1e-8


def test_jacobian_phi2():
    """Same check for phi2, using the hand-derived derivatives.

      d/dx1 = exp(-x2*t)          d/dx2 = -x1*t*exp(-x2*t)
      d/dx3 = exp(-x4*t)          d/dx4 = -x3*t*exp(-x4*t)
    (y is a constant, so it does not affect J.)
    """
    t = np.linspace(0, 2, 21)
    x = np.array([3.0, 4.0, 2.0, 0.5])
    r = lambda x: phi2(x, t) - np.zeros(21)

    J_exact = np.column_stack([
        np.exp(-x[1]*t),
        -x[0]*t*np.exp(-x[1]*t),
        np.exp(-x[3]*t),
        -x[2]*t*np.exp(-x[3]*t),
    ])

    J_num, n_evals = jacobian(r, x, r(x))
    assert J_num.shape == (21, 4)
    assert n_evals == 2 * len(x)
    assert np.max(np.abs(J_num - J_exact)) < 1e-8


def test_gradient():
    """gradient_of_f (2 J^T r) must agree with grad_c from grad.py."""
    h = np.finfo(float).eps ** (1 / 3)
    x = np.array([2.0, 0.3])
    r = lambda x: np.array([x[0]**2, x[0]*x[1], np.sin(x[0])])
    f = lambda x: np.sum(r(x)**2)

    J, _ = jacobian(r, x, r(x))
    assert np.max(np.abs(grad_c(f, x, h=h) - gradient_of_f(J, r(x)))) < 1e-8


# =====================================================================
# Gauss-Newton (synthetic data with known answer x_true)
# =====================================================================
def test_zero_residual():
    """Noise-free data, so r(x*) = 0.

    Then Gauss-Newton behaves like Newton's method (the neglected
    second-derivative term is multiplied by r, so it vanishes):
    few iterations and x close to x_true.
    """
    t = np.linspace(0, 2, 21)
    x_true = np.array([3.0, 4.0, 2.0, 0.5])
    y = phi2(x_true, t)
    x0 = np.array([2.5, 3.0, 1.5, 0.8])
    x, N_eval, N_iter, normg = gauss_newton(phi2, t, y, x0, 1e-8, False, False)
    assert np.allclose(x, x_true, atol=1e-5), x
    assert normg < 1e-8, normg
    assert N_iter < 30, N_iter


def test_noisy_data():
    """Small noise on y: the result is near x_true, but not equal."""
    t = np.linspace(0, 2, 21)
    x_true = np.array([10.0, 2.0])
    rng = np.random.default_rng(0)
    y = phi1(x_true, t) + 0.01 * rng.standard_normal(t.size)
    tol = 1e-6
    x, N_eval, N_iter, normg = gauss_newton(phi1, t, y, np.array([1.0, 1.0]),
                                            tol, False, False)
    assert np.all(np.abs(x - x_true) < 0.1), x
    assert normg < tol, normg


def test_descent_direction():
    """F'(0) = g @ d must be < 0 in every iteration.

    d solves min ||J d + r||, so g @ d = 2 r^T J d = -2 ||J d||^2 <= 0
    when J has full column rank. A wrapper around armijo records every
    F'(0) it receives.
    """
    seen = []
    original = gn_module.armijo

    def spy(F, F0, dF0, *args, **kwargs):
        seen.append(dF0)
        return original(F, F0, dF0, *args, **kwargs)

    gn_module.armijo = spy
    try:
        t = np.linspace(0, 2, 21)
        y = phi2(np.array([3.0, 4.0, 2.0, 0.5]), t)
        gauss_newton(phi2, t, y, np.array([1.0, 2.0, 3.0, 4.0]), 1e-8,
                     False, False)
    finally:
        gn_module.armijo = original
    assert len(seen) > 0
    assert all(dF0 < 0 for dF0 in seen), seen


def test_counts():
    """Our own count of phi calls must equal the returned N_eval."""
    calls = [0]

    def counting_phi(x, t):
        calls[0] += 1
        return phi2(x, t)

    t = np.linspace(0, 2, 21)
    y = phi2(np.array([3.0, 4.0, 2.0, 0.5]), t)
    x, N_eval, N_iter, normg = gauss_newton(counting_phi, t, y,
                                            np.array([2.5, 3.0, 1.5, 0.8]),
                                            1e-8, False, False)
    assert calls[0] == N_eval, (calls[0], N_eval)


def test_bad_start():
    """Bad starting points must end cleanly (return, or a clear error).

    x0 = (1, 1, 1, 1): x2 == x4, so the columns of J are pairwise equal
    (rank deficient); lstsq still gives an answer.
    Huge rates: exp(-50 t) is about 0, so the model is nearly flat.
    """
    t = np.linspace(0, 2, 21)
    y = phi2(np.array([3.0, 4.0, 2.0, 0.5]), t)
    for x0 in (np.array([1.0, 1.0, 1.0, 1.0]),
               np.array([1e3, 50.0, 1e3, 60.0])):
        try:
            x, N_eval, N_iter, normg = gauss_newton(phi2, t, y, x0, 1e-8,
                                                    False, False)
            assert np.all(np.isfinite(x)), x
            assert N_iter <= 200
            print(f"  bad start {x0}: returned x = {x}, normg = {normg:.2e}")
        except (ValueError, RuntimeError) as error:
            print(f"  bad start {x0}: clean error: {error}")


if __name__ == "__main__":
    warnings.simplefilter("error")      # treat every warning as an error
    tests = [test_linesearch, test_jacobian_simple, test_jacobian_phi2,
             test_gradient, test_zero_residual, test_noisy_data,
             test_descent_direction, test_counts, test_bad_start]
    failed = 0
    for test in tests:
        try:
            test()
            print(f"PASS  {test.__name__}")
        except Exception as error:
            failed += 1
            print(f"FAIL  {test.__name__}: {type(error).__name__}: {error}")
    print(f"\n{len(tests) - failed}/{len(tests)} tests passed")
