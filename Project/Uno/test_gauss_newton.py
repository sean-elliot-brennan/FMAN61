"""PERSON B - Tests for gauss_newton (OUTLINE).

Use SYNTHETIC data: we choose x_true ourselves, make y = phi(x_true, t),
and then we know what the answer must be.
"""
import numpy as np

from Project.Sean.func_gn import phi1, phi2        # given files
from gauss_newton import gauss_newton


def test_zero_residual():
    """Noise-free data -> r(x*) = 0.

    Theory: when the residual at the solution is 0, Gauss-Newton behaves
    like Newton's method (the neglected second-derivative term is multiplied
    by r, so it vanishes). Expect: few iterations, lamb -> 1 at the end,
    and x close to x_true.
    """
    # TODO: t = np.linspace(0, 2, 21); x_true = np.array([3.0, 4.0, 2.0, 0.5])
    # TODO: y = phi2(x_true, t)
    # TODO: x, N_eval, N_iter, normg = gauss_newton(phi2, t, y, x0, 1e-8, False, False)
    #       with x0 reasonably close to x_true
    # TODO: assert np.allclose(x, x_true, atol=1e-5)
    # TODO: assert normg < 1e-8
    raise NotImplementedError


def test_noisy_data():
    """Add small noise to y. Result should be near x_true, but not equal."""
    # TODO: rng = np.random.default_rng(0); y = phi1(x_true, t) + 0.01*rng.standard_normal(t.size)
    # TODO: check x is within ~0.1 of x_true and normg < tol
    raise NotImplementedError


def test_descent_direction():
    """F'(0) = g @ d must be < 0 at every iteration.

    Theory: d solves min ||J d + r||. Then g @ d = 2 r^T J d = -2 ||J d||^2 <= 0
    as long as J has full column rank. (armijo raises ValueError otherwise.)
    """
    # TODO: run with printout=True and check no ValueError is raised
    raise NotImplementedError


def test_counts():
    """N_eval bookkeeping: per iteration = 2n (Jacobian) + line-search evals."""
    # TODO: wrap phi in a counter (a function that increments a global/list
    #       each time it is called), run gauss_newton, and compare the
    #       counter with the returned N_eval. They must match exactly.
    raise NotImplementedError


def test_bad_start():
    """Bad starting points (e.g. x2 = x4, or huge values) must fail cleanly.

    'Cleanly' = either a sensible warning/exception, or hitting max_iter with
    a message. No crash with a confusing traceback, no infinite loop.
    """
    # TODO: x0 = np.array([1, 1, 1, 1])  -> columns of J are dependent (x2 == x4)
    # TODO: x0 = np.array([1e3, 50, 1e3, 50])
    raise NotImplementedError


if __name__ == "__main__":
    # TODO: call each test, print which passed
    pass
