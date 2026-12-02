"""PERSON A - Test of the numerical Jacobian (OUTLINE).

Idea: pick a residual function where we can compute J by hand,
then check that the numerical J matches it.
"""
import numpy as np

from jacobian import jacobian, gradient_of_f


def test_jacobian_simple():
    """Compare numerical J with the exact J for a small known r(x)."""
    # r(x) = [x0^2, x0*x1, sin(x1)]  (m = 3 residuals, n = 2 parameters)
    # Exact J = [[2*x0, 0     ],
    #            [x1,   x0    ],
    #            [0,    cos(x1)]]
    # TODO: define r and a test point x (e.g. np.array([1.5, 0.7]))
    # TODO: J_exact = np.array([...])
    # TODO: J_num, n_evals = jacobian(r, x)
    # TODO: check J_num.shape == (3, 2)
    # TODO: check n_evals == 2 * len(x)
    # TODO: check np.max(np.abs(J_num - J_exact)) < 1e-8
    #       (central differences with h = eps^(1/3) give error ~ 1e-10)
    raise NotImplementedError


def test_jacobian_phi2():
    """Same check for the real model, using the hand-derived derivatives.

    phi2 = x1*exp(-x2*t) + x3*exp(-x4*t), so
      d/dx1 = exp(-x2*t)          d/dx2 = -x1*t*exp(-x2*t)
      d/dx3 = exp(-x4*t)          d/dx4 = -x3*t*exp(-x4*t)
    (y is a constant, so it does not affect J.)
    """
    # TODO: t = np.linspace(0, 2, 21); x = np.array([3.0, 4.0, 2.0, 0.5])
    # TODO: r = lambda x: phi2(x, t) - y_dummy
    # TODO: build J_exact column by column, compare with jacobian(r, x)
    raise NotImplementedError


def test_gradient():
    """gradient_of_f must equal 2 * J^T r (and use no evaluations)."""
    # TODO: use the simple r above, compare with grad.py applied to
    #       f(x) = np.sum(r(x)**2)   (agreement ~ 1e-8)
    raise NotImplementedError


if __name__ == "__main__":
    # TODO: call each test, print "OK" or the error size
    pass
