"""PERSON A - Numerical Jacobian of the residual vector r(x).

Background
----------
r(x) = phi(x, t) - y is a VECTOR (one residual per data point, m of them).
x has n parameters (2 for phi1, 4 for phi2).

The Jacobian J is an m x n matrix:
    J[i, j] = d r_i / d x_j
Column j says how ALL residuals change when we nudge parameter x_j.

Counting evaluations
--------------------
One call phi(x, t) gives the model at all m time points at once.
We count that as ONE evaluation of phi. (Check this convention with
the supervisor and state it in the report.)
"""
import numpy as np


def jacobian(r, x, r_x):
    """Central-difference Jacobian of r at x.

    r : function, r(x) -> np.ndarray of length m
    x : np.ndarray of length n

    Returns (J, n_evals)
        J       : np.ndarray, shape (m, n)
        n_evals : number of r-evaluations used (should be 2*n)
    """
    # Step length: same choice as in grad.py, h = eps^(1/3).
    # (Central differences have error ~ h^2, rounding error ~ eps/h,
    #  and h = eps^(1/3) balances the two.)
    h = np.finfo(float).eps ** (1 / 3)

    # TODO: evaluate r once to find m, OR pass m in to save an evaluation

    # TODO: J = np.zeros((m, n))
    m =  len(r_x)
    n = len(x)
    J = np.zeros((m, n))

    n_evals = 0
    
    for j in range(n):
        x_plus = x.copy()
        x_minus = x.copy()

        # TODO: x_plus  = copy of x with x[j] + h
        x_plus[j] = x[j] + h
        # TODO: x_minus = copy of x with x[j] - h
        #       (use x.copy(), otherwise you change x itself!)
        x_minus[j] = x[j] - h

        # TODO: J[:, j] = (r(x_plus) - r(x_minus)) / (2*h)

        J[:, j] = (r(x_plus) - r(x_minus)) / (2*h)
        # TODO: n_evals += 2

        n_evals += 2

    return J, n_evals


def gradient_of_f(J, r_x):
    """Gradient of f(x) = sum(r(x)^2), WITHOUT any new evaluations.

    Chain rule:  grad f = 2 * J^T r
    So once we have J and r at the current point, the gradient is free.
    """
    # TODO: return 2 * J.T @ r_x
    return 2 * J.T @ r_x


# ---------------------------------------------------------------------
# Test idea (put in test_jacobian.py):
#   Use a residual where you know J by hand, e.g.
#       r(x) = np.array([x[0]**2, x[0]*x[1], np.sin(x[1])])
#   Exact J = [[2*x0, 0], [x1, x0], [0, cos(x1)]]
#   Check that np.max(np.abs(J_num - J_exact)) is around 1e-10.
# ---------------------------------------------------------------------
