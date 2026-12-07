"""PERSON A - Test of the numerical Jacobian (OUTLINE).

Idea: pick a residual function where we can compute J by hand,
then check that the numerical J matches it.
"""
import numpy as np

from jacobian import jacobian, gradient_of_f
from func_gn import phi2
from grad import grad_c


def test_jacobian_simple():
    """Compare numerical J with the exact J for a small known r(x)."""
    # r(x) = [x0^2, x0*x1, sin(x1)]  (m = 3 residuals, n = 2 parameters)
    # Exact J = [[2*x0, 0     ],
    #            [x1,   x0    ],
    #            [0,    cos(x1)]]
    # TODO: define r and a test point x (e.g. np.array([1.5, 0.7]))
    x = np.array([2.0,0.3])
    r = lambda x: np.array([x[0]**2, x[0]*x[1], np.sin(x[0])])
    # TODO: J_exact = np.array([...])
    J_exact = lambda x: np.array([[2*x[0], 0],[x[1],x[0]],[np.cos(x[0]),0]])
    # TODO: J_num, n_evals = jacobian(r, x)
    J_num, n_evals = jacobian(r, x, r(x))
    # TODO: check J_num.shape == (3, 2)

    print(J_num.shape == (3,2))
    # TODO: check n_evals == 2 * len(x)
    print(n_evals == 2*len(x))

    # TODO: check np.max(np.abs(J_num - J_exact)) < 1e-8
    #       (central differences with h = eps^(1/3) give error ~ 1e-10)
    print(np.max(np.abs(J_num - J_exact(x))) < 1e-8)


def test_jacobian_phi2():
    """Same check for the real model, using the hand-derived derivatives.

    phi2 = x1*exp(-x2*t) + x3*exp(-x4*t), so
      d/dx1 = exp(-x2*t)          d/dx2 = -x1*t*exp(-x2*t)
      d/dx3 = exp(-x4*t)          d/dx4 = -x3*t*exp(-x4*t)
    (y is a constant, so it does not affect J.)
    """

    t = np.linspace(0,2,21)
    x = np.array([3.0, 4.0, 2.0, 0.5])
    y_dummy = np.zeros(21)

    r = lambda x: phi2(x,t) - y_dummy

    col1 = np.exp(-x[1]*t)
    col2 = x[0]*-t*np.exp(-t*x[1])
    col3 = np.exp(-x[3]*t)
    col4 = x[2]*-t*np.exp(-t*x[3])

    J_exact = np.column_stack([col1, col2, col3, col4])

    J_pred, n_evals = jacobian(r,x, r(x))

    print(J_pred.shape == (21,4))
    print(n_evals == 2*len(x))
    print(np.max(np.abs(J_pred - J_exact)) < 1e-8)

    return 

def test_gradient():
    """gradient_of_f must equal 2 * J^T r (and use no evaluations)."""
    # TODO: use the simple r above, compare with grad.py applied to
    #       f(x) = np.sum(r(x)**2)   (agreement ~ 1e-8)

    h = np.finfo(float).eps ** (1/3)
    x = np.array([2.0,0.3])
    r = lambda x: np.array([x[0]**2, x[0]*x[1], np.sin(x[0])])
    f = lambda x: np.sum(r(x)**2)
    J_pred, n_evals = jacobian(r,x,r(x))
    J_exact = lambda x: np.array([[2*x[0], 0],[x[1],x[0]],[np.cos(x[0]),0]])
    g_ref = grad_c(f,x, h=h)
    g_mine = gradient_of_f(J_pred, r(x))

    print(f"{np.max(np.abs(g_ref - g_mine)) < 1e-8}")


if __name__ == "__main__":
    test_jacobian_simple()
    test_jacobian_phi2()
    test_gradient()
