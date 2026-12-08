"""Gauss-Newton method for nonlinear least squares.

We want x that minimizes  f(x) = sum_i r_i(x)^2,  r(x) = phi(x, t) - y.

Each iteration:
  1. Linearize r around x_k:   r(x_k + d) ~ r_k + J_k d
  2. Choose d to make the linear model as small as possible:
         minimize || J_k d + r_k ||^2,
     i.e. solve J_k d = -r_k in the least-squares sense.
  3. Line search: x_{k+1} = x_k + lamb * d
  4. Stop when the gradient of f is small.

One call phi(x, t) (all time points at once) counts as one evaluation.
"""
from typing import Callable, Tuple
import numpy as np
import matplotlib.pyplot as plt

from linesearch import armijo


def jacobian(r, x, r_x):
    """Central-difference Jacobian of r at x.

    r   : function, r(x) -> np.ndarray of length m
    x   : np.ndarray of length n
    r_x : r(x), already known (gives m without an extra evaluation)

    Returns (J, n_evals): J has shape (m, n), n_evals = 2*n.
    J[i, j] = d r_i / d x_j, so column j says how all residuals change
    when x_j changes.
    """
    # Central differences have truncation error ~ h^2 and rounding
    # error ~ eps/h; h = eps^(1/3) balances the two.
    h = np.finfo(float).eps ** (1 / 3)

    m = len(r_x)
    n = len(x)
    J = np.zeros((m, n))
    n_evals = 0

    for j in range(n):
        x_plus = x.copy()
        x_minus = x.copy()
        x_plus[j] = x[j] + h
        x_minus[j] = x[j] - h
        J[:, j] = (r(x_plus) - r(x_minus)) / (2 * h)
        n_evals += 2

    return J, n_evals


def gradient_of_f(J, r_x):
    """Gradient of f(x) = sum(r(x)^2) by the chain rule: 2 J^T r.
    Needs no new evaluations once J and r are known."""
    return 2 * J.T @ r_x


def gauss_newton(phi: Callable[[np.ndarray, np.ndarray], np.ndarray],
                 t: np.ndarray,
                 y: np.ndarray,
                 x0: np.ndarray,
                 tol: float,
                 printout: bool,
                 plotout: bool) -> Tuple[np.ndarray, int, int, float]:
    """Fit phi(x, t) to the data (t, y) by nonlinear least squares.

    Returns (x, N_eval, N_iter, normg):
      x      : the approximate minimizer
      N_eval : number of evaluations of phi (start value, Jacobian and
               line search included)
      N_iter : number of Gauss-Newton iterations
      normg  : norm of the gradient of f at x
    """
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)

    # Residual vector "model minus data", one entry per data point.
    r = lambda x: phi(x, t) - y

    max_iter = 200
    x = np.array(x0, dtype=float)   # copy, so the caller's x0 is unchanged
    N_eval = 0
    N_iter = 0

    # --- Starting values ---
    r_x = r(x)
    N_eval += 1
    if not np.all(np.isfinite(r_x)):
        raise ValueError(f"phi is not finite at the starting point x0 = {x0}")
    f_x = np.sum(r_x ** 2)

    if printout:
        print(f"Gauss-Newton with Armijo line search, tol = {tol:g}, "
              f"x0 = {np.array2string(x, precision=4)}")
        print(f"{'iter':>4}  {'x':<50} {'max(abs(r))':>12} "
              f"{'norm(grad)':>11} {'ls evals':>8} {'lamb':>10}")

    n_ls, lamb = 0, 0.0      # no line search yet (printed as '-')
    step = np.inf            # length of the last step in x
    while True:
        # --- 1. Derivatives at the current point ---
        J, n = jacobian(r, x, r_x)
        N_eval += n
        g = gradient_of_f(J, r_x)
        normg = np.linalg.norm(g)

        # --- 2. Printout: one row per iteration (row 0 = starting point) ---
        if printout:
            if N_iter > 0:
                ls_txt = f"{n_ls:8d} {lamb:10.4g}"
            else:
                ls_txt = f"{'-':>8} {'-':>10}"
            x_txt = " ".join(f"{xi:11.5f}" for xi in x)
            print(f"{N_iter:4d}  {x_txt:<50} {np.max(np.abs(r_x)):12.6f} "
                  f"{normg:11.4e} {ls_txt}")

        # --- 3. Stopping tests ---
        # a) Small gradient: stationary point (main test).
        if normg < tol:
            break
        # b) Tiny step relative to x: no more progress. Very strict, so it
        #    only catches failures and never stops a converging run.
        if step < 1e-10 * (1 + np.linalg.norm(x)):
            print(f"Warning: gauss_newton stopped, step in x is tiny but "
                  f"norm(grad) = {normg:.3e} >= tol = {tol}.")
            break
        # c) Safety stop.
        if N_iter >= max_iter:
            print(f"Warning: gauss_newton stopped after max_iter = {max_iter} "
                  f"iterations, norm(grad) = {normg:.3e} >= tol = {tol}.")
            break

        # --- 4. Gauss-Newton direction ---
        # Least-squares solution of J d = -r_x. lstsq (SVD based) is used
        # instead of inv() or J.T @ J, which would square the condition
        # number and increase rounding errors.
        d = np.linalg.lstsq(J, -r_x, rcond=None)[0]

        # --- 5. Line search along d ---
        # F(lamb) = f(x + lamb*d); F(0) = f_x and F'(0) = g @ d are known.
        dF0 = g @ d
        if not dF0 < 0:
            # Only if J has lost rank or we are at the minimum up to rounding.
            print(f"Warning: gauss_newton stopped, d is not a descent "
                  f"direction (F'(0) = {dF0:.3e}).")
            break

        # Store r for every trial lamb, so the residual at the accepted
        # point is known without an extra evaluation of phi.
        tried = {}

        def F(lamb):
            r_try = r(x + lamb * d)
            tried[lamb] = r_try
            return np.sum(r_try ** 2)

        lamb, f_new, n_ls = armijo(F, f_x, dF0)
        N_eval += n_ls

        # --- 6. Update ---
        x_new = x + lamb * d
        step = np.linalg.norm(x_new - x)
        x = x_new
        r_x = tried[lamb]
        f_x = f_new
        N_iter += 1

    if printout:
        print(f"Done: N_iter = {N_iter}, N_eval = {N_eval}, "
              f"norm(grad) = {normg:.3e}")

    if plotout:
        # Evaluations for plotting are not counted in N_eval.
        tt = np.linspace(t.min(), t.max(), 200)
        plt.figure()
        plt.plot(t, y, "o", label="data")
        plt.plot(tt, phi(x, tt), "-", label="fitted model")
        plt.xlabel("t")
        plt.ylabel("y")
        plt.title(f"Gauss-Newton fit, x = {np.array2string(x, precision=4)}")
        plt.legend()
        plt.grid(True)
        plt.show()

    return x, N_eval, N_iter, normg
