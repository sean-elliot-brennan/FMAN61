"""PERSON B - The Gauss-Newton method.

Background
----------
We want x that minimizes  f(x) = sum_i r_i(x)^2,  r(x) = phi(x, t) - y.

Each iteration:
  1. Linearize r around x_k:   r(x_k + d) ~ r_k + J_k d
  2. Choose d to make that linear version as small as possible:
         minimize || J_k d + r_k ||^2
     i.e. solve J_k d = -r_k in the least-squares sense.
  3. Line search: x_{k+1} = x_k + lamb * d
  4. Stop when we are close enough to a minimum.
"""
from typing import Callable, Tuple
import time
import numpy as np
import matplotlib.pyplot as plt

from linesearch import armijo                  # Person A (done)
from jacobian import jacobian, gradient_of_f   # Person A


def gauss_newton(phi: Callable[[np.ndarray, np.ndarray], np.ndarray],
                 t: np.ndarray,
                 y: np.ndarray,
                 x0: np.ndarray,
                 tol: float,
                 printout: bool,
                 plotout: bool) -> Tuple[np.ndarray, int, int, float]:
    """Returns (x, N_eval, N_iter, normg)."""

    # --- Bake the data into the functions (tip from the project PDF) ---
    r = lambda x: phi(x, t) - y
    f = lambda x: np.sum(r(x) ** 2)

    max_iter = 200          # safety limit, avoids infinite loops
    x = np.array(x0, dtype=float)
    N_eval = 0
    N_iter = 0

    # --- Starting values ---
    # TODO: r_x = r(x); N_eval += 1
    # TODO: f_x = np.sum(r_x**2)   (reuse r_x, no extra evaluation)

    # TODO: if printout: print the table header
    #   iter | x | max(abs(r)) | norm(grad) | ls fun evals | lamb

    while N_iter < max_iter:
        # --- 1. Derivatives at the current point ---
        # TODO: J, n = jacobian(r, x); N_eval += n
        # TODO: g = gradient_of_f(J, r_x); normg = np.linalg.norm(g)

        # --- 2. Stopping test (see "Termination" below) ---
        # TODO: if normg < tol: break

        # --- 3. Gauss-Newton direction ---
        # Solve J d = -r_x in the least-squares sense.
        # Do NOT use inv() and do NOT form J.T @ J (worse rounding).
        # TODO: d = np.linalg.lstsq(J, -r_x, rcond=None)[0]

        # --- 4. Line search along d ---
        # F(lamb) = f(x + lamb*d)
        # F(0)  = f_x                (already known, free)
        # F'(0) = g @ d              (already known, free)
        # F'(0) < 0 means d really is a descent direction. Good to check!
        # TODO: F = lambda lamb: f(x + lamb * d)
        # TODO: lamb, f_new, n_ls = armijo(F, f_x, g @ d)
        # TODO: N_eval += n_ls

        # --- 5. Update ---
        # TODO: x_old = x; x = x + lamb * d
        # TODO: r_x = r(x); N_eval += 1
        #       (or return r from the line search to save this evaluation)
        # TODO: f_x = np.sum(r_x**2)
        # TODO: N_iter += 1

        # --- 6. Printout ---
        # TODO: if printout: print one row with f-strings, e.g.
        #   print(f"{N_iter:4d} {np.array2string(x, precision=4)} "
        #         f"{np.max(np.abs(r_x)):10.4f} {normg:10.4f} {n_ls:5d} {lamb:8.4f}")

        # --- Second stopping test: tiny step in x ---
        # TODO: if np.linalg.norm(x - x_old) < tol * (1 + np.linalg.norm(x)): break
        pass
        break  # remove when the loop is filled in

    # --- Termination: what to motivate in the report ---
    #  * norm(grad f) < tol       -> close to a stationary point (main test)
    #  * small change in x        -> no more progress
    #  * N_iter == max_iter       -> safety stop, print a warning

    if plotout:
        # TODO: plot the data (t, y) as dots, and the fitted curve
        #       phi(x, tt) on a fine grid tt = np.linspace(t.min(), t.max(), 200)
        #       NOTE: plotting evaluations should NOT count in N_eval
        pass

    raise NotImplementedError("Person B: fill in gauss_newton()")
    # return x, N_eval, N_iter, normg
