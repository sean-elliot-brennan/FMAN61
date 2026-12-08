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
import os
import sys
# --- Make imports work no matter how this file is run ---
# Python only looks for modules in the folder of the script you run (Uno/)
# plus installed packages. Sean's files (linesearch, jacobian, func_gn) live
# in the sibling folder Sean/, so we add that folder to Python's search list.
# If all files sit in one folder (final hand-in), this does nothing harmful.




_HERE = os.path.dirname(os.path.abspath(__file__))
for _folder in ("Sean", "Uno", "Vincent"):
    _path = os.path.join(_HERE, "..", _folder)
    if os.path.isdir(_path) and _path not in sys.path:
        sys.path.insert(0, _path)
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
    """Fit phi(x, t) to the data (t, y) by nonlinear least squares.

    Returns (x, N_eval, N_iter, normg):
      x      : the parameters we ended at
      N_eval : how many times phi was evaluated (ALL calls: start value,
               Jacobian, line search). One call phi(x, t) = one evaluation.
      N_iter : number of Gauss-Newton steps taken
      normg  : norm of the gradient of f at the returned x
    """
    t = np.asarray(t, dtype=float)
    y = np.asarray(y, dtype=float)

    # --- Bake the data into the functions (tip from the project PDF) ---
    # r(x) is the vector of errors "model minus data", one per data point.
    r = lambda x: phi(x, t) - y

    max_iter = 200          # safety limit, avoids infinite loops
    x = np.array(x0, dtype=float)   # copy, so we never change the caller's x0
    N_eval = 0
    N_iter = 0

    # --- Starting values ---
    r_x = r(x)  
    N_eval += 1
    if not np.all(np.isfinite(r_x)):
        raise ValueError(f"phi is not finite at the starting point x0 = {x0}")
    f_x = np.sum(r_x ** 2)          # reuse r_x, no extra evaluation

    if printout:
        # Header with all run info the report asks for, then the table.
        print(f"Gauss-Newton with Armijo line search, tol = {tol:g}, "
              f"x0 = {np.array2string(x, precision=4)}")
        print(f"{'iter':>4}  {'x':<50} {'max(abs(r))':>12} "
              f"{'norm(grad)':>11} {'ls evals':>8} {'lamb':>10}")

    n_ls, lamb = 0, 0.0      # nothing from a line search yet (shown as '-')
    step = np.inf            # length of the last step in x
    while True:
        # --- 1. Derivatives at the current point ---
        # J is m x n: column j = how all residuals change when x_j changes.
        J, n = jacobian(r, x, r_x)
        N_eval += n
        # grad f = 2 J^T r  (chain rule). Costs no new phi evaluations.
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

        # --- 3. Stopping tests (motivate these in the report) ---
        #  a) gradient ~ 0  -> we are at a stationary point (main test)
        if normg < tol:
            break
        #  b) the step in x was tiny (relative to the size of x) -> we are
        #     stuck, no more progress. Kept very strict (1e-10) so it only
        #     catches failures and never stops a run that is still converging.
        if step < 1e-10 * (1 + np.linalg.norm(x)):
            print(f"Warning: gauss_newton stopped, step in x is tiny but "
                  f"norm(grad) = {normg:.3e} >= tol = {tol}.")
            break
        #  c) safety stop
        if N_iter >= max_iter:
            print(f"Warning: gauss_newton stopped after max_iter = {max_iter} "
                  f"iterations, norm(grad) = {normg:.3e} >= tol = {tol}.")
            break

        # --- 4. Gauss-Newton direction ---
        # Solve J d = -r_x in the least-squares sense.
        # lstsq uses a stable factorization (SVD). We never use inv() and
        # never form J.T @ J, because that squares the condition number
        # (more rounding errors).
        d = np.linalg.lstsq(J, -r_x, rcond=None)[0]

        # --- 5. Line search along d ---
        # F(lamb) = f(x + lamb*d).  F(0) = f_x and F'(0) = g @ d are free.
        # F'(0) < 0 means d really points downhill (descent direction).
        dF0 = g @ d
        if not dF0 < 0:
            # Happens only if J lost rank or we are already at the minimum
            # up to rounding. Stop instead of crashing.
            print(f"Warning: gauss_newton stopped, d is not a descent "
                  f"direction (F'(0) = {dF0:.3e}).")
            break

        # Remember r for every lamb the line search tries. Then the residual
        # at the accepted point is already known and costs no extra phi call.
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
        r_x = tried[lamb]          # reused from the line search (free)
        f_x = f_new
        N_iter += 1

    if printout:
        print(f"Done: N_iter = {N_iter}, N_eval = {N_eval}, "
              f"norm(grad) = {normg:.3e}")

    if plotout:
        # Plotting evaluations are NOT counted in N_eval.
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
