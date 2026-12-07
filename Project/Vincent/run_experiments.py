"""PERSON C - Experiments for the report.

Runs all four cases (phi1/phi2 x data1/data2) from many starting points
and prints a table. Must run without editing anything by hand.

Models:
  phi1(x, t) = x1*exp(-x2*t)                     (2 parameters)
  phi2(x, t) = x1*exp(-x2*t) + x3*exp(-x4*t)     (4 parameters)
"""
import time
import numpy as np
import matplotlib.pyplot as plt

from Project.Sean.func_gn import get_data_json, phi1, phi2   # given files
from gauss_newton import gauss_newton           # Person B

TOL = 1e-4


# =====================================================================
# STEP 0 - Look at the data first (no algorithm needed, start today)
# =====================================================================
def plot_data():
    """Plot data1 and data2 with a log scale on the y-axis.

    Why log scale? For one exponential, log(y) = log(x1) - x2*t is a
    STRAIGHT LINE. Two phases show up as two different slopes:
    steep at the start (fast phase), flatter at the end (slow phase).
    """
    # TODO: for each file: t, y = get_data_json(name)
    # TODO: plt.semilogy(t, y, "o"); add title, labels
    pass


# =====================================================================
# STEP 1 - Starting points
# =====================================================================
def starting_points(n_params, n_random=10, seed=0):
    """A fixed list of starting points, so runs are repeatable.

    Mix of:
      * 'reasonable' points (e.g. all ones)
      * points from the PDF example, e.g. (1, 2, 3, 4)
      * random points (use a fixed seed so the report can be reproduced)
    """
    rng = np.random.default_rng(seed)
    # TODO: build and return a list of np.arrays of length n_params
    raise NotImplementedError


def smart_start_phi2(t, y):
    """STRATEGY for a good starting point for phi2 (important for the report).

    Idea to explore ('peeling'):
      1. At large t the fast term x1*exp(-x2*t) has died out, so
         y ~ x3*exp(-x4*t). Fit a straight line to log(y) on the LAST part
         of the data -> slope = -x4, intercept = log(x3).
      2. Subtract that slow term from y. What is left at small t is
         roughly x1*exp(-x2*t). Fit a line to log(leftover) on the FIRST
         part of the data -> x1, x2.
      3. Use (x1, x2, x3, x4) as the starting point for gauss_newton.
    Use np.polyfit(t_part, np.log(y_part), 1) for the straight lines.
    Watch out: log() of zero or negative values. Only use points where
    the leftover is > 0.
    Alternative idea: fit phi1 first, use it for the slow phase.
    """
    # TODO
    raise NotImplementedError


# =====================================================================
# STEP 2 - Run one case from many starting points
# =====================================================================
def run_case(phi, phi_name, data_file, x0_list):
    """Run gauss_newton from every x0 and print one row per run."""
    t, y = get_data_json(data_file)
    print(f"\n=== {phi_name} on {data_file}, tol = {TOL} ===")
    # TODO: header: x0 | x* | max|r| | N_iter | N_eval | normg | time
    for x0 in x0_list:
        # TODO: start = time.time()
        # TODO: x, N_eval, N_iter, normg = gauss_newton(phi, t, y, x0, TOL, False, False)
        # TODO: compute max(abs(phi(x, t) - y))  (outside the count)
        # TODO: print one row
        # TODO: wrap in try/except so one failing start doesn't stop the rest,
        #       and note failures (they are interesting for the report!)
        pass


# =====================================================================
# MAIN - everything the report needs, in one run
# =====================================================================
if __name__ == "__main__":
    plot_data()

    run_case(phi1, "phi1", "data1.json", starting_points(2))
    run_case(phi1, "phi1", "data2.json", starting_points(2))
    run_case(phi2, "phi2", "data1.json", starting_points(4))
    run_case(phi2, "phi2", "data2.json", starting_points(4))

    # The report's full iteration printout: phi2 + data2, smart start
    # TODO: t, y = get_data_json("data2.json")
    # TODO: x0 = smart_start_phi2(t, y)
    # TODO: gauss_newton(phi2, t, y, x0, TOL, True, True)

    plt.show()
