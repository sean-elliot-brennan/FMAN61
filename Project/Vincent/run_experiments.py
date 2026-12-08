"""PERSON C - Experiments for the report.

Runs all four cases (phi1/phi2 x data1/data2) from many starting points
and prints a table. Must run without editing anything by hand.

Models:
  phi1(x, t) = x1*exp(-x2*t)                     (2 parameters)
  phi2(x, t) = x1*exp(-x2*t) + x3*exp(-x4*t)     (4 parameters)
"""
import os
import sys
import time
import numpy as np
import matplotlib.pyplot as plt

# --- Make imports work no matter how this file is run ---
# Python only looks for modules in the folder of the script you run
# (Vincent/). The other files live in the sibling folders Sean/ and Uno/,
# so we add those folders to Python's search list.
_HERE = os.path.dirname(os.path.abspath(__file__))
for _folder in ("Sean", "Uno", "Vincent"):
    _path = os.path.join(_HERE, "..", _folder)
    if os.path.isdir(_path) and _path not in sys.path:
        sys.path.insert(0, _path)
# The data files (data1.json, data2.json) are in the project folder, so
# read them from there, whatever folder the script is started from.
os.chdir(os.path.join(_HERE, ".."))

from func_gn import get_data_json, phi1, phi2   # given files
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
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    for ax, filename in zip(axes, ("data1.json", "data2.json")):
        t, y = get_data_json(filename)
        ax.semilogy(t, y, "o")
        ax.set_title(filename)
        ax.set_xlabel("Tid")
        ax.set_ylabel("Koncentration")
        ax.grid(True)

    fig.tight_layout()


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
    points = [
        np.ones(n_params),
        np.arange(1, n_params + 1, dtype=float),
    ]
    for _ in range(n_random):
        points.append(rng.uniform(0.1, 5.0, size=n_params))
    return points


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
    # Uppskatta den långsamma termen med de sena mätpunkterna.
    late = (t >= 1.5) & (y > 0)
    slow_slope, slow_intercept = np.polyfit(t[late], np.log(y[late]), 1)
    x3 = np.exp(slow_intercept)
    x4 = -slow_slope

    # Dra av den långsamma termen och anpassa den tidiga resten.
    remainder = y - x3 * np.exp(-x4 * t)
    early = (t <= 0.5) & (remainder > 0)
    fast_slope, fast_intercept = np.polyfit(
        t[early], np.log(remainder[early]), 1
    )
    x1 = np.exp(fast_intercept)
    x2 = -fast_slope

    return np.array([x1, x2, x3, x4])


# =====================================================================
# STEP 2 - Run one case from many starting points
# =====================================================================
def run_case(phi, phi_name, data_file, x0_list):
    """Run gauss_newton from every x0 and print one row per run."""
    t, y = get_data_json(data_file)
    print(f"\n=== {phi_name} on {data_file}, tol = {TOL} ===")
    print("x0 | x* | max|r| | N_iter | N_eval | normg | tid (s)")
    for x0 in x0_list:
        start = time.perf_counter()
        try:
            x, n_eval, n_iter, normg = gauss_newton(
                phi, t, y, x0.copy(), TOL, False, False
            )
            elapsed = time.perf_counter() - start
            max_r = np.max(np.abs(phi(x, t) - y))
            print(
                f"{x0} | {x} | {max_r:.6g} | {n_iter} | {n_eval} | "
                f"{normg:.3g} | {elapsed:.3f}"
            )
        except (ValueError, FloatingPointError, np.linalg.LinAlgError) as error:
            print(f"{x0} | misslyckades: {error}")


# =====================================================================
# MAIN - everything the report needs, in one run
# =====================================================================
if __name__ == "__main__":
    plot_data()

    run_case(phi1, "phi1", "data1.json", starting_points(2))
    run_case(phi1, "phi1", "data2.json", starting_points(2))
    run_case(phi2, "phi2", "data1.json", starting_points(4))


    t, y = get_data_json("data2.json")
    phi2_data2_starts = starting_points(4)
    phi2_data2_starts.append(smart_start_phi2(t, y))
    run_case(phi2, "phi2", "data2.json", phi2_data2_starts)

    gauss_newton(phi2, t, y, phi2_data2_starts[-1].copy(), TOL, True, False)
    plt.show()
