"""Experiments for the report.

Runs all four cases (phi1/phi2 x data1/data2) from many starting points
and prints one table row per run. No manual edits are needed between runs.

Models:
  phi1(x, t) = x1*exp(-x2*t)                     (2 parameters)
  phi2(x, t) = x1*exp(-x2*t) + x3*exp(-x4*t)     (4 parameters)
"""
import os
import time
import numpy as np
import matplotlib.pyplot as plt

from func_gn import get_data_json, phi1, phi2
from gauss_newton import gauss_newton

TOL = 1e-4

# Read data1.json / data2.json from this folder, wherever we start from.
os.chdir(os.path.dirname(os.path.abspath(__file__)))


def plot_data():
    """Plot data1 and data2 with a log scale on the y-axis.

    For one exponential, log(y) = log(x1) - x2*t is a straight line. Two
    phases show up as two slopes: steep at the start, flatter at the end.
    """
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    for ax, filename in zip(axes, ("data1.json", "data2.json")):
        t, y = get_data_json(filename)
        ax.semilogy(t, y, "o")
        ax.set_title(filename)
        ax.set_xlabel("t")
        ax.set_ylabel("concentration")
        ax.grid(True)

    fig.tight_layout()


def starting_points(n_params, n_random=10, seed=0):
    """A fixed list of starting points, so runs are repeatable.

    (1, ..., 1), (1, 2, ..., n) and n_random uniform random points in
    [0.1, 5]^n. A fixed seed makes the table in the report reproducible.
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
    """Starting point for phi2 by 'peeling' (method of residuals).

      1. At large t the fast term x1*exp(-x2*t) has died out, so
         y ~ x3*exp(-x4*t). A straight-line fit of log(y) for t >= 1.5
         gives slope -x4 and intercept log(x3).
      2. Subtract the slow term. For t <= 0.5 the remainder is roughly
         x1*exp(-x2*t); a line fit of its logarithm gives x1 and x2.
    Only points with positive values are used, since log needs y > 0.
    """
    # Slow phase from the late data points.
    late = (t >= 1.5) & (y > 0)
    slow_slope, slow_intercept = np.polyfit(t[late], np.log(y[late]), 1)
    x3 = np.exp(slow_intercept)
    x4 = -slow_slope

    # Subtract the slow phase and fit the early remainder.
    remainder = y - x3 * np.exp(-x4 * t)
    early = (t <= 0.5) & (remainder > 0)
    fast_slope, fast_intercept = np.polyfit(
        t[early], np.log(remainder[early]), 1
    )
    x1 = np.exp(fast_intercept)
    x2 = -fast_slope

    return np.array([x1, x2, x3, x4])


def run_case(phi, phi_name, data_file, x0_list):
    """Run gauss_newton from every x0 and print one row per run."""
    t, y = get_data_json(data_file)
    print(f"\n=== {phi_name} on {data_file}, tol = {TOL} ===")
    print("x0 | x* | max|r| | N_iter | N_eval | normg | time (s)")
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
            print(f"{x0} | failed: {error}")


if __name__ == "__main__":
    plot_data()

    run_case(phi1, "phi1", "data1.json", starting_points(2))
    run_case(phi1, "phi1", "data2.json", starting_points(2))
    run_case(phi2, "phi2", "data1.json", starting_points(4))

    t, y = get_data_json("data2.json")
    phi2_data2_starts = starting_points(4)
    phi2_data2_starts.append(smart_start_phi2(t, y))
    run_case(phi2, "phi2", "data2.json", phi2_data2_starts)

    # Full iteration printout for the report (phi2, data2, peeling start).
    gauss_newton(phi2, t, y, phi2_data2_starts[-1].copy(), TOL, True, False)
    plt.show()
