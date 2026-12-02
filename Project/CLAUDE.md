# FMAN61 Optimization – Project, Alternative 1 (Gauss–Newton)

Group project (3 students: A = Sean, B = Uno, C = Vincent) in the course FMAN61 at LTH.
Python version of the project. Full spec: `Project26 - Python.pdf`.

**Deadline: 8 December 2026.** Plan the work backwards from this date.

## Rules for Claude in this repo

- **Outline only, by default.** Write skeletons: signatures, docstrings,
  descriptive comments, `# TODO:` steps, and `raise NotImplementedError`.
  **Do not write working implementations unless the user explicitly asks**
  ("implement", "finish", "write the code for ...").
- Outlines must be valid Python (check with `python -m py_compile`).
- Do not change agreed function signatures (see below) without saying so.
- AI is allowed during group work but NOT at the code demonstration.
  Every student must be able to explain every line. So: explain the theory
  behind each part, in comments and in replies. Don't assume prior theory.
- Replies: short, simple language, split into small chunks.

## The task

Fit the two-phase drug-concentration model to data by nonlinear least squares:

    phi1(x, t) = x1*exp(-x2*t)                     (2 parameters)
    phi2(x, t) = x1*exp(-x2*t) + x3*exp(-x4*t)     (4 parameters)

    r(x) = phi(x, t) - y,    f(x) = sum(r(x)**2)   -> minimize

Gauss–Newton iteration: J d = -r (least squares), x_new = x + lamb*d,
lamb from a line search.

## Requirements from the spec

- File `gauss_newton.py` (exact name) with:
  ```python
  def gauss_newton(phi, t, y, x0, tol, printout, plotout)
      -> Tuple[np.ndarray, int, int, float]   # (x, N_eval, N_iter, normg)
  ```
- `N_eval` = ALL evaluations of phi, incl. numerical differentiation and
  line search. Keep it low (graded); CPU time is secondary.
- Direction via `numpy.linalg.lstsq` (or scipy). Never `inv`, never form J^T J.
- Everything numerical (numpy/scipy). No sympy.
- No manual edits needed between test runs / starting points.
- Line search implemented and tested separately; must always return an
  acceptable lamb. Test functions from the spec:
  `F = lambda lamb: (1 - 10**a * lamb)**2` for a = ±2, ±5, ±10;
  optional: `(1e58*lamb - 1)**100` and `(1e-58*lamb - 1)**2` (0 <= F < 1).
- printout: one row per iteration: iter, x, max(abs(r)), norm(grad),
  line-search evals, lamb. plotout: data + fitted curve.
- Resolve all warnings.

Given files (from Canvas, not ours): `func_gn.py` (phi1, phi2,
get_data_json), `grad.py`, `data1.json`, `data2.json`.
Usage: `t, y = get_data_json("data1.json")`.

## Tasks for the report

- Fit phi1 and phi2 to data1 and data2, many starting points each.
- For phi2 + data2: a strategy for finding a good starting point.
- Report (4–5 pages PDF + code appendix): names, personal ID numbers,
  supervisor; minimizers in all 4 cases + max(abs(r)); motivation of
  line search and termination criteria; table + discussion of how starting
  points affect iterations, N_eval and minimizers; starting-point strategy
  for phi2; full iteration printout for phi2 + data2.

## Agreed interfaces

```python
armijo(F, F0, dF0, lamb=1.0, alpha=2.0, eps=0.2) -> (lamb, F_lamb, n_evals)
jacobian(r, x)                                    -> (J, n_evals)   # J: m x n
gradient_of_f(J, r_x)                             -> 2 * J.T @ r_x  # no evals
gauss_newton(phi, t, y, x0, tol, printout, plotout) -> (x, N_eval, N_iter, normg)
```

Conventions:
- One call `phi(x, t)` (all time points) counts as ONE evaluation.
  (To be confirmed with the supervisor; state it in the report.)
- Line search gets F(0) = f(x_k) and F'(0) = grad·d for free (already known).
- Plotting evaluations do not count in N_eval.

## Files and owners

| File | Owner | Status |
|---|---|---|
| `Sean/linesearch.py` | Sean (A) | **Complete and tested** (Armijo, overflow/NaN -> treated as too long) |
| `Sean/test_linesearch.py` | Sean (A) | Complete |
| `Sean/jacobian.py` | Sean (A) | Outline (central differences, h = eps^(1/3), 2n evals) |
| `Sean/test_jacobian.py` | Sean (A) | Outline done |
| `Uno/gauss_newton.py` | Uno (B) | Outline |
| `Uno/test_gauss_newton.py` | Uno (B) | Outline done: synthetic data with known x; zero-residual case (fast final convergence, lamb -> 1); F'(0) < 0 every iteration; bad starting points fail cleanly |
| `Vincent/run_experiments.py` | Vincent (C) | Outline: plot data (semilogy), starting-point lists (fixed seed), `smart_start_phi2` ("peeling": fit slow phase on late data via polyfit of log y, subtract, fit fast phase on early data), run all 4 cases, full printout phi2 + data2 |

Each person works in their own folder: `Sean/`, `Uno/`, `Vincent/` (plain file names,
so imports like `from linesearch import armijo` work). Given Canvas files
(`func_gn.py`, `grad.py`, `data*.json`) stay in the project root.
Run from the project root with all folders on the path, e.g.:

    PYTHONPATH=.:Sean:Uno:Vincent python3 Vincent/run_experiments.py

For the final hand-in, `gauss_newton.py` must be submitted under that exact name.

Review rule for the demo: everyone must understand ALL the code.
Each person reviews both others' parts (Sean: Uno + Vincent, Uno: Sean +
Vincent, Vincent: Sean + Uno). Authors walk through their part line by line;
reviewers must be able to explain and re-derive every line.
When helping, explain theory so all three can follow any file.
