"""Armijo line search (FMAN61 project, Alternative 1)."""
import numpy as np


def _safe_eval(F, lamb):
    """Evaluate F(lamb). Overflow or NaN is returned as +inf,
    so the line search treats that step as 'too long'."""
    try:
        with np.errstate(over="ignore", invalid="ignore"):
            val = float(F(lamb))
    except OverflowError:
        return np.inf
    return val if np.isfinite(val) else np.inf


def armijo(F, F0, dF0, lamb=1.0, alpha=2.0, eps=0.2, max_steps=2000):
    """Find a step length lamb that satisfies Armijo's rule.

    F     : function of one variable, F(lamb) = f(x + lamb*d)
    F0    : F(0), passed in so we don't spend an extra evaluation
    dF0   : F'(0), must be negative (d is a descent direction)
    lamb  : first trial step (1 is natural for Gauss-Newton)
    alpha : factor for shrinking / growing the step (> 1)
    eps   : slope factor of the line T (0 < eps < 1)

    Returns (lamb, F(lamb), number of F-evaluations).
    """
    if not dF0 < 0:
        raise ValueError(f"Not a descent direction: F'(0) = {dF0}")

    T = lambda l: F0 + eps * dF0 * l   # the 'acceptance line'
    n_evals = 0

    Fl = _safe_eval(F, lamb)
    n_evals += 1

    # Condition 1 fails -> step too long: shrink until F(lamb) <= T(lamb)
    shrunk = False
    while Fl > T(lamb):
        lamb /= alpha
        Fl = _safe_eval(F, lamb)
        n_evals += 1
        shrunk = True
        if n_evals > max_steps:
            raise RuntimeError("Line search: could not find a short enough step")

    # Condition 2: if alpha*lamb is also acceptable, the step is too short: grow.
    # (After shrinking we already know alpha*lamb failed, so skip this.)
    if not shrunk:
        while True:
            F_next = _safe_eval(F, alpha * lamb)
            n_evals += 1
            if F_next <= T(alpha * lamb):
                lamb *= alpha
                Fl = F_next
            else:
                break
            if n_evals > max_steps:
                raise RuntimeError("Line search: step keeps growing (unbounded?)")

    # Safety check recommended in the project description
    if np.isnan(Fl) or Fl > F0:
        raise Exception("Bad job of the line search!")

    return lamb, Fl, n_evals
