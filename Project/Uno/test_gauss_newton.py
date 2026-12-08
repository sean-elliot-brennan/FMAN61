"""
Use SYNTHETIC data: we choose x_true ourselves, make y = phi(x_true, t),
and then we know what the answer must be.

Run it any way you like, e.g. the Run button in VS Code, or
    python3 Uno/test_gauss_newton.py      (from the project folder)
    python3 test_gauss_newton.py          (from inside Uno/)
"""
import numpy as np

import gauss_newton as gn_module   # (this also sets up the import paths)
from func_gn import phi1, phi2     # given file, lives in Sean/
from gauss_newton import gauss_newton


def test_zero_residual():
    """Noise-free data -> r(x*) = 0.

    Theory: when the residual at the solution is 0, Gauss-Newton behaves
    like Newton's method (the neglected second-derivative term is multiplied
    by r, so it vanishes). Expect: few iterations and x close to x_true.
    """
    t = np.linspace(0, 2, 21)
    x_true = np.array([3.0, 4.0, 2.0, 0.5])
    y = phi2(x_true, t)
    x0 = np.array([2.5, 3.0, 1.5, 0.8])
    x, N_eval, N_iter, normg = gauss_newton(phi2, t, y, x0, 1e-8, False, False)
    assert np.allclose(x, x_true, atol=1e-5), x
    assert normg < 1e-8, normg
    assert N_iter < 30, N_iter


def test_noisy_data():
    """Add small noise to y. Result should be near x_true, but not equal."""
    t = np.linspace(0, 2, 21)
    x_true = np.array([10.0, 2.0])
    rng = np.random.default_rng(0)
    y = phi1(x_true, t) + 0.01 * rng.standard_normal(t.size)
    tol = 1e-6
    x, N_eval, N_iter, normg = gauss_newton(phi1, t, y, np.array([1.0, 1.0]),
                                            tol, False, False)
    assert np.all(np.abs(x - x_true) < 0.1), x
    assert normg < tol, normg


def test_descent_direction():
    """F'(0) = g @ d must be < 0 at every iteration.

    Theory: d solves min ||J d + r||. Then g @ d = 2 r^T J d = -2 ||J d||^2 <= 0
    as long as J has full column rank.
    We 'spy' on armijo: swap in a wrapper that records every F'(0) it gets.
    """
    seen = []
    original = gn_module.armijo

    def spy(F, F0, dF0, *args, **kwargs):
        seen.append(dF0)
        return original(F, F0, dF0, *args, **kwargs)

    gn_module.armijo = spy
    try:
        t = np.linspace(0, 2, 21)
        y = phi2(np.array([3.0, 4.0, 2.0, 0.5]), t)
        gauss_newton(phi2, t, y, np.array([1.0, 2.0, 3.0, 4.0]), 1e-8,
                     False, False)
    finally:
        gn_module.armijo = original     # always put the real one back
    assert len(seen) > 0
    assert all(dF0 < 0 for dF0 in seen), seen


def test_counts():
    """N_eval bookkeeping: our own counter of phi calls must equal N_eval."""
    calls = [0]

    def counting_phi(x, t):
        calls[0] += 1
        return phi2(x, t)

    t = np.linspace(0, 2, 21)
    y = phi2(np.array([3.0, 4.0, 2.0, 0.5]), t)
    x, N_eval, N_iter, normg = gauss_newton(counting_phi, t, y,
                                            np.array([2.5, 3.0, 1.5, 0.8]),
                                            1e-8, False, False)
    assert calls[0] == N_eval, (calls[0], N_eval)


def test_bad_start():
    """Bad starting points must fail cleanly: return, or raise a clear error.

    x0 = (1, 1, 1, 1): x2 == x4, so columns of J are pairwise equal
    (J is rank deficient). lstsq still gives an answer; no crash allowed.
    x0 with huge rates: exp(-50 t) is ~0, so the model is nearly flat.
    """
    t = np.linspace(0, 2, 21)
    y = phi2(np.array([3.0, 4.0, 2.0, 0.5]), t)
    for x0 in (np.array([1.0, 1.0, 1.0, 1.0]),
               np.array([1e3, 50.0, 1e3, 60.0])):
        try:
            x, N_eval, N_iter, normg = gauss_newton(phi2, t, y, x0, 1e-8,
                                                    False, False)
            assert np.all(np.isfinite(x)), x
            assert N_iter <= 200
            print(f"  bad start {x0}: returned x = {x}, normg = {normg:.2e}")
        except (ValueError, RuntimeError) as error:
            print(f"  bad start {x0}: clean error: {error}")


if __name__ == "__main__":
    import warnings
    warnings.simplefilter("error")      # the spec says: resolve all warnings
    tests = [test_zero_residual, test_noisy_data, test_descent_direction,
             test_counts, test_bad_start]
    failed = 0
    for test in tests:
        try:
            test()
            print(f"PASS  {test.__name__}")
        except Exception as error:
            failed += 1
            print(f"FAIL  {test.__name__}: {type(error).__name__}: {error}")
    print(f"\n{len(tests) - failed}/{len(tests)} tests passed")
