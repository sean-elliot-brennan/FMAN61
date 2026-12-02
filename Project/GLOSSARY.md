# Glossary – FMAN61 Project (Gauss–Newton)

Everything you need to understand the project, in simple words.
Notation: `x` = parameters, `t` = time points, `y` = measured values.

---

## 1. What the project is about

We have measurements of a drug concentration in the blood over time
(`t`, `y`). We believe the concentration follows a formula (a *model*)
with a few unknown numbers (*parameters*). The job is to find the
parameter values that make the formula match the data as well as possible.

Two models:

    phi1(x, t) = x1*exp(-x2*t)                     2 parameters, one phase
    phi2(x, t) = x1*exp(-x2*t) + x3*exp(-x4*t)     4 parameters, two phases

- `x1`, `x3`: starting size of each phase (how much drug).
- `x2`, `x4`: how fast each phase decays (large = fast).
- Two phases: e.g. the drug first spreads fast (fast term), then is
  slowly removed (slow term).

"Matching as well as possible" is made precise with **least squares**.
We solve it with the **Gauss–Newton method**, which we write ourselves
in `gauss_newton(phi, t, y, x0, tol, printout, plotout)`.

### The four cases
phi1 and phi2, each on data1 and data2 (data1: 21 points, data2: 2001
points). For each, we try many starting points and report the minimizer.

---

## 2. Optimization basics

**Objective function** `f(x)`: the number we want to make small.
Here `f(x) = sum(r(x)^2)`.

**Minimizer** `x*`: the point where `f` is smallest.

**Local vs global minimum**: local = smallest in a small neighbourhood;
global = smallest everywhere. Gauss–Newton only finds *a* local minimum,
which is why the starting point matters.

**Starting point** `x0`: the initial guess. A bad one can give
convergence to the wrong minimum, very slow convergence, or failure.

**Iteration**: one round of the method: new `x` from old `x`.
`x_{k+1} = x_k + lamb * d`.

**Convergence**: the iterates `x_k` approach a minimizer.

**Stationary point**: a point where the gradient is zero. Could be a
minimum, maximum or saddle point. We test for this to know when to stop.

---

## 3. Least squares

**Residual** `r_i(x) = phi(x, t_i) - y_i`: the error at data point `i`
(model minus measurement). `r(x)` is the vector of all `m` residuals.

**Least squares problem**: minimize `f(x) = sum(r_i^2) = ||r(x)||^2`.
Why squares? They are positive, smooth (differentiable) and punish large
errors more.

**Zero-residual problem**: data fits the model exactly, `r(x*) = 0`.
(Only happens with synthetic, noise-free data. Real data has noise.)

**`max(abs(r))`**: the largest single error. Reported in the project to
see how well the fit is at its worst point.

**Linear vs nonlinear least squares**: linear if the model is linear in
the parameters (then one solve gives the answer). Ours is nonlinear
(`x2`, `x4` sit inside `exp`), so we need an iterative method.

---

## 4. Derivatives

**Gradient** `grad f`: vector of partial derivatives of `f`. Points in
the direction where `f` increases fastest. `-grad f` is the steepest
descent direction. At a minimum, `grad f = 0`.

**Jacobian** `J`: the matrix of derivatives of the residual vector.
`J[i, j] = d r_i / d x_j`, size `m x n` (m data points, n parameters).
Column `j` shows how all residuals change when `x_j` changes.

**Gradient of f from J** (chain rule): `grad f = 2 * J^T r`.
So once we have `J` and `r`, the gradient costs nothing extra.

**Hessian**: matrix of second derivatives of `f`. Newton's method uses it.
For least squares: `Hessian = 2 J^T J + 2 * sum(r_i * Hessian(r_i))`.
Gauss–Newton drops the second term (assumed small when residuals are
small). This is the "approximation" in Gauss–Newton.

**Numerical differentiation / finite differences**: approximate a
derivative from function values, no formula needed.
- Forward: `(r(x+h) - r(x)) / h`, error ~ `h`.
- **Central**: `(r(x+h) - r(x-h)) / (2h)`, error ~ `h^2`. We use this.
It costs `2n` evaluations of `phi` for a Jacobian with `n` columns.

**Step size `h`**: too big -> truncation error (formula is inexact);
too small -> rounding error (subtracting nearly equal numbers).
For central differences the best compromise is `h ~ eps^(1/3)`.

**Machine epsilon `eps`**: smallest relative number the computer can
tell apart from 1, about `2.2e-16` in double precision.

---

## 5. The Gauss–Newton method

Each iteration:
1. **Linearize** the residuals around `x_k`: `r(x_k + d) ≈ r_k + J_k d`.
2. **Find the direction** `d` that minimizes `||J_k d + r_k||^2`.
   That is a *linear* least squares problem: solve `J d = -r` in the
   least-squares sense (more equations than unknowns, so not exactly).
3. **Line search** for a step length `lamb`.
4. **Update** `x_{k+1} = x_k + lamb * d`.

**Search direction** `d`: where we move from `x_k`.

**Step length** `lamb`: how far we move along `d`. Full step is `lamb = 1`.

**Descent direction**: `d` with `grad f . d < 0`, so `f` decreases for
small enough steps. Gauss–Newton's `d` is a descent direction when `J`
has full column rank.

**Full column rank**: the columns of `J` are linearly independent
(no parameter is redundant). If not, `J d = -r` has many solutions and
the method can behave badly. Example: phi2 with `x2 = x4`.

**Why `lstsq`, not `inv` or `J^T J`**: forming `J^T J` squares the
condition number (loses precision) and `inv` is slow and inaccurate.
`numpy.linalg.lstsq` solves the problem directly (QR/SVD).

**Condition number**: how sensitive a problem is to small errors.
Big = numerically fragile.

**Newton's method**: uses the true Hessian; converges fast near a
minimum. Gauss–Newton is "Newton without the second-derivative term".
With zero residual it behaves like Newton (fast final convergence).

**Rate of convergence**: how quickly the error shrinks.
- Linear: error shrinks by a constant factor each step.
- Quadratic: number of correct digits roughly doubles each step.

---

## 6. Line search

We have a function of one variable: `F(lamb) = f(x + lamb * d)`.
Known for free: `F(0) = f(x_k)` and `F'(0) = grad f . d` (negative).

**Why a line search**: the full step `lamb = 1` can overshoot and make
`f` bigger. We need a step that gives enough decrease.

**Exact line search**: find the best `lamb` exactly. Too expensive here
(every trial costs an evaluation of `phi`).

**Inexact line search**: accept any `lamb` that is "good enough".

**Armijo's rule** (what we use): accept `lamb` if
`F(lamb) <= F(0) + eps * F'(0) * lamb`.
The right side is a line (`T(lamb)`) with a gentler slope than the
tangent (`0 < eps < 1`). The step must end up below this line.
- Too long (`F(lamb) > T(lamb)`): divide `lamb` by `alpha`.
- Too short (`F(alpha*lamb) <= T(alpha*lamb)`, we could go further):
  multiply `lamb` by `alpha`.
Our defaults: `alpha = 2`, `eps = 0.2`.

**Backtracking**: starting from a big step and shrinking it.

**Overflow / NaN**: `exp(...)` with a huge argument gives `inf`/`nan`.
Our line search treats those as "too long" so it just shrinks the step.

---

## 7. Termination criteria (when to stop)

- **`norm(grad f) < tol`**: gradient nearly zero -> near a stationary
  point. Main test. `tol` is the tolerance we choose (e.g. `1e-4`).
- **Small step**: `norm(x_new - x_old)` tiny -> no more progress.
- **Maximum iterations**: safety stop so the loop can never run forever.

**`normg`**: the final value of `norm(grad f)`, returned by the function.

---

## 8. Counting evaluations

**`N_eval`**: total number of times we evaluate `phi`. Counts everything:
the initial residual, numerical differentiation (`2n` per Jacobian), and
every trial in the line search. Graded, so keep it low.
Convention: one call `phi(x, t)` for all time points = ONE evaluation.

**`N_iter`**: number of Gauss–Newton iterations.

Plotting evaluations do not count.

---

## 9. Starting-point strategy for phi2 + data2

**Peeling** (exponential stripping):
1. At large `t` the fast term has died out, so `y ≈ x3*exp(-x4*t)`.
2. Take `log`: `log y ≈ log(x3) - x4*t`, a straight line. Fit it on the
   late data (`np.polyfit(t, log(y), 1)`): slope `-x4`, intercept `log x3`.
3. Subtract the slow term from `y`. What remains early on is about
   `x1*exp(-x2*t)`. Fit a line to its `log` -> `x1`, `x2`.
4. Use these four numbers as `x0`.

**Semi-log plot**: `y` on a log axis. One exponential = a straight line;
two phases = two different slopes.

---

## 10. Python / numpy terms used in the project

| Term | Meaning |
|---|---|
| `np.ndarray` | numpy array (vector/matrix) |
| `np.linalg.lstsq(J, b)` | least-squares solution of `J d = b` |
| `np.linalg.norm` | length of a vector |
| `@` | matrix multiplication (`J.T @ r`) |
| `lambda` | small unnamed function, e.g. `F = lambda lamb: f(x + lamb*d)` |
| `np.polyfit(t, v, 1)` | fit a straight line |
| `np.finfo(float).eps` | machine epsilon |
| `np.errstate` | silence overflow warnings on purpose |
| `semilogy` | plot with log y-axis |

---

## 11. Quick summary of symbols

| Symbol | Meaning |
|---|---|
| `m` | number of data points |
| `n` | number of parameters (2 or 4) |
| `x` | parameter vector (length `n`) |
| `r(x)` | residual vector (length `m`) |
| `f(x)` | `sum(r^2)`, the objective |
| `J` | Jacobian, `m x n` |
| `g` | gradient of `f` (`2 J^T r`) |
| `d` | search direction |
| `lamb` | step length |
| `F(lamb)` | `f(x + lamb*d)`, line-search function |
| `tol` | tolerance for stopping |
