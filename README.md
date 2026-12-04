# rlppinv — Linear Programming via Regularized Least Squares

**Linear Programming via Regularized Least Squares (LPPinv)** is a two-step estimation method that reformulates linear programs as structured least-squares problems. It is based on the [Convex Least Squares Programming (CLSP)](https://github.com/econcz/rclsp "Convex Least Squares Programming") framework (R package [rclsp](https://cran.r-project.org/package=rclsp)).

LPPinv solves linear inequality, equality and bound constraints in two steps: (1) a pseudoinverse projection of a canonical constraint system, with the bounds on the variables and the signs of the inequality slacks enforced by bounded-variable least squares; (2) a convex-programming correction that selects, among the equally well-fitting solutions, the one closest to the pseudoinverse estimate in a Lasso, Ridge or Elastic Net sense.

LPPinv is intended for **underdetermined**, **ill-posed** and **infeasible** linear problems. An LP solver optimizes the objective `c` over the feasible set (and returns no solution if the constraints are infeasible); LPPinv fits the constraint rows and uses its norm criterion to select a solution. If the constraints are feasible (within the numerical rank of `A`; see [Limitations](#limitations)), LPPinv returns a feasible point (for the default α = 1, the one of minimum norm); if they are not, it returns the least-squares compromise between the constraint rows.

The objective `c` is accepted for compatibility with the Python package (and `scipy.optimize.linprog`) but is **not optimized**: LPPinv is not an LP solver (see [Example 1](#1-lppinv-vs-an-lp-solver), [LPPinv versus an LP Solver](#lppinv-versus-an-lp-solver) and [Limitations](#limitations)).

Version 3.1.0 of rlppinv implements the methodology of version 5.1.0 of the Python package [pylppinv](https://github.com/econcz/pylppinv) (based on pyclsp 5.1.0) on top of rclsp 3.1.0; the [R-specific differences](#r-specific-differences) are listed below. All calculations use double precision. Changes between versions are listed in [NEWS.md](NEWS.md).

## Contents

- [Installation](#installation)
- [How LPPinv Works](#how-lppinv-works): [The Canonical Form](#the-canonical-form), [Soft Rows and Hard Bounds](#soft-rows-and-hard-bounds), [The Estimator](#the-estimator), [LPPinv versus an LP Solver](#lppinv-versus-an-lp-solver)
- [Quick Example](#quick-example)
- [Examples](#examples):
  [1. LPPinv vs. an LP Solver](#1-lppinv-vs-an-lp-solver),
  [2. Infeasible Constraints](#2-infeasible-constraints-soft-rows),
  [3. Bounds and Slack Signs](#3-bounds-and-slack-signs),
  [4. Step 2 and α](#4-step-2-and-α),
  [5. Reading the Results](#5-reading-the-results)
- [User Reference](#user-reference)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Limitations](#limitations)
- [R-Specific Differences](#r-specific-differences)
- [What's New in 3.1.0](#whats-new-in-310) · [What's New in 3.0.0](#whats-new-in-300)
- [Citing](#citing)
- [Acknowledgements](#acknowledgements) · [Bibliography](#bibliography) · [License](#license)

## Installation

```r
install.packages("rlppinv")
```

The package requires R ≥ 4.3 and depends on [rclsp](https://cran.r-project.org/package=rclsp) ≥ 3.1.0 (installed automatically, together with [CVXR](https://cran.r-project.org/package=CVXR) and its solvers OSQP, CLARABEL and HiGHS).

## How LPPinv Works

### The Canonical Form

`lppinv()` accepts the constraints of a linear program: `A_ub` %*% x ≤ `b_ub`, `A_eq` %*% x = `b_eq` and `bounds` on x. Each inequality row receives a slack variable s ≥ 0, and the constraints are written as one linear system in the canonical form of CLSP:

```text
A z = b,      A = [ A_ub  I ]      z = [ x ]      b = [ b_ub ]
                  [ A_eq  0 ]          [ s ]          [ b_eq ]

lb ≤ x ≤ ub   (bounds, x ≥ 0 by default),      s ≥ 0   (slack_sign = TRUE)
```

In the notation of rclsp, LPPinv solves a general problem (`problem = "general"`, i.e. neither AP (TM) nor CMLS (RP)) with `C` = [`A_ub`; `A_eq`], `S` = [I; 0] (S_ii = +1 encodes "≤"), no model rows (`M`), `bounds` on x and `slack_sign = TRUE`. x is returned as `model$x` and s as `model$y`.

- **Infinite right-hand sides.** Rows with `b_ub` = `Inf` impose no restriction and are dropped together with their slacks; `b_ub` = `-Inf` (no x satisfies the row) and an infinite `b_eq` signal an `lppinvError`.
- **Native bounds.** Since version 3.0.0, the bounds and the signs of the slacks are passed to rclsp and enforced exactly in both steps. Earlier versions appended the bounds as additional constraint rows and replaced out-of-bound values by `replace_value` afterwards.

### Soft Rows and Hard Bounds

The rows of `A` are fitted *in least squares*, as in rclsp. If the constraints are feasible within the numerical rank of `A`, they are met (up to the numerical tolerance); if they are infeasible, they are traded off against each other as soft least-squares rows. An individual row can still be met exactly: for the rows x₁ = 0, x₁ = 2 and x₂ = 3, the fit is (1, 3), which meets the third row; with equal weights in [Example 2](#2-infeasible-constraints-soft-rows), neither row is met.

An inequality row is free on its feasible side (its slack s ≥ 0 absorbs the difference) and a least-squares row on its infeasible side (s = 0); an equality row is a least-squares row. Only the bounds on x and the signs of the slacks are exact (hard) restrictions, enforced in both steps; a hard-constraint mode is not implemented.

### The Estimator

LPPinv fits the canonical system with the two steps of CLSP; the [rclsp README](https://github.com/econcz/rclsp "Convex Least Squares Programming") documents the algorithm in detail.

```text
Step 1:  zhat ∈ argmin ‖b − A_k z‖₂   subject to   lb ≤ x ≤ ub,   s ≥ 0
Step 2:  z*   = argmin (1 − α)‖z − zhat0‖₁ + α‖z − zhat0‖₂²
                subject to   A_k z = w*,   lb ≤ x ≤ ub,   s ≥ 0
```

- **Step 1** computes the unbounded estimate zhat0 = `A`_k⁺`b` (`model$zhat0`) from one SVD of `A`, where `A`_k is `A` with the singular values below the cutoff `rcond` set to zero. It then solves the bounded least-squares problem by bounded-variable least squares (Lawson–Hanson, Stark–Parker), verified by the full KKT conditions, with a bounded least-squares fallback solved by CVXR (`model$zhat`, `model$status$step1`).
- **Step 2** (if `final = TRUE`, the default) keeps the fitted vector w* = `A`_k·zhat fixed and selects, among the equally well-fitting solutions, the one closest to the anchor zhat0. All α attain the same residual ρ. The solution is verified (`model$status$final`); if the solver fails, z = zhat is returned with a warning.
- **α.** For α = 1 (Ridge, the default) and the default `Z` = I, z* is the minimum-norm point (x, s), i.e. the point with the smallest ‖x‖² + ‖s‖² among all bounded least-squares solutions: for feasible constraints, the feasible point of minimum norm. For α = 0 (Lasso) and 0 < α < 1 (Elastic Net), z* minimizes the L1 or mixed distance to zhat0 ([Example 4](#4-step-2-and-α)).
- **ρ.** ρ = ‖`b` − `A`_k·zhat‖₂ (`model$rho`; `NULL` with `final = FALSE`) measures the infeasibility of the constraint system *retained by the cutoff* `rcond`: ρ = 0 if the constraints are feasible within the numerical rank of `A`, and ρ > 0 otherwise. Feasibility of the original equations can be lost to this truncation (see *Numerical rank* in [Limitations](#limitations)).
- **`residual`.** `model$residual` = ‖`b` − `A`z‖₂ is the residual norm of the returned z on the original rows; it equals ρ (up to solver accuracy) unless singular values were discarded; a fallback to zhat has the same fitted vector w*.
- **Working set.** The components of z (x followed by s) in the final working set of Step 1, i.e. fixed at a bound by the active-set method, are reported in `model$fixed`. This is not the set of binding bounds: with `A_eq` = I₂, `b_eq` = (2, 1) and bounds (0, 2), the fit is x = (2, 1) with no component fixed, although x₁ is at its upper bound.

### LPPinv versus an LP Solver

An LP solver optimizes the objective `c` over the feasible set: an underdetermined LP can have a unique optimum, or none if the objective is unbounded on the feasible set, and the solver returns no solution if the constraints are infeasible.

LPPinv does not optimize `c` (it is accepted for API parity only): it fits the constraint rows by least squares and uses its norm criterion to select a solution, i.e. the minimum-norm point for α = 1 or the point closest to the anchor zhat0 in the L1/L2 sense for α < 1.

For constraints feasible within the numerical rank of `A`, the result is a feasible point, generally not an optimal one ([Example 1](#1-lppinv-vs-an-lp-solver)); for infeasible constraints, it is the least-squares compromise between the rows ([Soft Rows and Hard Bounds](#soft-rows-and-hard-bounds)). LPPinv is therefore no substitute for an LP solver when the objective matters; it is useful when a regularized point of an underdetermined, ill-posed or infeasible linear system is sought.

## Quick Example

Each example below is self-contained; the output shown was produced by running it with rlppinv 3.1.0 and rclsp 3.1.0 (R 4.5.3, CVXR 1.9.3, S7 1.0.0, macOS arm64; the last digits of solver-dependent values may differ across platforms and solver versions). The random numbers of R differ from those of numpy, so the random examples do not reproduce the numbers of the pylppinv README.

```r
library(rlppinv)

# LPRLS/QPRLS, based on an underdetermined problem with x >= 0

set.seed(123456789)

# sample (dataset): underdetermined LP/QP matrices and right-hand sides
# that may be inconsistent with them
A_ub   <- matrix(rnorm(50 * 500), nrow = 50L)
A_eq   <- matrix(rnorm(25 * 500), nrow = 25L)
b_ub   <- rnorm(50)
b_eq   <- rnorm(25)
model  <- lppinv(
              A_ub = A_ub, A_eq = A_eq, b_ub = b_ub, b_eq = b_eq,
              non_negative = TRUE,      # x >= 0 (default)
              r = 1L,                   # a solution without refinement
              alpha = 1.0               # unique, minimum-norm (alpha = 1)
          )

# results
x      <- as.numeric(model$x)
s      <- as.numeric(model$y)          # slacks of the A_ub rows
cat("status:", model$status$step1, "/", model$status$final, "\n")
cat("x hat: min =", round(min(x), 4), " max =", round(max(x), 4),
    " zeros =", sum(x == 0), "of", length(x), "\n")
cat("slacks: min =", round(min(s), 4), "\n")
cat(sprintf("rho = %.1e  residual = %.1e\n", model$rho, model$residual))
cat(sprintf("max(A_ub %%*%% x - b_ub) = %.1e\n", max(A_ub %*% x - b_ub)))
cat(sprintf("max|A_eq %%*%% x - b_eq| = %.1e\n",
            max(abs(A_eq %*% x - b_eq))))

print(summary(model))
```

Output:

```text
status: converged / optimal 
x hat: min = 0  max = 0.1372  zeros = 253 of 500 
slacks: min = 0 
rho = 5.2e-15  residual = 6.7e-15
max(A_ub %*% x - b_ub) = 1.6e-15
max|A_eq %*% x - b_eq| = 2.4e-15
Estimator Configuration:
  Generalized inverse:   Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               TRUE
  Regularization (α):           1.0000
  Bounds (x):                 [0, Inf]
  Slack sign (S ≥ 0):             TRUE
  Column scaling:                FALSE
  Fixed variables:                 322

Numerical Stability:
  kappaC:                       2.1332
  kappaB:                       1.0000
  kappaA:                       2.1332
  rank:                             75

Goodness of Fit:
  r2_partial:                      NaN
  nrmse:                     7.639e-16
  nrmse_partial:                   NaN
  z_lower:        min= 0.000e+00  max=    0.1372  mean=    0.0158  sd=    0.0240
  z_upper:        min= 0.000e+00  max=    0.1372  mean=    0.0158  sd=    0.0240
  x_lower:        min= 0.000e+00  max=    0.1372  mean=    0.0171  sd=    0.0247
  x_upper:        min= 0.000e+00  max=    0.1372  mean=    0.0171  sd=    0.0247
  y_lower:        min= 0.000e+00  max=    0.0115  mean=    0.0031  sd=    0.0035
  y_upper:        min= 0.000e+00  max=    0.0115  mean=    0.0031  sd=    0.0035
```

The constraints are feasible (ρ ≈ 0): the estimate satisfies `A_ub` %*% x ≤ `b_ub` and `A_eq` %*% x = `b_eq` up to rounding, with x ≥ 0 and s ≥ 0 enforced exactly. Among the feasible points, Step 2 (α = 1) returns the one with the smallest ‖x‖² + ‖s‖². *Fixed variables* counts the components of z = (x, s) in the final working set of Step 1 (see *Working set* in [The Estimator](#the-estimator)), which need not coincide with the zeros of the final x.

The goodness-of-fit statistics of the summary refer to the constraint rows (there are no model rows, so `r2_partial` and `nrmse_partial` are `NaN`).

## Examples

### 1. LPPinv vs. an LP Solver

```r
library(rlppinv)

# LP: maximize x1 + 2 x2 subject to x1 + x2 <= 4, x1 - x2 <= 1,
# x1 + 3 x2 <= 9, x >= 0

c      <- c(-1, -2)                    # an LP solver minimizes c'x
A_ub   <- rbind(c(1,  1),
                c(1, -1),
                c(1,  3))
b_ub   <- c(4, 1, 9)
x_lp   <- CVXR::Variable(2)            # the LP optimum (a vertex)
lp     <- CVXR::Problem(CVXR::Minimize(sum(c * x_lp)),
                        list(A_ub %*% x_lp <= b_ub, x_lp >= 0))
invisible(CVXR::psolve(lp, solver = "HIGHS"))
x_lp   <- as.numeric(CVXR::value(x_lp))
# c is accepted, but not used
model  <- lppinv(c = c, A_ub = A_ub, b_ub = b_ub)

# results
cat("LP:     x =", round(x_lp, 4), "  c'x =", round(sum(c * x_lp), 4), "\n")
cat("lppinv: x =", round(as.numeric(model$x), 4),
    "  c'x =", round(sum(c * model$x), 4), "\n")
cat("slacks s = b_ub - A_ub %*% x:", round(as.numeric(model$y), 4), "\n")
cat(sprintf("rho = %.1e  status: %s\n", model$rho, model$status$final))
```

Output:

```text
LP:     x = 1.5 2.5   c'x = -6.5 
lppinv: x = 2 2   c'x = -6 
slacks s = b_ub - A_ub %*% x: 0 1 1 
rho = 2.2e-16  status: optimal
```

The LP solver (HiGHS via CVXR, which is installed with rclsp) returns the optimum of the LP, the vertex (1.5, 2.5). LPPinv ignores `c` and returns the feasible point with the smallest ‖x‖² + ‖s‖², x = (2, 2): it lies on the first constraint (s₁ = 0) but is not a vertex, so it is a feasible, but not an optimal, solution of the LP.

- **ρ and status.** Look first at ρ (`model$rho`) and `model$status`: ρ ≈ 0 means that the constraints are met (within the numerical rank of `A`, see [The Estimator](#the-estimator)), and *"optimal"* means that Step 2 was solved and verified.
- **Slacks.** The slacks of the inequality rows are returned in `model$y`.

LPPinv is therefore no substitute for an LP solver when the objective matters; it is useful when a regularized point of an underdetermined, ill-posed or infeasible linear system is sought (see [LPPinv versus an LP Solver](#lppinv-versus-an-lp-solver)).

### 2. Infeasible Constraints: Soft Rows

```r
library(rlppinv)

# Infeasible constraints: x1 + x2 <= 1 and x1 + x2 = 3, x >= 0

A_ub   <- matrix(c(1, 1), 1L)
b_ub   <- 1
A_eq   <- matrix(c(1, 1), 1L)
b_eq   <- 3
for (weight in c(1, 1e3)) {            # weight of the equality row
  model <- lppinv(A_ub = A_ub, b_ub = b_ub,
                  A_eq = weight * A_eq, b_eq = weight * b_eq)
  x     <- as.numeric(model$x)
  cat(sprintf("weight = %g: x = [%s], x1 + x2 = %.4f, s = %.4f\n", weight,
              paste(round(x, 4), collapse = " "), sum(x), model$y[1, 1]))
  cat(sprintf(paste0(
    "  rho = %.4f, residual = %.4f, step1 = %s, final = %s, ",
    "kappaA = %.1f\n"), model$rho, model$residual,
    model$status$step1, model$status$final, model$kappaA))
}
```

Output:

```text
weight = 1: x = [1 1], x1 + x2 = 2.0000, s = 0.0000
  rho = 1.4142, residual = 1.4142, step1 = converged, final = optimal, kappaA = 3.2
weight = 1000: x = [1.5 1.5], x1 + x2 = 3.0000, s = 0.0000
  rho = 2.0000, residual = 2.0000, step1 = converged, final = optimal, kappaA = 1414.2
```

No x satisfies both rows. With equal weights, both rows are least-squares rows on their violated sides (s = 0), and the estimate is the compromise x1 + x2 = 2 with ρ = √2, which meets neither row.

Neither row is a hard constraint: scaling a row (and its right-hand side) by a large weight makes it nearly binding (here, the equality), at the cost of a larger κ(`A`); this is a penalty approach, and ρ then refers to the weighted system.

### 3. Bounds and Slack Signs

```r
library(rlppinv)

# Bounds and slack signs: x1 + x2 + x3 <= 2, x1 - x3 = 0.5, x2 = 2.5
# (infeasible for x >= 0)

A_ub   <- matrix(c(1, 1, 1), 1L)
b_ub   <- 2
A_eq   <- rbind(c(1, 0, -1),
                c(0, 1,  0))
b_eq   <- c(0.5, 2.5)
cases  <- list("x >= 0 (default)      " = list(),
               "x2 <= 2, x3 = 0.25    " =
                 list(bounds = list(c(0, NA), c(0, 2), c(0.25, 0.25))),
               "x >= 0, free slack    " = list(slack_sign = FALSE),
               "x unbounded, s >= 0   " = list(non_negative = FALSE))
for (label in names(cases)) {
  model <- do.call(lppinv, c(list(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq,
                                  b_eq = b_eq), cases[[label]]))
  x     <- as.numeric(model$x)
  cat(sprintf("%s: x = [%s], s = %7.4f, rho = %.4f\n", label,
              paste(sprintf("%.4f", x), collapse = " "), model$y[1, 1],
              model$rho))
  cat(sprintf("%24sA_ub %%*%% x = %.4f, A_eq %%*%% x = [%s]\n", "",
              A_ub %*% x,
              paste(sprintf("%.4f", A_eq %*% x), collapse = " ")))
}
```

Output:

```text
x >= 0 (default)      : x = [0.1667 2.1667 0.0000], s =  0.0000, rho = 0.5774
                        A_ub %*% x = 2.3333, A_eq %*% x = [0.1667 2.1667]
x2 <= 2, x3 = 0.25    : x = [0.2500 2.0000 0.2500], s =  0.0000, rho = 0.8660
                        A_ub %*% x = 2.5000, A_eq %*% x = [0.0000 2.0000]
x >= 0, free slack    : x = [0.5000 2.5000 0.0000], s = -1.0000, rho = 0.0000
                        A_ub %*% x = 3.0000, A_eq %*% x = [0.5000 2.5000]
x unbounded, s >= 0   : x = [-0.0000 2.5000 -0.5000], s =  0.0000, rho = 0.0000
                        A_ub %*% x = 2.0000, A_eq %*% x = [0.5000 2.5000]
```

With x ≥ 0, the three rows cannot all be met (x2 = 2.5 and x1 ≥ 0.5 exceed the sum of 2), and the misfit is shared by the rows (ρ > 0). The bounds are always met exactly: an upper bound x2 ≤ 2 and a fixed value x3 = 0.25 (lo = hi) restrict the solution further and increase ρ.

With `slack_sign = FALSE`, the slack of the inequality row is free (s < 0), so the row imposes no restriction and the equalities are met exactly. Without the default non-negativity (`non_negative = FALSE`), the constraints are feasible with x3 < 0 (the printed −0.0000 is a rounded zero).

### 4. Step 2 and α

```r
library(rlppinv)

# Step 2: alpha selects among the equally well-fitting solutions (x >= 0,
# inconsistent rows); x = vec(X) row by row, X 3 x 3: row sums
# [1, 10, 10] and column sums [1, 10, 11] (21 vs 22), trace(X) <= 5

A_eq   <- rbind(kronecker(diag(3), matrix(1, 1L, 3L)),  # row sums
                kronecker(matrix(1, 1L, 3L), diag(3)))  # column sums
b_eq   <- c(1, 10, 10, 1, 10, 11)
A_ub   <- matrix(as.numeric(diag(3)), 1L)               # trace
b_ub   <- 5
# Lasso, Elastic Net, Ridge
for (alpha in c(0, 0.5, 1)) {
  model <- lppinv(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq, b_eq = b_eq,
                  alpha = alpha)
  cat(sprintf(
    "alpha = %.1f: rho = %.4f, residual = %.4f, solver = %s, final = %s\n",
    alpha, model$rho, model$residual, model$status$solver,
    model$status$final))
  print(round(matrix(model$x, 3L, byrow = TRUE), 4))
}
cat("trace slack s =", round(model$y[1, 1], 4), "\n")
tryCatch(lppinv(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq, b_eq = b_eq,
                alpha = c(0, 1)),
         lppinvError = function(e)
           cat("lppinvError:", conditionMessage(e), "\n"))
```

Output:

```text
alpha = 0.0: rho = 0.4082, residual = 0.4082, solver = CLARABEL, final = optimal
       [,1]   [,2]   [,3]
[1,] 0.0000 0.4920 0.6747
[2,] 0.4142 2.2969 7.4556
[3,] 0.4191 7.0444 2.7031
alpha = 0.5: rho = 0.4082, residual = 0.4082, solver = CLARABEL, final = optimal
       [,1]   [,2]   [,3]
[1,] 0.0000 0.4167 0.7500
[2,] 0.4167 2.3333 7.4167
[3,] 0.4167 7.0833 2.6667
alpha = 1.0: rho = 0.4082, residual = 0.4082, solver = OSQP, final = optimal
       [,1]   [,2]   [,3]
[1,] 0.0000 0.4167 0.7500
[2,] 0.4167 2.3333 7.4167
[3,] 0.4167 7.0833 2.6667
trace slack s = 0 
lppinvError: alpha must be a single value in [0, 1]; selection by NRMSE was removed in 5.0.0. 
```

The row and column sums are inconsistent, so the smallest achievable residual under x ≥ 0 and trace(X) ≤ 5 is ρ = 0.4082, attained for every α (`residual` = `rho`).

α only selects among these solutions by their L1 and/or L2 distance to the unbounded anchor `zhat0`. For α = 0, this problem has many minimizers with the same L1 distance (15.3889, which the Elastic Net and Ridge solutions also attain), and the solver returns one of them: the printed Lasso table is one possible solution and can differ between rclsp versions, solvers and platforms, while ρ and the L1 distance do not (rclsp 3.1.0 returns the Lasso table of the pylppinv 5.1.0 README; rclsp 3.0.0 returned another table with the same L1 distance).

α must be a single value in [0, 1]: vectors of candidates, which were evaluated by NRMSE before version 3.0.0, signal an `lppinvError` (the message refers to version 5.0.0 of the Python packages, which corresponds to rlppinv 3.0.0).

### 5. Reading the Results

```r
library(rlppinv)

# Reading the results: status, Step 1 vs Step 2, summary and a bootstrap
# t-test

set.seed(123456789)
A_ub   <- abs(matrix(rnorm(10 * 40), nrow = 10L))  # A_ub x >= 0 if x >= 0
b_ub   <- runif(10, 1, 2)
A_eq   <- matrix(rnorm(5 * 40), nrow = 5L)
b_eq   <- as.numeric(A_eq %*% runif(40))           # consistent with x >= 0
b_ub[1] <- -1                                      # infeasible first row
model  <- lppinv(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq, b_eq = b_eq)

# results
for (key in names(model$status)) {
  val  <- model$status[[key]]
  cat(sprintf("%-12s:", key),
      if (is.null(val)) "NULL" else format(val), "\n")
}
cat(sprintf("rho = %.6f  residual = %.6f\n", model$rho, model$residual))
cat(sprintf("||zhat|| (Step 1) = %.6f  ||z|| (Step 2) = %.6f\n",
            sqrt(sum(model$zhat^2)), sqrt(sum(model$z^2))))
cat(sprintf("violation of the first row: %.6f\n",
            sum(A_ub[1, ] * model$x) - b_ub[1]))

print(summary(model))

cat("  Bootstrap t-test:\n")
tt     <- rclsp::ttest(model, sample_size = 30L, seed = 123456789L)
for (kw in names(tt)) cat(sprintf("    %s: %.6f\n", kw, tt[[kw]]))
```

Output:

```text
step1       : converged 
rho         : bvls 
final       : optimal 
solver      : OSQP 
retry       : NULL 
polish      : TRUE 
tol_v       : 0.0001077093 
kkt_error   : 1.156271e-14 
scale       : FALSE 
bound_error : 0 
eq_error    : 3.376612e-16 
rho = 6.462330  residual = 6.462330
||zhat|| (Step 1) = 1.423098  ||z|| (Step 2) = 1.423098
violation of the first row: 2.340572
Estimator Configuration:
  Generalized inverse:   Moore-Penrose
  Iterations (r):                    1
  Tolerance:                 1.490e-08
  Final correction:               TRUE
  Regularization (α):           1.0000
  Bounds (x):                 [0, Inf]
  Slack sign (S ≥ 0):             TRUE
  Column scaling:                FALSE
  Fixed variables:                  43

Numerical Stability:
  kappaC:                       8.1652
  kappaB:                       1.0000
  kappaA:                       8.1652
  rank:                             15

Goodness of Fit:
  r2_partial:                      NaN
  nrmse:                        0.8276
  nrmse_partial:                   NaN
  z_lower:        min=   -3.9517  max= 0.000e+00  mean=   -0.2768  sd=    0.8665
  z_upper:        min= 0.000e+00  max=    5.7164  mean=    0.4004  sd=    1.2535
  x_lower:        min=   -3.9517  max= 0.000e+00  mean=   -0.2978  sd=    0.9249
  x_upper:        min= 0.000e+00  max=    5.7164  mean=    0.4308  sd=    1.3379
  y_lower:        min=   -1.9269  max= 0.000e+00  mean=   -0.1927  sd=    0.6093
  y_upper:        min= 0.000e+00  max=    2.7873  mean=    0.2787  sd=    0.8814
  Bootstrap t-test:
    p_one_left: 0.451252
    p_one_right: 0.548748
    p_two_sided: 0.902504
    nrmse: 0.827590
    mean_null: 0.831498
    std_null: 0.173210
    failures: 0.000000
```

`status` reports the outcome of the bounded first step (`step1`), the source of w* (`rho`), the outcome and solver of the second step (`final`, `solver`, `retry`, `polish`), the bound tolerance of the verification (`tol_v`; every equality row is also checked in its own terms, see the rclsp README), the achieved errors (`kkt_error`, `bound_error`, `eq_error`) and `scale`; it is the reliable way to check a fit programmatically. Here Step 1 converged, Step 2 was solved and verified, and the bounds hold exactly (`bound_error` = 0); the equal norms show that Step 2 leaves the Step 1 estimate unchanged here.

Since `A_ub` %*% x ≥ 0 for x ≥ 0, the first row (≤ −1) cannot be met; it is violated in least squares, while the other rows are traded off against it, and ρ > 0. *Fixed variables* in the summary counts the components of z = (x, s) in the final working set of Step 1. The bootstrap t-test compares the observed NRMSE with the mean of NRMSE values from resampled residuals; see the rclsp README for its interpretation.

## User Reference

For comprehensive information on the estimator's capabilities, advanced configuration options and implementation details, please refer to the [rclsp package](https://github.com/econcz/rclsp "Convex Least Squares Programming"), on which LPPinv is based, and to `?lppinv`.

To ensure cross-platform reproducibility, all CLSP implementations use a modified condition number function based on singular values, with a relative cutoff equal to `cond_tolerance * the largest singular value`.

```r
lppinv(c = NULL, A_ub = NULL, b_ub = NULL, A_eq = NULL, b_eq = NULL, ...,
       non_negative = TRUE, bounds = NULL, replace_value = NA_real_,
       tolerance = sqrt(.Machine$double.eps), cond_tolerance = NULL,
       slack_sign = TRUE)
```

**LPPinv Arguments:**

`c` : *numeric vector* of length *p*, optional<br>
Objective function coefficients. Accepted for API parity with pylppinv (and `scipy.optimize.linprog`); not used by CLSP (the objective is not optimized).

`A_ub` : *numeric matrix* of size *i* × *p*, optional<br>
Matrix for inequality constraints `A_ub %*% x <= b_ub`. Each row receives a slack variable s_i (S_ii = +1). A vector is read as a single row, a list as a list of rows.

`b_ub` : *numeric vector* of length *i*, optional<br>
Right-hand side vector for inequality constraints. Rows with `Inf` impose no restriction and are dropped; `-Inf` signals an `lppinvError` (no x satisfies `A_ub[i, ] %*% x <= -Inf`); `NA` and `NaN` signal a `clspError`.

`A_eq` : *numeric matrix* of size *j* × *p*, optional<br>
Matrix for equality constraints `A_eq %*% x = b_eq`. A vector is read as a single row, a list as a list of rows.

`b_eq` : *numeric vector* of length *j*, optional<br>
Right-hand side vector for equality constraints. ±`Inf` signals an `lppinvError`; `NA` and `NaN` signal a `clspError`.

`...` : named arguments passed to `rclsp::clsp()` (see below). The arguments after `...` must be named in full (R does not match them partially).

`non_negative` : *logical*, default = `TRUE`<br>
If `TRUE`, a missing (`NA`) lower bound is replaced by 0, and negative bounds signal an `lppinvError`. If `FALSE`, no default nonnegativity is applied.

`bounds` : `NULL`, `c(low, high)`, a *list* of pairs or a *p* × 2 *matrix*, optional<br>
Bounds on the variables, passed to `rclsp::clsp()` as `bounds` and enforced exactly in both steps (bounded-variable least squares in Step 1, constraints in Step 2):

- a single pair `c(low, high)` (or `list(low, high)`, or a 1 × 2 matrix) is applied to all variables; a list of pairs or a matrix gives one pair per variable (or a single pair);
- `NA` (`NULL` inside a list pair) denotes a missing side: a missing lower bound becomes 0 if `non_negative = TRUE`, a missing upper bound is unbounded;
- ±`Inf` denotes an unbounded side; a `-Inf` lower bound (or any negative bound) requires `non_negative = FALSE`;
- low = high fixes a variable; low ≤ high is required;
- a number too large for a double (e.g. `1e400`) is already read by R as `Inf`, i.e. an unbounded side (pylppinv 5.1.0 rejects the integer `10**400`, which has no float value: "bounds must be numbers within the float range.").

If `NULL`, the bounds default to `c(0, NA)` for each variable (non-negativity) or, with `non_negative = FALSE`, to no bounds. Empty lists (`list()`), zero-length numeric vectors (`numeric(0)`) and zero-row matrices signal an `lppinvError`, even with `non_negative = FALSE`; use `NULL` for default bounds.

`replace_value` : *numeric*, `NA` or `NULL`, default = `NA_real_`<br>
Final replacement value for any cell of the returned `model$x` that violates the specified bounds by more than the given tolerance. Since version 3.0.0, the bounds are enforced exactly by CLSP, so this is only a safeguard (`model$status$bound_error` reports the largest bound violation, 0 in practice). If `NULL`, no cell is replaced (as in rtmpinv).

`tolerance` : *numeric*, default = `sqrt(.Machine$double.eps)`<br>
Tolerance of CLSP (passed as `tolerance`: the bound and KKT tolerances of the bounded first step and the bound tolerance of the second-step verification, tol_v = sqrt(`tolerance`) · s_u, where s_u = ‖zhat‖_∞ (else ‖zhat0‖_∞) is the scale of the unknowns) and of the bounds in `replace_value`. `NULL` is the default.

`cond_tolerance` : *numeric* or `NULL`, default = `NULL`<br>
Singular-value cutoff for the custom condition number function. If `NULL`, the implementation uses an internal relative cutoff of `1e-14`.

`slack_sign` : *logical*, default = `TRUE`<br>
If `TRUE`, the slacks of the inequality rows must be ≥ 0 (rclsp's `slack_sign`), so that each row `A_ub[i, ] %*% x <= b_ub[i]` is free on its feasible side and a least-squares row on its infeasible side. If `FALSE`, the slacks are free and the inequality rows impose no restriction (Example 3).

Please note that either `A_ub` and `b_ub` or `A_eq` and `b_eq` must be provided.

**CLSP Arguments** (passed via `...` to `rclsp::clsp()`; see the rclsp README):<br>
`r` : *integer*, default = `1`<br>
Number of refinement iterations. Since LPPinv has no model rows (`M`), the refinement has no effect (`model$r` = 1).

`Z` : *numeric matrix* or `NULL`, default = `NULL`<br>
A symmetric idempotent matrix (projector) on z = (x, s) for the Bott–Duffin inverse, of size (p + i) × (p + i) (after dropping the rows with `b_ub` = `Inf`). With bounds or signed slacks, `Z` must be diagonal (0/1), and the coordinates excluded by `Z` must admit 0.

`rcond` : *numeric* or *logical*, default = `FALSE`<br>
Relative cutoff on the singular values of `A`·`Z`, which defines `A`_k (used in both steps). `FALSE`: sqrt(max(dim(`A`)) · eps); `TRUE`: `tolerance`; a number: the given cutoff. A discarded singular value is treated as an exact zero.

`iteration_limit` : *integer*, default = `50`<br>
Maximum number of passes of the bounded first step, after which the CVXR fallback is used.

`final` : *logical*, default = `TRUE`<br>
If `TRUE`, the second step is solved: z minimizes a weighted L1/L2 norm around the unbounded first-step estimate `zhat0` subject to `A`_k`z` = w* and to the bounds and slack signs, where w* = `A`_k`zhat` is the fitted vector of the bounded least-squares problem of the first step. If `FALSE`, `z` = `zhat`.

`alpha` : *numeric* or `NULL`, default = `NULL`<br>
Regularization parameter (weight) in the final convex program, a single value in [0, 1]:

- `α = 0`: Lasso (L1 norm);
- `α = 1`: Tikhonov regularization/Ridge (L2 norm);
- `0 < α < 1`: Elastic Net, whose effect depends on the units of x (see the limitations of rclsp).

If `NULL`, α = 1: the solution is then unique and, for `Z` = I, the minimum-norm point (x, s) among the bounded least-squares solutions. A vector of length > 1 or a list signals an `lppinvError` (the selection by NRMSE was removed in version 3.0.0, since all α attain the same residual); `NA`, `NaN`, `Inf`, non-numeric and out-of-range values signal a `clspError`.

`scale` : *logical*, default = `FALSE`<br>
If `TRUE`, the columns of `A`·`Z` are equilibrated in both steps (the minimum-norm selection is then made in the scaled variables). Requires a diagonal (0/1) `Z`.

`solver`, other arguments : optional<br>
CVXR solver (default: CLARABEL for α = 0, OSQP for α = 1 with a CLARABEL retry, CLARABEL for 0 < α < 1) and solver options for the second step, e.g. `solver = "CLARABEL"` or `eps_abs = 1e-12`.

The arguments `problem`, `C`, `S` and `M` are ignored, since LPPinv builds the canonical form itself; `b` cannot be passed, since it partially matches `b_ub` and `b_eq` (R signals an error).

**Value:**
An object of class `"clsp"` (see `?rclsp::clsp` and the rclsp README for all fields and methods). Selected fields:

`model$x`             : *numeric matrix*<br>
*p* × 1 vector of the variables x.

`model$y`             : *numeric matrix*<br>
vector of the slacks s of the inequality rows (s = `b_ub` − `A_ub` %*% x up to the misfit of the rows; 0 × 1 without `A_ub`).

`model$z`, `model$zhat`, `model$zhat0` : *numeric matrix*<br>
final solution z = (x, s), first-step (bounded least-squares) estimate and unbounded first-step estimate `A`_k⁺`b` (the anchor of the second step).

`model$A`, `model$b`  : *numeric matrix*<br>
canonical matrix [`A_ub` | I; `A_eq` | 0] and right-hand side [`b_ub`; `b_eq`] (without the dropped rows).

`model$x_lb`, `model$x_ub`, `model$bounds`, `model$slack_sign` : *numeric*, *matrix*, *logical*<br>
bounds on x as applied (`-Inf`/`Inf` if unbounded), as passed to CLSP (a *p* × 2 matrix, `NA` = unbounded side), and the sign restriction of the slacks.

`model$rho`, `model$residual` : *numeric*<br>
smallest residual norm ‖`b` − w*‖₂ under the bounds (0 if the constraints are feasible within the numerical rank of `A`, i.e. on the system retained by the cutoff `rcond`; the original constraints can be feasible with ρ > 0, see Limitations; `NULL` if `final` is `FALSE`) and residual norm ‖`b` − `A``z`‖₂ of the returned z on the original rows (equal to ρ up to solver accuracy unless singular values were discarded).

`model$status`        : *named list*<br>
statuses of the last solve: the outcome of the bounded first step (`step1`), the source of w* (`rho`), the outcome and solver of the second step (`final`, `solver`, `retry`, `polish`), the bound tolerance of the verification (`tol_v`; every equality row is also checked in its own terms, see the rclsp README), the achieved errors (`kkt_error`, `bound_error`, `eq_error`) and `scale` (Example 5).

`model$fixed`, `model$fixed_at`, `model$rank`, `model$sv_discarded` : *logical*, *integer*, *numeric*<br>
components of z in the final working set of the first step (fixed at a bound; a free component can also end at a bound: with `A_eq` = I₂, `b_eq` = (2, 1) and bounds (0, 2), x = (2, 1) with no component fixed) and the pass of fixing, effective rank of `A`·`Z` and discarded singular values.

`model$kappaC`, `model$kappaB`, `model$kappaA` : *numeric*<br>
spectral κ() for the constraint rows, for *B* = `A`*C_canon*⁺ and for `A` (without model rows, `A` consists of the constraint rows only).

`model$nrmse`, `model$z_lower`, `model$z_upper`, `model$x_lower`, `model$x_upper`, `model$y_lower`, `model$y_upper` : *numeric*<br>
NRMSE of the constraint rows and heuristic condition-weighted sensitivity bands (`nrmse_partial` and `r2_partial` are `NaN` without model rows).

The methods `summary()`, `rclsp::corr()` (row-deletion diagnostics of the constraint rows) and `rclsp::ttest()` are available. `rclsp::cv_alpha()` is not informative for LPPinv, since it holds out model rows, which LPPinv does not have; it returns α = 1 with a warning.

**Errors:**<br>
An `lppinvError` (a condition of class `c("lppinvError", "error", "condition")`, see `?lppinvError`; the counterpart of `LPPinvInputError` in pylppinv) is signaled:

- if no complete constraint set (`A_ub`, `b_ub`) or (`A_eq`, `b_eq`) is given;
- if a matrix and its right-hand side have different numbers of rows, or `A_ub` and `A_eq` different numbers of columns;
- if the number of bounds is neither 1 nor the number of variables, or a bound is not a (low, high) pair, and for negative bounds with `non_negative = TRUE`;
- for `b_ub` = `-Inf` or an infinite `b_eq`, and if no row with a finite right-hand side remains;
- for a vector or list of α;
- for complex, ragged or non-numeric data (e.g. a function or an environment as `A_eq`: "A_eq must be a numeric matrix.") and unevaluated expressions (e.g. `A_eq = quote(x)`);
- for unnamed arguments in `...`.

Errors detected by rclsp (e.g. low > high or `NaN` in `bounds`, `NA`/`NaN` entries, an invalid scalar α or `Z`, or a `solver` that is not one string: "solver must be NULL or the name of a CVXR solver (a string).") signal a `clspError`. Both can be caught selectively:

```r
tryCatch(lppinv(A_ub = diag(2), b_ub = c(1, -Inf)),
         lppinvError = function(e) conditionMessage(e))
#> [1] "b_ub must not contain -Inf (no x satisfies A_ub %*% x <= -Inf)."
```

| Message | Cause |
|---|---|
| At least one complete constraint set (A_ub, b_ub) or (A_eq, b_eq) must be provided. | Neither pair is given, or a matrix without its right-hand side (or vice versa). |
| A_ub and b_ub must have the same number of rows: …. / A_eq and b_eq must have the same number of rows: …. | Non-conformable right-hand side. |
| A_ub and A_eq must have the same number of columns: …. | Different numbers of variables. |
| b_ub must not contain -Inf (no x satisfies A_ub %*% x <= -Inf). / b_eq must not contain Inf or -Inf. | An impossible constraint; it is not dropped, since that would hide the infeasibility. |
| At least one constraint with a finite right-hand side must be provided. | All rows have `b_ub` = `Inf`. |
| Bounds length … does not match number of variables …. / Each bounds element must be a (low, high) pair. | Malformed `bounds`, including empty lists, zero-length numeric vectors and zero-row matrices. |
| Negative lower or upper bounds are not allowed in linear programs. | A negative bound (including `-Inf`) with `non_negative = TRUE`; use `non_negative = FALSE`. |
| alpha must be a single value in [0, 1]; selection by NRMSE was removed in 5.0.0. | A vector or list of α (the version refers to pylppinv/pyclsp 5.0.0, i.e. rlppinv 3.0.0). |
| Arguments passed in ... must be named. | An unnamed (positional) argument after `b_eq`. |
| non_negative must be TRUE or FALSE. / slack_sign must be TRUE or FALSE. / replace_value must be NULL, NA or a number. | A malformed scalar option (e.g. `NA` or a vector). |
| A_eq must be data, not an unevaluated expression. (likewise the other arguments) | An unevaluated expression, e.g. `quote(x)`, which `do.call()` would evaluate. |
| A_ub must be a numeric matrix. / A_ub must have rows of equal length. / b_ub must be a numeric vector. (likewise `A_eq`, `b_eq`) | Data that cannot be read as a matrix or a vector, e.g. a function or an environment, or rows of unequal length (which `rbind()` would recycle). |
| A_eq must be numeric, not a factor. / A_eq must be real, not complex. (likewise `A_ub`, `b_ub`, `b_eq`) | A factor, which would become its level codes (`b_eq = factor(c("red", "blue"))` gave x = (2, 1)), or a complex number, which would lose its imaginary part; also at any depth of a list or a data frame (rows given as lists, `list(list(factor(2), 0), …)` or `list(list(1 + 2i, 0), …)`, bypassed the check of the outer list). |
| A_eq must be numeric, not a date or time (convert it to numbers explicitly). (likewise `A_ub`, `b_ub`, `b_eq`) | A `Date`, `POSIXct`, `POSIXlt` or `difftime`, also at any depth of a list or a data frame (rows given as lists of dates were read as days before), which would become its days or seconds since 1970 (the same dates gave x = (20454, 20455) as `Date`). |
| argument 1 matches multiple formal arguments | An abbreviated argument name that matches several arguments, e.g. `lppinv(A = …)` for `A_ub` and `A_eq`. R matches the names before `lppinv()` runs, so this is R's own *simpleError*, not an `lppinvError`; use the full names. |

## Warnings and Troubleshooting

LPPinv issues no warnings of its own: the warnings of a fit come from rclsp, i.e. from

- a bounded first step that did not converge (the CVXR fallback is then used, `status$step1` = *"bvls fallback"*, or the last feasible point is kept),
- a second step that fell back to `zhat` (`status$final` = *"fallback: \<reason\>"*) or
- rows of a connected block of `A` that differ in scale by more than 10¹² (the supported range of rclsp 3.1.0): the small rows are met only to the rounding of the large ones, also when the status is *"optimal"* (check them, e.g. `A_eq %*% model$x - b_eq`, or measure the large and the small quantities in units closer to each other).

See the section *Warnings and Troubleshooting* of the [rclsp README](https://github.com/econcz/rclsp "Convex Least Squares Programming") for their meaning and remedies (e.g. `scale = TRUE` for columns of very different magnitude, another `solver`, a larger `iteration_limit` or `rcond`). The reliable way to check a fit programmatically is `model$status` (Example 5); `options(warn = 2)` turns the warnings into errors.

## Limitations

- **The objective is not optimized.** `c` is accepted for API parity with pylppinv but is not used: for constraints feasible within the numerical rank of `A`, LPPinv returns the minimum-norm feasible point (α = 1) or the feasible point closest to the anchor `zhat0` in the L1/L2 sense (α < 1), not the optimum of the LP ([Example 1](#1-lppinv-vs-an-lp-solver), [LPPinv versus an LP Solver](#lppinv-versus-an-lp-solver)). For the LP optimum, use an LP solver.
- **Soft constraint rows.** The inequality and equality rows are least-squares rows: for infeasible constraints, they are traded off against each other. Individual rows may still be met exactly ([Soft Rows and Hard Bounds](#soft-rows-and-hard-bounds)); with equal weights in Example 2, neither row is met. A hard-constraint mode is not implemented in rclsp. Only the bounds on x and the signs of the slacks are enforced exactly. A large row weight approximates a hard row at the cost of a larger κ(`A`).
- **Numerical rank.** All steps use `A`_k: a direction of `A` discarded by the cutoff `rcond` is treated as an exact zero, and ρ is the smallest residual only within the numerical range of `A`.
- **Feasible but ill-conditioned systems.** A feasible but ill-conditioned system can therefore be returned with ρ > 0: with `A_eq` = diag(1, 10⁻⁹) and `b_eq` = (1, 2), the default fit is x = (1, 0) with ρ = 2 and the status *'optimal'*, although x = (1, 2·10⁹) is feasible (here, `rcond = 0` or `scale = TRUE` recovers it, with other implications for other data). Check the residuals of the original rows (`model$residual`): of the equalities, and the positive parts of the violations of the inequalities.
- **The norm includes the slacks.** The minimum-norm selection of Step 2 (α = 1) minimizes ‖x‖² + ‖s‖², not ‖x‖² alone, so the result depends on how the inequality rows are scaled (with `scale = TRUE`, it is made in the scaled variables).
- **Accuracy of Step 2.** The second step is verified to the tolerance tol_v = sqrt(`tolerance`) · s_u (feasibility, not optimality); values near an active bound may differ from the exact minimizer of Step 2 by a small multiple of the solver tolerance. A polished solution (`status$polish` = `TRUE`; with a diagonal `Z`, such as the default `Z` = I, for every α) is exact up to rounding within the supported range of row scales (see the rclsp README).
- **No model rows.** LPPinv has no model rows, so `r` > 1, `nrmse_partial`, `r2_partial`, `ttest(partial = TRUE)` and `cv_alpha()` have no effect or are not informative.
- **Dense linear algebra.** All matrices are dense, and every solve computes an SVD of the (i + j) × (p + i) canonical matrix and passes it to CVXR, so time and memory grow quickly with the number of variables (see the rclsp README).

## R-Specific Differences

rlppinv 3.1.0 follows pylppinv 5.1.0 in its canonical form, defaults, results, statuses and errors. The differences are those of rclsp (see its README) and the following:

- **Lasso solver.** α = 0 is solved with CLARABEL, as in pylppinv 5.1.0 (`status$solver` is *"CLARABEL"*); the Lasso minimizer can be non-unique, and the solutions can differ from those of pylppinv (Example 4) with the same residual and the same L1 distance to the anchor.
- **Bounds beyond the double range.** R reads a numeric literal too large for a double (e.g. `1e400`) as `Inf`, so that such a bound is an unbounded side; pylppinv 5.1.0 rejects a Python integer without a float value (`10**400`) with an *LPPinvInputError* ("bounds must be numbers within the float range."), which has no counterpart in rlppinv.
- **Signature.** `...` follows `b_eq`, so that the arguments passed to `rclsp::clsp()` (e.g. `r`) are not partially matched to `replace_value`. `non_negative`, `bounds`, `replace_value`, `tolerance`, `cond_tolerance` and `slack_sign` must therefore be named in full, and an unnamed argument after `b_eq` signals an `lppinvError` (in pylppinv, a positional argument after `slack_sign` goes to `*args` of `CLSP.solve()` and raises a *TypeError*).
- **Arguments in `...`.** `final` and `alpha` are passed in `...` (they were formal arguments in rlppinv 2.0.0). `b` cannot be passed in `...` (it partially matches `b_ub` and `b_eq`); `problem`, `C`, `S` and `M` are ignored as in pylppinv.
- **Inputs.** `NULL`, `NA`/`NaN` and `TRUE`/`FALSE` replace *None*, *nan* and *True*/*False*; `bounds` are given as `c(lo, hi)`, `list(lo, hi)`, a list of pairs or a *p* × 2 matrix with `NA` for an unbounded side (a `NaN` bound is passed to rclsp, which signals a `clspError`); matrices may also be given as vectors (one row) or lists of rows. Since R has no scalar type, a numeric `alpha` of length 1 (e.g. `array(1)`) is accepted as a scalar, whereas pylppinv rejects `np.array([1.0])`.
- **Conditions.** Errors are conditions of class `lppinvError` (pylppinv: `LPPinvInputError`) or `clspError` (pyclsp: `CLSPError`), with the messages of pylppinv, `-inf`/`inf` written as `-Inf`/`Inf` and `@` as `%*%`. A malformed `bounds` element signals "Each bounds element must be a (low, high) pair." in both packages.
- **Indexing.** `S_idx` is 1-based (c(first, last)), and `fixed` is a logical vector.
- **What matches pylppinv.** The fitted vector, ρ, the residual and the Step 2 estimate match the Python results (within numerical tolerance; for α = 0, up to the non-uniqueness of the Lasso). `zhat` (and `fixed`/`fixed_at`) need not match coefficient by coefficient when the free columns are rank-deficient: the bounded least-squares minimizer of Step 1 is then not unique, and both implementations return one of them with the same fitted vector.
- **Random-number state.** A fit leaves the session's random-number state unchanged (rclsp restores `.Random.seed` after every CVXR solve).

A cross-check of rlppinv 3.1.0 (with rclsp 3.1.0) against pylppinv 5.1.0 (with pyclsp 5.1.0) on 64 random LP-type problems with α ∈ {0, 0.5, 1} (192 fits) gave identical statuses (`step1`, `rho`, `final`, `polish`, `solver`), fixed sets and warnings (none).

The problems had 15–28 variables and `A_ub` and `A_eq`, `A_ub` only, `A_eq` only, or two to four rows of each (16 problems each); half of them were generated infeasible (with a pair of contradictory rows), 28 with ρ > 0 (of the other four, three were solved with `final = FALSE`, and in one the free slacks of `slack_sign = FALSE` lifted the contradiction of its inequality rows). Sixteen problems each had the default x ≥ 0, box bounds [0, hi], two-sided bounds with `non_negative = FALSE` and no bounds; `slack_sign = FALSE` was set in 12, rows with `b_ub` = `Inf` in 6 and `final = FALSE` in 6 problems.

For each α, Step 2 used a solver in 42 fits (OSQP for α = 1, CLARABEL otherwise), all of them polished in both packages; in 16 fits the anchor was feasible, and 6 fits had `final = FALSE`. The maximum absolute differences were 3.7·10⁻¹⁵ for x with α = 1 and 4.2·10⁻¹⁵ with α = 0.5, 5.5·10⁻¹⁵ for zhat, 2.6·10⁻¹⁵ for ρ and 2.1·10⁻¹⁵ for the residual; for α = 0 (CLARABEL in both packages), x and the residual differed by up to 3.7·10⁻¹² and 3.4·10⁻¹².

The Lasso examples of the two READMEs (Example 4) agree to the printed digits.

## What's New in 3.1.0

Version 3.1.0 implements the methodology of pylppinv 5.1.0 (and pyclsp 5.1.0, via rclsp 3.1.0) and includes the documentation fixes of pylppinv 5.0.1; the full list of changes is in [NEWS.md](NEWS.md).

- rclsp ≥ 3.1.0 is required: componentwise tolerances (every row and variable is judged in its own terms, so that small variables next to large ones are no longer set to their bounds, and small rows are met in their own terms), connected blocks of `A` solved apart when their scales differ by more than 10⁶, a warning for rows of a connected block that differ in scale by more than 10¹², an exact polish of Step 2 for every α with a diagonal `Z`, and norms computed without overflow or underflow (see the rclsp NEWS). Estimates of problems whose rows or variables differ widely in scale can change.
- Documentation: the Lasso table (α = 0) of Example 4 is one of many tables with the same, smallest L1 distance to the anchor (also attained by the Elastic Net and Ridge tables), and the solver returns one of them; the README no longer suggests that α = 0 selects a different fit. The outputs of the examples were produced again with rlppinv 3.1.0 and rclsp 3.1.0 (the Lasso table of Example 4 and the last digits of the rounding-level residuals and errors changed), and the cross-check against pylppinv in [R-Specific Differences](#r-specific-differences) was run again with pylppinv 5.1.0.
- Documentation (pylppinv 5.0.1): the feasibility of the constraints is qualified by the numerical rank of `A` (limitation *Numerical rank*); ρ = 0 refers to the system retained by the cutoff `rcond`; `fixed` is the final working set of Step 1; an LP solver optimizes `c` over the feasible set, whereas LPPinv fits the constraint rows and uses its norm criterion to select a solution.
- A bound too large for a double (e.g. `1e400`) is read by R as `Inf`, an unbounded side (pylppinv 5.1.0 rejects `10**400`); a regression test covers it.

## What's New in 3.0.0

Version 3.0.0 implements the methodology of pylppinv 5.0.0 (and pyclsp 5.0.0, via rclsp 3.0.0); the full list of changes is in [NEWS.md](NEWS.md).

- Bounds and non-negativity are passed to rclsp as native `bounds` and enforced exactly in both steps, instead of additional bound rows with free slacks and a replacement of out-of-bound values by `replace_value` (now only a safeguard).
- The slacks of the inequality rows are signed (`slack_sign = TRUE`, new argument), so that `A_ub` %*% x ≤ `b_ub` is a one-sided restriction.
- The canonical matrix contains only the rows of `A_ub` and `A_eq`; ρ, `residual` and `status` of rclsp report the infeasibility of the constraints and the outcome of both steps.
- `alpha` is a single value in [0, 1] (`NULL` = 1); the rclsp options `r`, `Z`, `rcond`, `iteration_limit`, `final`, `scale` and `solver` are passed through `...`.
- Only rows with `b_ub` = `Inf` are dropped as restrictions without effect; `b_ub` = `-Inf` and an infinite `b_eq` signal an `lppinvError` instead of disappearing.
- Errors are conditions of class `lppinvError`; a test suite ported from pylppinv. Additional regression tests protect the existing rejection of empty bounds with either value of `non_negative`, and verify default non-negativity and explicitly unrestricted fits.

**Breaking changes:** rclsp ≥ 3.0.0 (and hence CVXR ≥ 1.9.3) is required; different estimates (native bounds, signed slacks, no bound rows; `A`, `b`, `y` and the diagnostics refer to the constraint rows only); vectors of α signal an `lppinvError`; `NA`/`NaN` right-hand sides signal a `clspError` and `b_ub` = `-Inf` or an infinite `b_eq` an `lppinvError` instead of being dropped; `final` and `alpha` are passed in `...`, and the arguments after `b_eq` must be named. See [NEWS.md](NEWS.md).

## Citing

If you use LPPinv in your work, please cite the method:

Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

and the version of the package you used (`packageVersion("rlppinv")`, `citation("rlppinv")`):

rlppinv, version 3.1.0: Linear Programming via Regularized Least Squares [R package]. [https://github.com/econcz/rlppinv](https://github.com/econcz/rlppinv)

```bibtex
@article{bolotov2025clsp,
  author  = {Bolotov, I.},
  title   = {{CLSP}: Linear Algebra Foundations of a Modular Two-Step Convex
             Optimization-Based Estimator for Ill-Posed Problems},
  journal = {Mathematics},
  year    = {2025},
  volume  = {13},
  number  = {21},
  pages   = {3476},
  doi     = {10.3390/math13213476}
}

@manual{rlppinv,
  title   = {rlppinv: Linear Programming via Regularized Least Squares},
  note    = {R package version 3.1.0},
  url     = {https://github.com/econcz/rlppinv}
}
```

## Acknowledgements

The preparation of versions 3.0.0 and 3.1.0 — code changes, tests and documentation — was assisted by Claude (Anthropic), an AI assistant.

## Bibliography
Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems. *Mathematics*, *13*(21), 3476. [https://doi.org/10.3390/math13213476](https://doi.org/10.3390/math13213476)

## License
MIT License — see the [LICENSE](LICENSE) file.
