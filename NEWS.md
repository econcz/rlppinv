# rlppinv 3.1.0

Version 3.1.0 implements the methodology of pylppinv 5.1.0 (the Python
implementation of LPPinv) and, through rclsp 3.1.0, of pyclsp 5.1.0. It also
includes the documentation fixes of pylppinv 5.0.1, which were published on
GitHub after rlppinv 3.0.0 as the development version and never released
in a numbered version of rlppinv.

The preparation of version 3.1.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Changed
* Requires rclsp >= 3.1.0: componentwise tolerances (every row and variable
  is judged in its own terms, so that small variables next to large ones
  are no longer set to their bounds, and Step 2 checks every row of its
  result), connected blocks of the canonical matrix solved apart when their
  scales differ by more than 10^6, a warning for rows of a connected block
  that differ in scale by more than 10^12, an exact polish of Step 2 for
  every alpha with a diagonal `Z`, and norms computed without overflow or
  underflow; see the rclsp NEWS. Estimates of problems whose rows or
  variables differ widely in scale can change.
* Documentation: the Lasso table (alpha = 0) of README Example 4 is one of
  many tables with the same, smallest L1 distance to the anchor (15.3889,
  also attained by the Elastic Net and Ridge tables), and the solver
  returns one of them; the README now says so, instead of suggesting that
  alpha = 0 selects a different fit. Found in an external review.
* README: the outputs of the examples were produced again with rlppinv
  3.1.0 and rclsp 3.1.0. The Lasso table of Example 4 changed (to the
  table of the pylppinv 5.1.0 README, with the same L1 distance), and so
  did the last digits of the rounding-level residuals and errors (Quick
  Example, Examples 1 and 5). The cross-check against pylppinv in the
  section "R-Specific Differences" was run again for rlppinv 3.1.0 and
  pylppinv 5.1.0 (64 problems, 192 fits: identical statuses, fixed sets and
  warnings; x within 4.2e-15 for alpha = 0.5 and 1, within 3.7e-12 for
  alpha = 0, now with CLARABEL in both packages).
* Documentation: the warnings of rclsp 3.1.0 (rows of very different
  scales; also in `?lppinvError`), the verification of every row of Step 2
  and the polish of Step 2 (for every alpha with a diagonal `Z`) are
  described in `?lppinv` and the README; the description of the result
  (`?lppinv`) and the limitation "The objective is not optimized" call the
  result a feasible but in general not an optimal point of the LP (instead
  of "not an optimal vertex"), and the options `r`, `Z`, `rcond` and
  `alpha` in `...` are described as in pylppinv 5.1.0. The Description
  field of DESCRIPTION no longer says that standard solvers fail on
  underdetermined, ill-posed and infeasible problems (an LP solver
  optimizes the objective over the feasible set), and README Examples 1
  and 5 explain rho, the status and the working set of Step 1 as the
  pylppinv README does.
* A bound too large for a double: pylppinv 5.1.0 rejects a bound without a
  float value (e.g. `bounds=[(0, 10**400)]`, an *OverflowError* in pyclsp
  before) with an *LPPinvInputError* ("bounds must be numbers within the
  float range."). In R, a numeric literal such as `1e400` is already read
  as `Inf`, an unbounded side, so that no such error exists; `?lppinv` and
  the README say so, and a regression test checks that
  `bounds = c(0, 1e400)` equals `c(0, Inf)`.
* Tests: version 3.1.0 and rclsp >= 3.1.0.
* Documentation and tests for the CRAN submission: the Description field of
  DESCRIPTION cites the CLSP article in the form `Bolotov (2025) <doi:...>`;
  `?lppinv` names CVXR in "See Also" without a link to it (CVXR is not a
  declared dependency of rlppinv); the test fixtures are sourced into the
  environment of the test file (`local = TRUE`) instead of the global
  environment.

## Fixed
* Documentation: the feasibility of the constraints is qualified by the
  numerical rank of `A` (new limitation "Numerical rank").
* Documentation: ρ = 0 refers to the system retained by the cutoff `rcond`;
  `fixed` is the final working set of Step 1 (a free variable can also end
  at a bound); an LP solver does not fail on an underdetermined problem: it
  optimizes `c` over the feasible set (an underdetermined LP can have a
  unique optimum, or none if the objective is unbounded on the feasible
  set), whereas LPPinv fits the constraint rows and uses its norm criterion
  to select a solution. Found in an external review.
* Documentation: an LP solver optimizes `c` over the feasible set (an
  underdetermined LP can have a unique optimum), whereas LPPinv fits the
  constraint rows and uses its norm criterion to select a solution; this
  replaces "returns one of many optimal vertices". Found in a second
  external review.

# rlppinv 3.0.0

Version 3.0.0 implements the methodology of pylppinv 5.0.0 (the Python
implementation of LPPinv) and pyclsp 5.0.0, and adapts rlppinv to rclsp
3.0.0.

The preparation of version 3.0.0 — code changes, tests and documentation —
was assisted by Claude (Anthropic), an AI assistant.

## Added
* Regression coverage for the existing rejection of empty bounds (lists,
  zero-length numeric vectors and zero-row matrices) with either value of
  `non_negative`, and for default versus explicitly unrestricted fits.
  No estimator change was needed. The README, Roxygen source and generated
  help now describe the empty-bounds rule explicitly.
* `slack_sign` argument of `lppinv()` (default `TRUE`): the slacks of the
  inequality rows (A_ub x + s = b_ub) must be >= 0, passed to rclsp as
  `slack_sign`, so that each row A_ub[i, ] x <= b_ub[i] is free on its
  feasible side and a least-squares row on its infeasible side; `FALSE`
  leaves the slacks free.
* Pass-through of the rclsp 3.0.0 options of `clsp()` via `...`, documented
  in `?lppinv` and the README: `r`, `Z`, `rcond`, `iteration_limit`,
  `final`, `alpha` (a single value), `scale`, `solver` and CVXR solver
  options. The new rclsp fields (`zhat0`, `rho`, `residual`, `status`,
  `fixed`, `fixed_at`, `rank`, `sv_discarded`, `x_lb`, `x_ub`) are available
  in the returned object.
* All input errors are conditions of class
  `c("lppinvError", "error", "condition")` (documented in `?lppinvError`;
  the counterpart of `LPPinvInputError` in pylppinv), with the messages of
  pylppinv. An `lppinvError` is also signaled for a vector or list of
  `alpha` ("alpha must be a single value in [0, 1]; selection by NRMSE was
  removed in 5.0.0."), for a problem without any row with a finite
  right-hand side, for a bound that is not a (low, high) pair and for
  unnamed arguments in `...`.
* `bounds` may also be given as `list(lo, hi)` or as a p x 2 matrix (one row
  per variable); `A_ub` and `A_eq` may be given as a vector (one row) or a
  list of rows. A `bounds` of length 2 is read as one (low, high) pair if it
  is a numeric or logical vector without dimensions or a list of two entries
  that are each `NULL` or a single number (or `NA`); any other list is read
  as a list of pairs, e.g. `list(c(0, 1), c(0, 2))` gives two pairs.
  pylppinv's fix "a tuple of (low, high) pairs was replicated as a
  single pair" does not apply to R, where such a list was already read as a
  list of pairs.
* Test suite `tests/testthat/test-lppinv.R`, ported from
  `tests/test_lppinv.py` of pylppinv 5.0.0 (feasible and infeasible LP-type
  problems, equality-only problems, bounds and slack signs, `alpha`
  validation, a comparison of the bounded first step with
  `scipy.optimize.lsq_linear(..., method = "bvls")` on the same canonical
  system, pass-through of the options, rows with infinite right-hand sides,
  input errors). The random problems of the Python tests and their scipy and
  CLARABEL references are stored in `tests/testthat/fixtures/lp_cases.R`.
* README sections on how LPPinv works (canonical form, Step 1, Step 2), six
  runnable examples with their output, an extended argument and field
  reference, an error table, warnings and troubleshooting, limitations, the
  R-specific differences, and citation.

## Changes
* Error messages end with a period ("A_ub and b_ub must have the same number
  of rows: ... vs ....", and through rclsp 3.0.0). Found in an external
  review.
* Bounds on x (including the default non-negativity) are passed to rclsp as
  native `bounds` (a p x 2 matrix) and enforced exactly in both steps
  (bounded-variable least squares in Step 1, constraints in Step 2), instead
  of 2 p additional constraint rows (x + s = ub, x - s = lb) with free
  slacks.
* The canonical form contains only the rows of `A_ub` and `A_eq`:
  A = [A_ub | I; A_eq | 0], b = [b_ub; b_eq], and `model$y` holds only the
  slacks of the inequality rows.
* A missing (`NA`) lower bound is replaced by 0 if `non_negative` is `TRUE`
  before the bounds are passed to rclsp; `NaN` bounds are passed on, and
  rclsp signals a `clspError`.
* `replace_value` is a safeguard only: it is applied to the cells of x
  outside `model$x_lb`/`model$x_ub` by more than `tolerance`, which no longer
  occurs, since the bounds are enforced exactly.
* `tolerance` is passed to rclsp, where it also sets the bound and KKT
  tolerances of the bounded first step and the verification tolerance of the
  second step.
* Only rows with `b_ub = Inf` are dropped (with their slacks), as
  restrictions without effect; `NA` and `NaN` values are passed to rclsp,
  which signals a `clspError`. Before 3.0.0, the rows with `Inf`/`-Inf`
  served as the absent sides of the bound rows; with native bounds, this
  reason no longer applies.
* The arguments `problem`, `C`, `S` and `M` passed in `...` are ignored,
  since LPPinv builds the canonical form itself.
* `...` follows `b_eq` in the signature, so that the options of rclsp (e.g.
  `r`) are not partially matched to `replace_value`; the arguments after
  `...` (`non_negative`, `bounds`, `replace_value`, `tolerance`,
  `cond_tolerance`, `slack_sign`) must be named in full. `final` and `alpha`
  are passed to rclsp in `...` instead of being formal arguments.
* The documentation states that the rows are least-squares rows (only the
  bounds and the signs of the slacks are hard), that the objective `c` is
  not optimized, and that the default result (alpha = 1) is the minimum-norm
  point (x, s) among the bounded least-squares solutions.
* Requires rclsp >= 3.0.0 and testthat >= 3.1.7 for the tests.
* Documentation: the README, the help pages (roxygen) and the comments were
  fact-checked and restyled (shorter paragraphs and lists); the code, the
  comments and the examples are wrapped at 80 characters. No change in
  behavior.

## Bug fixes
* Rows given as lists bypassed the checks of the outer list: dates became
  their days since 1970 (`A_eq = list(list(as.Date("1970-01-02"), 0),
  ...)` was read as the identity matrix), factors their level codes, and
  complex numbers lost their imaginary parts with only R's coercion
  warning. Factors, dates or times and complex numbers now signal an
  `lppinvError` at any depth of a list or a data frame. Found in an
  external review.
* Dates and times became their days or seconds since 1970 (`b_eq =
  as.Date(c("2026-01-01", "2026-01-02"))` gave x = (20454, 20455)); a
  `Date`, `POSIXct`, `POSIXlt` or `difftime`, also in a list or a data
  frame, as `A_ub`, `A_eq`, `b_ub` or `b_eq` now signals an `lppinvError`
  ("b_eq must be numeric, not a date or time (convert it to numbers
  explicitly)."). `tolerance = NULL` is the default (it compared with an
  empty vector before). Through rclsp 3.0.0, a vector of solvers signals a
  `clspError` instead of "the condition has length > 1", and Step 2 stays
  in the subspace of a `Z` passed in `...`. Found in an external review.
* Factors became their level codes (`b_eq = factor(c("red", "blue"))` gave
  x = (2, 1)); a factor, also in a list or a data frame, as `A_ub`, `A_eq`,
  `b_ub` or `b_eq` now signals an `lppinvError` ("b_eq must be numeric, not
  a factor."). Through rclsp 3.0.0, `iteration_limit = 1e300` (`NA` in
  `as.integer()`, then an error in `seq_len()`) is stored as
  `.Machine$integer.max`, as in pylppinv, and the bound tolerance of Step 1
  and the equality rows of Step 2 follow the units of `A_ub` and `A_eq` as
  well as those of `b_ub` and `b_eq` (with `A_eq` = rbind(c(2, 2, 1), c(-1,
  -1, 0)) * 1e9, `b_eq` = c(-3, 2) * 1e9 and -0.3 <= x <= 0.9, x was (-0.3,
  -0.3, 0.9) with a warning instead of (-0.3, -0.3, -0.3)); the Lasso
  example of the README (alpha = 0, a non-unique minimizer) now returns
  another solution with the same objective, as in pylppinv. The README
  notes that an abbreviated argument name matching several arguments (e.g.
  `lppinv(A = ...)`) signals R's own error "argument 1 matches multiple
  formal arguments". Found in an external review.
* A function or an environment as `A_ub`, `A_eq`, `b_ub` or `b_eq` (or a
  list containing a function as `A_ub` or `A_eq`) signaled internal R
  errors ("cannot coerce type 'closure' to vector of type 'any'"); they now
  signal an `lppinvError` ("A_eq must be a numeric matrix.", "b_eq must be
  a numeric vector."). Through rclsp 3.0.0, bounds that no Step 2
  minimizer can reach (e.g. 1e12) are no longer passed to the solver.
  Found in a rerun of an external stress test.
* The README notes that the effect of 0 < alpha < 1 depends on the units
  of x (see the limitations of rclsp). Through rclsp 3.0.0, a matrix, a
  list of vectors or logical values as the candidates `alphas` of
  `rclsp::cv_alpha(model)` signal a `clspError` (previously flattened or
  read as 1).
* A ragged list as a right-hand side (e.g. `b_eq = list(1, c(2, 3))`)
  signaled an internal R error; it now signals the `lppinvError` "b_eq
  must be a numeric vector.". Through rclsp 3.0.0, Step 2 also checks its
  equality error in the units of z (see the rclsp NEWS). Found in an
  external stress test.
* An unevaluated expression as an argument (e.g. `A_eq = quote(x)`)
  signaled an internal R error ("cannot coerce type 'symbol'"); it now
  signals the `lppinvError` "A_eq must be data, not an unevaluated
  expression.". Found in the rerun of an external stress test.
* Complex `A_ub`, `b_ub`, `A_eq` or `b_eq` were made real with a coercion
  warning, and a list of rows of unequal length (e.g.
  `list(c(1, 2), 1)`) was recycled by `rbind()`; they now signal an
  `lppinvError` ("A_eq must be real, not complex.", "A_ub must have rows
  of equal length."). Found in a fourth external review.
* Through rclsp 3.0.0: the KKT check of the bounded Step 1 is weighted by
  the column lengths, so that a short column that fits the constraints is
  no longer overlooked (see the rclsp NEWS).
* Malformed `non_negative`, `slack_sign` (not a single `TRUE`/`FALSE`) and
  `replace_value` (not `NULL`, `NA` or a number) were accepted silently;
  they now signal an `lppinvError`. Found in an external review.
* Through rclsp 3.0.0: the bound tolerances of Steps 1 and 2, the CVXR
  bounded least-squares fallback and the residual-sign cutoff of `r` > 1
  follow the scale of the problem, so that a common rescaling of `A_ub`,
  `A_eq`, `b_ub` and `b_eq` no longer changes the estimate for `r` = 1
  (without `scale`, and with `scale = TRUE` for alpha = 0 and alpha = 1),
  and a Step 2 result worse than the Step 1 point is rejected; see the
  rclsp NEWS. The README Lasso example (alpha = 0) returns another of the
  equally optimal solutions.
* Through rclsp 3.0.0: constraints in small units (e.g. s x1 - s x2 = 0
  with s = 1e-10 and bounds 1 <= x1 <= 2, 0 <= x2 <= 2) could return a
  wrong estimate, here (1, 0) instead of (1, 1), with status "optimal"; see
  the rclsp NEWS. A regression test covers the three alpha regimes.
* Through rclsp 3.0.0: a fit no longer changes the session's
  random-number state.
* Through rclsp 3.0.0: the alpha = 1 polish accepted a point with a larger
  objective than the verified solver solution (two almost equal columns of
  `A_eq` gave a worse estimate in pyclsp, reported as "optimal"); it is now
  rejected, as in pylppinv 5.0.0. Found in an external review.
* Through rclsp 3.0.0: bounds that no Step 2 minimizer can reach (e.g. an
  upper bound of 1e12) are no longer passed to the solver, whose accuracy
  they degraded; see the rclsp NEWS. Found in a rerun of an external stress
  test.
* README: `tol_v` was called the verification tolerance; it is the bound
  tolerance of the verification, while the equality rows are verified
  against sqrt(tolerance)·f (as in the rclsp README). Found in an external
  review.
* The slacks of the inequality rows were unrestricted, so that
  A_ub x <= b_ub was not a one-sided restriction.
* Bounds were only soft rows, so the estimate could violate them and the
  violating cells were replaced by `replace_value` (`NA` by default) in
  `model$x` (but not in `model$z`).
* `NA`/`NaN` right-hand sides were dropped silently together with their
  rows.
* A problem in which all right-hand sides were infinite was passed to rclsp
  without rows.
* Rows with `b_ub = -Inf` (no x satisfies them) and equality rows with an
  infinite `b_eq` were dropped as if absent, so that an impossible
  constraint disappeared and the remaining rows could report a zero
  residual; they now signal an `lppinvError`.
* A vector `A_ub` or `A_eq` was read as a column instead of a single row.
* An `r` passed in `...` was partially matched to `replace_value`.
* `replace_value = NULL` was replaced by `NA`, so that the cells of x outside
  their bounds became `NA`, unlike rtmpinv, where `NULL` means that no cell
  is replaced; `NULL` now leaves x unchanged (use `NA`, the default, for
  `NA`), as `replace_value=None` in pylppinv 5.0.0. Found during the update
  of the Stata command `lppinv`.
* Through rclsp 3.0.0: the dependency range admitted CVXR 1.8.2 with the
  current S7 1.0.0, in which `CVXR::Variable()` fails and every second step
  fell back to zhat; rclsp now requires CVXR >= 1.9.3 (README updated, a
  regression test checks a bounded Ridge fit). Found in an external review.

## Removed
* The bound rows of the canonical form and the bounds in the right-hand side
  `b`.
* The selection of alpha by NRMSE (vectors of candidates, the error rule for
  `alpha = NULL`), following rclsp 3.0.0.
* The formal arguments `final` and `alpha` (now passed in `...`).

## Breaking changes
* rclsp >= 3.0.0 (and hence CVXR >= 1.9.3) is required.
* Different estimates for the same inputs: native bounds, signed inequality
  slacks and the absence of bound rows change x, and `A`, `b`, `y`, `C_idx`,
  `S_idx`, the condition numbers, NRMSE and the sensitivity bands refer to
  the rows of `A_ub` and `A_eq` only. The rclsp 3.0.0 changes (Step 1 by one
  SVD with the cutoff `rcond` on the singular values of A Z, Step 2 subject
  to A_k z = w* anchored at `zhat0`) apply as well.
* `alpha` given as a vector of length > 1 or a list signals an
  `lppinvError`; `alpha = NULL` means alpha = 1.
* `NA`/`NaN` right-hand sides signal a `clspError` instead of being dropped;
  `b_ub = -Inf` and an infinite `b_eq` signal an `lppinvError`.
* The arguments after `b_eq` must be named in full, and an unnamed argument
  after `b_eq` signals an `lppinvError`; positional calls with more than five
  arguments must be rewritten.

# rlppinv 2.0.0

## Changes
* Synchronized the package with `rclsp` 2.0.0.

# rlppinv 1.1.0

## Changes
* Updated the minimum R version to R 4.3 to match CVXR 1.8.x requirements.
* Synchronized the package with `rclsp` 1.1.0.

# rlppinv 1.0.0

## Changes
* Synchronized the package with `rclsp` 1.0.0.
* Added support for the `cond_tolerance` argument, passed through to the
  underlying CLSP solver.

## Bug fixes
* Corrected upper- and lower-bound vector construction to match the canonical
  CLSP block order.
* Improved compatibility with NumPy-style bound ordering used by the Python
  implementation.

# rlppinv 0.3.0

## Bug fixes
* Updated CVXR integration for CVXR 1.8.x compatibility.

# rlppinv 0.2.0

## Bug fixes
* Corrected row-wise reconstruction of x from the solution vector z.
* Updated the minimum required version of **rclsp** to **>= 0.3.0**.

# rlppinv 0.1.0

* Initial CRAN release.
