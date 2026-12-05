# Regression and acceptance tests for rlppinv 3.1.0 (a port of
# tests/test_lppinv.py of pylppinv 5.1.0)
source(test_path("fixtures", "lp_cases.R"), local = TRUE)

# 0. Package under test
test_that("the package and its dependency have the expected versions", {
  expect_identical(as.character(packageVersion("rlppinv")), "3.1.0")
  expect_true(packageVersion("rclsp") >= "3.1.0")
})

# 1. Canonical form: C = [A_ub; A_eq], S = [I; 0], bounds, slack_sign
test_that("the canonical form is [A_ub | I; A_eq | 0]", {
  fit <- .lp()
  cf  <- .canonical(A_UB, B_UB, A_EQ, B_EQ)
  expect_true(.close(fit$A, cf$A, 0) && .close(fit$b, cf$b, 0))
  expect_identical(dim(fit$A), dim(cf$A))
  expect_equal(fit$C_idx, c(3L, 2L))
  expect_equal(fit$S_idx, c(3L, 4L))                   # 1-based columns
  expect_true(.close(fit$x_lb, c(0, 0), 0) && all(is.infinite(fit$x_ub)))
  expect_true(isTRUE(fit$slack_sign))
  expect_identical(dim(fit$x), c(2L, 1L))
  expect_identical(dim(fit$y), c(2L, 1L))
})

test_that("an equality-only problem has no slacks", {
  fit <- lppinv(A_eq=A_EQ, b_eq=B_EQ)
  expect_identical(dim(fit$A), c(1L, 2L))
  expect_identical(dim(fit$y), c(0L, 1L))
  expect_equal(fit$S_idx, c(3L, 2L))                   # empty (last < first)
})

# 2. Feasible LP-type problem with x >= 0 and <= rows
test_that("a feasible LP returns the minimum-norm feasible point", {
  for (cs in lp_feasible) {
    fit <- .fit(cs)
    x   <- as.numeric(fit$x)
    s   <- as.numeric(fit$y)
    expect_identical(fit$status$step1, "converged")
    expect_true(fit$status$final %in% c("optimal", "optimal_inaccurate"))
    expect_true(fit$rho < TOL && fit$residual < 1e-6)
    expect_true(all(cs$A_ub %*% x <= cs$b_ub + 1e-6))
    expect_true(.close(cs$A_eq %*% x, cs$b_eq, 1e-6))
    expect_true(all(x >= -TOL) && all(s >= -TOL))
    expect_true(.close(fit$z, cs$z_ref, 1e-5))         # CLARABEL reference
  }
})

test_that("the objective c is not used", {
  z0 <- .lp()$z
  for (obj in list(c(1, 1), c(-1, -2), c(5, -3)))
    expect_true(.close(.lp(c=obj)$z, z0, 0))
})

# 3. Infeasible or inconsistent constraints: soft rows
test_that("infeasible constraints are traded off in least squares", {
  fit <- lppinv(A_ub=matrix(1, 1L, 2L), b_ub=1,        # x1 + x2 <= 1
                A_eq=matrix(1, 1L, 2L), b_eq=3)        # x1 + x2 = 3
  expect_identical(fit$status$step1, "converged")
  expect_lt(abs(fit$rho - sqrt(2)), TOL)               # rows traded off
  expect_lt(abs(fit$residual - fit$rho), 1e-6)
  expect_lt(abs(sum(fit$x) - 2), 1e-6)
  expect_lt(abs(fit$y[1L, 1L]), 1e-6)
  expect_true(all(fit$x >= -TOL))
})

test_that("rho of infeasible LPs is the scipy BVLS residual", {
  for (cs in lp_infeasible) {
    fit <- .fit(cs)
    rho <- cs$rho_ref
    expect_gt(rho, 1e-3)
    expect_lt(abs(fit$rho - rho), 1e-8 * max(1, rho))
    expect_lt(abs(fit$residual - fit$rho), 1e-6 * max(1, rho))
    expect_lte(fit$status$bound_error, TOL)
    expect_lte(fit$status$eq_error, fit$status$tol_v)
  }
})

# 4. Equality-only problem
test_that("an unbounded equality-only problem gives the pseudoinverse", {
  cs  <- eq_only[[1L]]
  fit <- lppinv(A_eq=cs$A, b_eq=cs$b, non_negative=FALSE)
  expect_true(.close(fit$x, cs$x_ref))
  expect_true(fit$rho < TOL)
  expect_identical(fit$status$rho, "pinv")
})

test_that("a non-negative equality-only problem is feasible", {
  cs  <- eq_only[[2L]]
  fit <- lppinv(A_eq=cs$A, b_eq=cs$b)
  expect_true(all(fit$x >= -TOL) && fit$rho < TOL)
  expect_true(.close(fit$x, cs$x_ref, 1e-5))           # CLARABEL reference
})

# 5. Bounds and slack signs
test_that("bounds and slack signs are satisfied exactly", {
  for (cs in lp_bounds) {
    fit <- .fit(cs, non_negative=FALSE, bounds=Map(c, cs$lo, cs$hi))
    x   <- as.numeric(fit$x)
    s   <- as.numeric(fit$y)
    expect_true(all(x >= cs$lo - TOL) && all(x <= cs$hi + TOL))
    expect_true(all(s >= -TOL) && !anyNA(x))
    expect_true(fit$status$step1 %in% c("converged", "bvls fallback"))
  }
})

test_that("the forms of bounds are equivalent", {
  ref <- .lp(bounds=list(c(0, 3), c(0, 3)))$z
  for (bounds in list(c(0, 3), list(c(0, 3)), list(0, 3),
                      rbind(c(0, 3), c(0, 3)), matrix(c(0, 3), 1L),
                      list(c(NA, 3), c(NA, 3)), list(list(NULL, 3))))
    expect_true(.close(.lp(bounds=bounds)$z, ref, 0))
  fit <- .lp(bounds=list(c(NA, 3), c(1, NA)))          # NA lower: 0
  expect_true(.close(fit$x_lb, c(0, 1), 0))
  expect_true(.close(fit$x_ub[1L], 3, 0) && is.infinite(fit$x_ub[2L]))
  fit <- .lp(bounds=c(NA, NA), non_negative=FALSE)
  expect_true(all(is.infinite(fit$x_lb)) && all(is.infinite(fit$x_ub)))
  fit <- .lp(bounds=c(-Inf, Inf), non_negative=FALSE)
  expect_true(all(is.infinite(fit$x_lb)) && all(is.infinite(fit$x_ub)))
  expect_error(.lp(bounds=rep(list(c(0, 1)), 3L)), "Bounds length",
               class="lppinvError")
  expect_error(.lp(bounds=c(-1, 1)), "Negative", class="lppinvError")
  expect_error(.lp(bounds=c(-Inf, 1)), "Negative", class="lppinvError")
  expect_error(.lp(bounds=c(2, 1)), "lo ≤ hi", class="clspError")
  expect_error(.lp(bounds=c(NaN, 1)), "lo ≤ hi", class="clspError")
  expect_error(.lp(bounds=list(c(0, 1, 2), c(0, 1))), "pair",
               class="lppinvError")
  expect_error(.lp(bounds=matrix(0, 2L, 3L)), "pair", class="lppinvError")
  expect_error(.lp(bounds="0"), "pair", class="lppinvError")
})

test_that("empty bounds cannot disable default non-negativity", {
  for (non_negative in c(TRUE, FALSE))
    for (bounds in list(list(), numeric(0), matrix(numeric(0), 0L, 2L)))
      expect_error(lppinv(A_eq=matrix(1), b_eq=-1, bounds=bounds,
                          non_negative=non_negative), class="lppinvError")
  expect_true(.close(lppinv(A_eq=matrix(1), b_eq=-1)$x, 0, TOL))
  expect_true(.close(lppinv(A_eq=matrix(1), b_eq=-1,
                           non_negative=FALSE)$x, -1, TOL))
})

test_that("a fixed variable is returned exactly and nothing is replaced", {
  fit <- .lp(bounds=list(c(1, 1), c(0, NA)))           # x1 = 1
  expect_identical(fit$x[1L, 1L], 1)
  expect_true(fit$fixed[1L])
  expect_false(anyNA(fit$x))                           # nothing replaced
})

test_that("slack_sign = FALSE leaves the slacks free", {
  fit <- lppinv(A_ub=matrix(1, 1L, 2L), b_ub=1, A_eq=matrix(1, 1L, 2L),
                b_eq=3, slack_sign=FALSE)
  expect_false(fit$slack_sign)
  expect_lt(fit$y[1L, 1L], -1)                         # <= row absorbed
  expect_true(fit$rho < TOL && abs(sum(fit$x) - 3) < 1e-6)
})

# 6. alpha: a single value in [0, 1]
test_that("alpha must be a single value in [0, 1]", {
  for (alpha in list(c(0, 1), list(0.5), list(0, 1)))
    expect_error(.lp(alpha=alpha), "single value", class="lppinvError")
  for (alpha in list(2, -0.1, NaN, NA_real_, Inf, "1"))
    expect_error(.lp(alpha=alpha), "single value", class="clspError")
  cs   <- lp_alpha[[1L]]
  fits <- c(lapply(c(0, 0.5, 1), function(a) .fit(cs, alpha=a)),
            list(.fit(cs, alpha=NULL)))
  for (fit in fits)
    expect_lt(abs(fit$residual - fits[[3L]]$residual), 1e-5)
  expect_identical(fits[[4L]]$alpha, 1)
  expect_true(.close(fits[[4L]]$z, fits[[3L]]$z, 0))
})

# 7. Step 1 against scipy BVLS on the same canonical system
test_that("the bounded first step matches scipy BVLS", {
  for (cs in lp_step1) {
    fit  <- .fit(cs, bounds=Map(c, 0, cs$hi), final=FALSE)
    cf   <- .canonical(cs$A_ub, cs$b_ub, cs$A_eq, cs$b_eq)
    zhat <- as.numeric(fit$zhat)
    lb   <- c(rep(0, 6L), rep(0, 5L))
    ub   <- c(cs$hi, rep(Inf, 5L))
    expect_identical(fit$status$step1, "converged")
    expect_lt(abs(sqrt(sum((cf$b - cf$A %*% zhat)^2)) - cs$rho_ref), 1e-8)
    # unique fit
    expect_true(.close(cf$A %*% zhat, cs$Az_ref, 1e-6))
    expect_true(all(zhat >= lb - TOL) && all(zhat <= ub + TOL))
  }
})

# 8. Options passed through to CLSP
test_that("the options are passed through to clsp()", {
  fit <- .lp(final=FALSE)
  expect_false(fit$final)
  expect_identical(fit$status$final, "skipped")
  expect_true(.close(fit$z, fit$zhat, 0))
  fit <- .lp(scale=TRUE, rcond=1e-10, iteration_limit=7, tolerance=1e-10,
             cond_tolerance=1e-12, r=2)
  expect_true(fit$scale && isTRUE(fit$status$scale))
  expect_identical(fit$rcond, 1e-10)
  expect_identical(fit$iteration_limit, 7L)
  expect_identical(fit$tolerance, 1e-10)
  expect_identical(fit$r_max, 2L)
  fit <- .lp(solver="CLARABEL", bounds=c(0, 1))
  expect_identical(fit$status$solver, "CLARABEL")
  fit <- .lp(alpha=0, bounds=c(0, 1))                  # as in pyclsp 5.0.0
  expect_identical(fit$status$solver, "CLARABEL")
  expect_identical(fit$alpha, 0)
  fit <- .lp(C=diag(2), S=NULL, M=diag(2), problem="ap")
  expect_true(.close(fit$z, .lp()$z, 0))               # ignored
  expect_error(lppinv(NULL, A_UB, B_UB, NULL, NULL, TRUE), "named",
               class="lppinvError")
})

# 9. Rows with an infinite right-hand side and input errors
test_that("rows with b_ub = Inf are dropped", {
  fit  <- .lp(b_ub=c(Inf, 1))
  fit1 <- lppinv(A_ub=A_UB[2L, , drop=FALSE], b_ub=B_UB[2L], A_eq=A_EQ,
                 b_eq=B_EQ)
  expect_identical(dim(fit$A), c(2L, 3L))
  expect_true(.close(fit$z, fit1$z, 0))
  expect_error(lppinv(A_ub=A_UB, b_ub=c(Inf, Inf)), "finite",
               class="lppinvError")
  expect_error(.lp(b_ub=c(NaN, 1)), "finite", class="clspError")
  expect_error(.lp(b_ub=c(NA, 1)), "finite", class="clspError")
})

test_that("b_ub = -Inf and an infinite b_eq are rejected", {
  # x <= -Inf and A_eq %*% x = +-Inf are not vacuous: an input error
  expect_error(lppinv(A_ub=matrix(1), b_ub=-Inf, A_eq=matrix(1), b_eq=1),
               "-Inf", class="lppinvError")
  for (v in c(Inf, -Inf))
    expect_error(lppinv(A_ub=matrix(1), b_ub=0.5, A_eq=matrix(1), b_eq=v),
                 "Inf", class="lppinvError")
  expect_error(lppinv(A_ub=matrix(1), b_ub=0.5, A_eq=matrix(1), b_eq=NaN),
               "finite", class="clspError")
  fit <- lppinv(A_ub=matrix(1), b_ub=Inf, A_eq=matrix(1), b_eq=1)
  expect_true(.close(fit$x, 1, 1e-10))
  expect_identical(dim(fit$A), c(1L, 1L))
})

test_that("malformed inputs signal an lppinvError", {
  expect_error(lppinv(c=c(1, 1)), "complete", class="lppinvError")
  expect_error(lppinv(A_ub=A_UB), "complete", class="lppinvError")
  expect_error(lppinv(A_eq=A_EQ, b_eq=c(1, 2)), "same number of rows",
               class="lppinvError")
  expect_error(lppinv(A_ub=A_UB, b_ub=1), "same number of rows",
               class="lppinvError")
  expect_error(.lp(A_eq=matrix(1, 1L, 3L)), "same number of columns",
               class="lppinvError")
  err <- tryCatch(lppinv(A_ub=A_UB), lppinvError=function(e) e)
  expect_s3_class(err, c("lppinvError", "error", "condition"))
  expect_null(err$code)
})

test_that("a bound too large for a double is an unbounded side", {
  # pylppinv 5.1.0: bounds=[(0, 10**400)] raised an OverflowError in CLSP
  # and now raises an LPPinvInputError ("bounds must be numbers within the
  # float range."); R reads 1e400 as Inf, i.e. an unbounded side
  expect_identical(1e400, Inf)
  ref <- lppinv(A_eq=matrix(1), b_eq=1, bounds=c(0, Inf))
  for (bounds in list(c(0, 1e400), list(c(0, 1e400)), list(0, 1e400),
                      matrix(c(0, 1e400), 1L))) {
    fit <- lppinv(A_eq=matrix(1), b_eq=1, bounds=bounds)
    expect_identical(fit$x_ub, Inf)
    expect_identical(fit$x, ref$x)
    expect_true(.close(fit$x, 1))
  }
  expect_error(lppinv(A_eq=matrix(1), b_eq=1, bounds=c(-1e400, 1)),
               "Negative", class="lppinvError")       # -Inf with x >= 0
  fit <- lppinv(A_eq=matrix(1), b_eq=-1, bounds=c(-1e400, 1e400),
                non_negative=FALSE)
  expect_true(.close(fit$x, -1))
})

test_that("vectors and lists of rows are read as rows", {
  fit <- lppinv(A_ub=c(1, 1), b_ub=4, A_eq=list(c(1, 2)), b_eq=5)
  ref <- lppinv(A_ub=matrix(c(1, 1), 1L), b_ub=4, A_eq=A_EQ, b_eq=B_EQ)
  expect_identical(dim(fit$A), c(2L, 3L))
  expect_true(.close(fit$z, ref$z, 0))
})

test_that("replace_value is applied to cells outside the bounds", {
  fit0 <- .lp()
  expect_false(anyNA(fit0$x))                          # bounds hold exactly
  local_mocked_bindings(clsp=function(...) {           # a violated bound
    fit           <- fit0
    fit$x[1L, 1L] <- -1
    fit
  }, .package="rclsp")
  fit <- .lp(replace_value=-99)
  expect_identical(fit$x[1L, 1L], -99)
  expect_identical(fit$x[2L, 1L], fit0$x[2L, 1L])
  expect_true(is.na(.lp()$x[1L, 1L]))                  # default: NA
  expect_identical(fit$z, fit0$z)                      # x only
  # NULL: kept, not NA (.lp() drops NULL)
  keep <- lppinv(A_ub=A_UB, b_ub=B_UB, A_eq=A_EQ, b_eq=B_EQ,
                 replace_value=NULL)
  expect_identical(keep$x[1L, 1L], -1)
  expect_identical(keep$x[-1L, 1L], fit0$x[-1L, 1L])
})

test_that("regular problems issue no warnings", {
  for (seed in 1:3) {
    cs <- if (seed != 2L) lp_feasible[[seed]] else lp_infeasible[[seed]]
    expect_no_warning(.fit(cs))
  }
})

test_that("rescaling a homogeneous system leaves the estimate unchanged", {
  # s x1 - s x2 = 0, 1 <= x1 <= 2, 0 <= x2 <= 2: x = (1, 1) for every alpha
  # and s != 0 (through rclsp, small s returned (1, 0) as "optimal")
  for (s in c(1, 1e-8, 1e-10, 1e-14)) for (a in c(0, 0.5, 1)) {
    expect_no_warning(fit <- lppinv(A_eq=matrix(c(s, -s), 1L), b_eq=0,
                                    bounds=list(c(1, 2), c(0, 2)),
                                    alpha=a))
    expect_true(.close(fit$x, c(1, 1), 1e-6), info=paste(s, a))
  }
})

test_that("malformed options signal an lppinvError", {
  # malformed options were accepted silently (found in an external review)
  A <- matrix(c(1, 1), 1L)
  expect_error(lppinv(A_eq=A, b_eq=1, replace_value="bad"),
               "replace_value must be NULL, NA or a number",
               class="lppinvError")
  expect_error(lppinv(A_eq=A, b_eq=1, non_negative=c(TRUE, FALSE)),
               "non_negative must be TRUE or FALSE", class="lppinvError")
  expect_error(lppinv(A_eq=A, b_eq=1, slack_sign=NA),
               "slack_sign must be TRUE or FALSE", class="lppinvError")
  expect_true(all(is.finite(lppinv(A_eq=A, b_eq=1, replace_value=NA)$x)))
  # complex data were made real, and rows of unequal length were recycled
  expect_error(lppinv(A_eq=matrix(c(1i, 1), 1L), b_eq=1),
               "A_eq must be real, not complex", class="lppinvError")
  expect_error(lppinv(A_ub=list(c(1, 2), 1), b_ub=c(1, 1)),
               "A_ub must have rows of equal length", class="lppinvError")
  # a ragged list as a right-hand side signaled an internal R error
  expect_error(lppinv(A_eq=diag(2), b_eq=list(1, c(2, 3))),
               "b_eq must be a numeric vector", class="lppinvError")
  expect_true(.close(lppinv(A_eq=diag(2), b_eq=list(1, 2))$x, c(1, 2)))
  # unevaluated expressions signaled internal R errors
  expect_error(lppinv(A_eq=quote(unknown_symbol), b_eq=c(1, 2)),
               "A_eq must be data, not an unevaluated expression",
               class="lppinvError")
  expect_error(lppinv(A_eq=diag(2), b_eq=quote(unknown_symbol)),
               "b_eq must be data, not an unevaluated expression",
               class="lppinvError")
  # functions and environments signaled internal R errors
  for (v in list(function(...) 0, new.env(), list(function(...) 0))) {
    expect_error(lppinv(A_eq=v, b_eq=c(1, 2)),
                 "A_eq must be a numeric matrix", class="lppinvError")
    expect_error(lppinv(A_ub=v, b_ub=c(1, 2)),
                 "A_ub must be a numeric matrix", class="lppinvError")
  }
  for (v in list(function(...) 0, new.env())) {
    expect_error(lppinv(A_eq=diag(2), b_eq=v),
                 "b_eq must be a numeric vector", class="lppinvError")
    expect_error(lppinv(A_ub=diag(2), b_ub=v),
                 "b_ub must be a numeric vector", class="lppinvError")
  }
})

test_that("factors, iteration_limit and large units", {
  # factors became their level codes (x = 2, 1), iteration_limit = 1e300
  # became NA in as.integer(), and through rclsp, constraints in large
  # units (s = 1e9) returned (-0.3, -0.3, 0.9) instead of (-0.3, -0.3, -0.3)
  for (kw in list(list(A_eq=diag(2), b_eq=factor(c("red", "blue"))),
                  list(A_ub=diag(2), b_ub=factor(c(1, 2))),
                  list(A_eq=data.frame(a=factor(1:2), b=1:2), b_eq=c(1, 2))))
    expect_error(do.call(lppinv, kw), "must be numeric, not a factor",
                 class="lppinvError")
  fit <- lppinv(A_eq=diag(2), b_eq=c(1, 2), iteration_limit=1e300)
  expect_true(max(abs(fit$x - c(1, 2))) < 1e-8)        # as pylppinv
  A <- rbind(c(2, 2, 1), c(-1, -1, 0))
  for (s in c(1, 1e9, 1e12)) {
    fit <- expect_silent(lppinv(A_eq=s * A, b_eq=s * c(-3, 2),
                                bounds=c(-0.3, 0.9), non_negative=FALSE))
    expect_lt(max(abs(fit$x + 0.3)), 1e-12)
  }
})

test_that("NULL tolerance, dates and solver", {
  # dates were used as days or seconds since 1970, and a vector of solvers
  # signaled "the condition has length > 1" through rclsp (found in an
  # external review); tolerance = NULL is the default
  fit <- lppinv(A_eq=diag(2), b_eq=c(1, 2), tolerance=NULL)
  expect_true(max(abs(fit$x - c(1, 2))) < 1e-8)
  d <- as.Date(c("2026-01-01", "2026-01-02"))
  for (kw in list(list(A_eq=diag(2), b_eq=d),
                  list(A_ub=diag(2), b_ub=as.POSIXct(d, tz="UTC")),
                  list(A_eq=diag(2), b_eq=list(d[1L], 2)),
                  list(A_eq=data.frame(a=d, b=1:2), b_eq=c(1, 2))))
    expect_error(do.call(lppinv, kw), "must be numeric, not a date or time",
                 class="lppinvError")
  expect_error(lppinv(A_eq=diag(2), b_eq=c(1, 2),
                      solver=c("OSQP", "CLARABEL")),
               "solver must be NULL or the name of a CVXR solver",
               class="clspError")
})

test_that("nested dates, factors and complex values in rows", {
  # rows given as lists bypassed the checks of the outer list: dates became
  # their days since 1970 (as.Date("1970-01-02") as 1), factors their level
  # codes, and complex numbers lost their imaginary parts with only a
  # coercion warning (found in an external review)
  v <- as.Date("1970-01-02")
  expect_error(lppinv(A_eq=list(list(v, 0), list(0, v)), b_eq=c(1, 2)),
               "A_eq must be numeric, not a date or time",
               class="lppinvError")
  expect_error(lppinv(A_eq=list(list(factor(2), 0), list(0, factor(1))),
                      b_eq=c(1, 2)),
               "A_eq must be numeric, not a factor", class="lppinvError")
  expect_error(lppinv(A_eq=list(list(1 + 2i, 0), list(0, 1 + 2i)),
                      b_eq=c(1, 2)),
               "A_eq must be real, not complex", class="lppinvError")
  expect_error(lppinv(A_eq=diag(2), b_eq=list(list(as.Date("2026-01-01")),
                                              list(2))),
               "b_eq must be numeric, not a date or time",
               class="lppinvError")
  fit <- lppinv(A_eq=list(list(1, 0), list(0, 1)), b_eq=c(1, 2))
  expect_true(max(abs(fit$x - c(1, 2))) < 1e-8)        # plain list rows
})

test_that("bounded Ridge works with the supported CVXR stack", {
  # CVXR 1.8.2 with S7 1.0.0 failed in CVXR::Variable() and every Step 2 fell
  # back to zhat; the projection on the active set is analytic
  m <- lppinv(A_eq=matrix(c(1, 2), 1L), b_eq=5,
              bounds=list(c(0, .5), c(0, Inf)), alpha=1)
  expect_identical(m$status$final, "optimal")
  expect_equal(as.numeric(m$x), c(.5, 2.25), tolerance=1e-8)
})
