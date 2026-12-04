#' Solve a linear program via Convex Least Squares Programming (CLSP)
#'
#' @description
#' This function solves a linear program by Linear Programming via
#' Regularized Least Squares (LPPinv). It writes the constraints,
#' \eqn{\mathbf{A}_{ub}\mathbf{x} \le \mathbf{b}_{ub}},
#' \eqn{\mathbf{A}_{eq}\mathbf{x} = \mathbf{b}_{eq}} and bounds on
#' \eqn{\mathbf{x}}, in the canonical form of the Convex Least Squares
#' Programming (CLSP) estimator and fits them with
#' \code{\link[rclsp]{clsp}}.
#'
#' The objective \code{c} is \strong{not optimized}. For the default
#' \eqn{\alpha = 1} and \code{Z} = I, the result is the minimum-norm point
#' \eqn{(\mathbf{x}, \mathbf{s})} among the bounded least-squares solutions:
#' the minimum-norm feasible point for constraints feasible within the
#' numerical rank (\code{rcond}) of the canonical matrix, a feasible but in
#' general not an optimal point of the LP, or the minimum-norm least-squares
#' compromise between the constraint rows for infeasible ones.
#'
#' @details
#' The constraints are written as
#' \deqn{\begin{bmatrix} \mathbf{A}_{ub} & \mathbf{I} \\
#'                       \mathbf{A}_{eq} & \mathbf{0} \end{bmatrix}
#'       \begin{bmatrix} \mathbf{x} \\ \mathbf{s} \end{bmatrix} =
#'       \begin{bmatrix} \mathbf{b}_{ub} \\ \mathbf{b}_{eq} \end{bmatrix},}
#' i.e. a general CLSP problem with \code{C} = \eqn{[\mathbf{A}_{ub};
#' \mathbf{A}_{eq}]} and \code{S} = \eqn{[\mathbf{I}; \mathbf{0}]}, where
#' \eqn{\mathbf{s}} are the slacks of the inequality rows. The bounds on
#' \eqn{\mathbf{x}} (\eqn{\mathbf{x} \ge 0} by default) and the sign of the
#' slacks (\eqn{\mathbf{s} \ge 0}, \code{slack_sign = TRUE}) are passed to
#' \code{\link[rclsp]{clsp}} as \code{bounds} and \code{slack_sign}. They are
#' enforced exactly in both steps of CLSP (bounded-variable least squares in
#' Step 1, constraints in Step 2).
#'
#' The rows themselves are least-squares rows. If the constraints are
#' feasible within the numerical rank, they are met up to the numerical
#' tolerance (\code{rho} = 0); if they are infeasible, the misfit of the rows
#' is traded off in least squares (\code{rho} > 0), and an individual row may
#' still be met exactly. An inequality row is free on its feasible side (its
#' slack absorbs the difference) and a least-squares row on its infeasible
#' side.
#'
#' For \eqn{\alpha = 1} (the default), Step 2 returns the minimum-norm point
#' \eqn{(\mathbf{x}, \mathbf{s})}, i.e. the point with the smallest
#' \eqn{\|\mathbf{x}\|_2^2 + \|\mathbf{s}\|_2^2} among the bounded
#' least-squares solutions. All \eqn{\alpha} attain the same residual
#' \code{rho}; \eqn{\alpha} only selects among the equally well-fitting
#' solutions.
#'
#' Rows with \code{b_ub = Inf} impose no restriction and are dropped together
#' with their slacks. \code{b_ub = -Inf} (no \eqn{\mathbf{x}} satisfies the
#' row) and an infinite \code{b_eq} signal an \code{\link{lppinvError}};
#' \code{NA} and \code{NaN} right-hand sides are passed to
#' \code{\link[rclsp]{clsp}}, which signals a \code{clspError}.
#'
#' Version 3.1.0 of \pkg{rlppinv} implements the methodology of version
#' 5.1.0 of the Python package \pkg{pylppinv} (based on \pkg{pyclsp} 5.1.0
#' and \pkg{rclsp} 3.1.0).
#'
#' @param c numeric vector of length \eqn{p}, optional.
#'   Objective-function coefficients. Accepted for API parity with Python's
#'   \code{pylppinv} (and \code{scipy.optimize.linprog}); not used by CLSP.
#'
#' @param A_ub numeric matrix of size \eqn{i \times p}, optional.
#'   Matrix of inequality constraints
#'   \eqn{\mathbf{A}_{ub} \mathbf{x} \le \mathbf{b}_{ub}}. A vector is read
#'   as a single row, a list as a list of rows.
#'
#' @param b_ub numeric vector of length \eqn{i}, optional.
#'   Right-hand side for the inequality constraints. Rows with \code{Inf}
#'   impose no restriction and are dropped; \code{-Inf} signals an
#'   \code{lppinvError}.
#'
#' @param A_eq numeric matrix of size \eqn{j \times p}, optional.
#'   Matrix of equality constraints
#'   \eqn{\mathbf{A}_{eq} \mathbf{x} = \mathbf{b}_{eq}}. A vector is read
#'   as a single row, a list as a list of rows.
#'
#' @param b_eq numeric vector of length \eqn{j}, optional.
#'   Right-hand side for the equality constraints. \eqn{\pm}\code{Inf}
#'   signals an \code{lppinvError}, as do factors, dates or times
#'   (\code{Date}, \code{POSIXct}, \code{POSIXlt}, \code{difftime}) and
#'   complex numbers in \code{A_ub}, \code{b_ub}, \code{A_eq} and
#'   \code{b_eq}, also nested in lists (e.g. rows given as lists).
#'
#' @param ... Optional, named.
#'   Arguments passed to \code{\link[rclsp]{clsp}} (see the \pkg{rclsp}
#'   documentation), in particular:
#'   - \code{r}: number of refinement iterations (no effect without model
#'     rows \code{M}, which \code{lppinv()} does not build);
#'   - \code{Z}: symmetric idempotent matrix (projector) on
#'     \eqn{(\mathbf{x}, \mathbf{s})} for the Bott–Duffin inverse; with
#'     bounds or signed slacks, it must be diagonal (0/1);
#'   - \code{rcond}: relative cutoff on the singular values of the canonical
#'     matrix (\code{FALSE}: \code{sqrt(max(dim(A)) * eps)}; \code{TRUE}:
#'     \code{tolerance});
#'   - \code{iteration_limit}: maximum number of passes of the bounded
#'     least-squares step (default \code{50});
#'   - \code{final}: if \code{FALSE}, only the first step of CLSP is
#'     performed (default \code{TRUE});
#'   - \code{alpha}: regularization parameter, a single value in
#'     \eqn{[0, 1]} (0: Lasso, 1: Ridge, otherwise Elastic Net); \code{NULL}
#'     means 1. A vector of length > 1 or a list signals an
#'     \code{lppinvError};
#'   - \code{scale}: if \code{TRUE}, the columns of the canonical matrix are
#'     equilibrated;
#'   - \code{solver} and other arguments: \pkg{CVXR} solver and solver
#'     options for the second step.
#'
#'   The arguments \code{problem}, \code{C}, \code{S} and \code{M} are
#'   ignored, since LPPinv builds the canonical form itself (\code{b} cannot
#'   be passed, as it partially matches \code{b_ub} and \code{b_eq}).
#'   The arguments after \code{...} must be named in full.
#'
#' @param non_negative logical scalar, default = \code{TRUE}.
#'   If \code{TRUE}, a missing (\code{NA}) lower bound is replaced by 0, and
#'   negative bounds signal an \code{lppinvError}. If \code{FALSE}, no
#'   default nonnegativity is applied.
#'
#' @param bounds \code{NULL}, \code{numeric(2)}, a list of
#'   \code{numeric(2)} pairs or a \eqn{p \times 2} matrix.
#'   Bounds on the variables, passed to \code{\link[rclsp]{clsp}} as
#'   \code{bounds} and enforced exactly:
#'   - a single pair \code{c(low, high)} applies to all variables;
#'   - \code{NA} (\code{NULL} inside a list pair) denotes a missing side: a
#'     missing lower bound becomes 0 if \code{non_negative} is \code{TRUE},
#'     a missing upper bound is unbounded;
#'   - \eqn{\pm}\code{Inf} denotes an unbounded side; a \code{-Inf} lower
#'     bound (like any negative bound) requires \code{non_negative = FALSE},
#'     otherwise an \code{lppinvError} ("Negative lower or upper bounds are
#'     not allowed in linear programs.") is signaled;
#'   - a number too large for a double (e.g. \code{1e400}) is already read
#'     by R as \code{Inf}, i.e. an unbounded side (in pylppinv 5.1.0, the
#'     integer \code{10**400}, which has no float value, signals an
#'     error);
#'   - low = high fixes a variable.
#'
#'   If \code{NULL}, the bounds default to \code{c(0, NA)} for each variable
#'   (non-negativity) or, with \code{non_negative = FALSE}, to no bounds. An
#'   empty list or numeric vector, or a zero-row matrix, is rejected with an
#'   \code{lppinvError}; use \code{NULL} for default bounds.
#'
#' @param replace_value numeric scalar, \code{NA} or \code{NULL},
#'   default = \code{NA}.
#'   Final replacement value for any cell of the returned \code{x} that
#'   violates the bounds (\code{x_lb}, \code{x_ub}) by more than
#'   \code{tolerance} (a safeguard; the bounds are enforced exactly by CLSP).
#'   If \code{NULL}, no cell is replaced (as in rtmpinv).
#'
#' @param tolerance numeric scalar, default = \code{sqrt(.Machine$double.eps)}.
#'   Tolerance of CLSP (bounds and KKT conditions of the bounded first step,
#'   verification of the second step) and of the bounds in
#'   \code{replace_value}. \code{NULL} is the default.
#'
#' @param cond_tolerance numeric scalar or \code{NULL}, default = \code{NULL}.
#'   Singular-value cutoff for the custom condition number function.
#'   If \code{NULL}, the implementation uses an internal relative cutoff of
#'   1e-14.
#'
#' @param slack_sign logical scalar, default = \code{TRUE}.
#'   If \code{TRUE}, the slacks of the inequality rows must be \eqn{\ge 0},
#'   so that \eqn{\mathbf{A}_{ub}\mathbf{x} \le \mathbf{b}_{ub}} is free on
#'   its feasible side and a least-squares row on its infeasible side. If
#'   \code{FALSE}, the slacks are free and the inequality rows impose no
#'   restriction.
#'
#' @return
#' An object of class \code{"clsp"} containing the fitted CLSP model (see
#' \code{\link[rclsp]{clsp}}):
#' - \code{x}: the variables;
#' - \code{y}: the slacks of the inequality rows;
#' - \code{rho}: the smallest residual norm under the bounds on the system
#'   retained by the cutoff \code{rcond} (0 for constraints feasible within the
#'   numerical rank; \code{NULL} if \code{final = FALSE});
#' - \code{residual}: the residual norm of the returned \code{z} on the
#'   original rows;
#' - \code{status}: the outcome of both steps.
#'
#' An \code{\link{lppinvError}} is signaled if no complete constraint set
#' (\code{A_ub}, \code{b_ub}) or (\code{A_eq}, \code{b_eq}) is given; if a
#' matrix and its right-hand side have different numbers of rows, or \code{A_ub}
#' and \code{A_eq} different numbers of columns; if the number of bounds is
#' neither 1 nor the number of variables, or a bound is not a (low, high) pair;
#' for negative bounds with \code{non_negative = TRUE}; for \code{b_ub = -Inf}
#' or an infinite \code{b_eq}; if no row with a finite right-hand side remains;
#' for a vector or list of \code{alpha}; and for unnamed arguments in
#' \code{...}.
#'
#' @section Warnings and troubleshooting:
#' LPPinv issues no warnings of its own. The warnings of a fit come from rclsp:
#' - a bounded first step that did not converge: the CVXR fallback is then used
#'   (`status$step1` = *"bvls fallback"*), or the last feasible point is
#'   kept;
#' - a second step that fell back to `zhat` (`status$final` =
#'   *"fallback: <reason>"*);
#' - rows of a connected block of `A` that differ in scale by more than
#'   10^12 (the supported range of rclsp 3.1.0): the small rows are met only
#'   to the rounding of the large ones, also when the status is *"optimal"*.
#'
#' See the section *Warnings and Troubleshooting* of the rclsp README
#' (<https://github.com/econcz/rclsp>) for their meaning and remedies (e.g.
#' `scale = TRUE` for columns of very different magnitude, another
#' `solver`, a larger `iteration_limit` or `rcond`). The reliable
#' way to check a fit programmatically is `model$status`;
#' `options(warn = 2)` turns the warnings into errors.
#'
#' @section Limitations:
#' - **The objective is not optimized.** `c` is accepted for API
#'   parity with pylppinv but is not used. For constraints feasible within the
#'   numerical rank, LPPinv returns the minimum-norm feasible point (alpha = 1)
#'   or the feasible point closest to the anchor `zhat0` in the L1/L2 sense
#'   (alpha < 1), not the optimum of the LP. For the LP optimum, use an LP
#'   solver.
#' - **Soft constraint rows.** The inequality and equality rows are
#'   least-squares rows: for infeasible constraints, they are traded off against
#'   each other, and an individual row may still be met exactly. A
#'   hard-constraint mode is not implemented in rclsp. Only the bounds on x and
#'   the signs of the slacks are enforced exactly. A large row weight
#'   approximates a hard row at the cost of a larger kappa(`A`).
#' - **The norm includes the slacks.** The minimum-norm selection of Step
#'   2 (alpha = 1) minimizes ||x||^2 + ||s||^2, not ||x||^2 alone, so the result
#'   depends on how the inequality rows are scaled (with `scale = TRUE`, it is
#'   made in the scaled variables).
#' - **Numerical rank.** All steps use `A`_k, so a singular value
#'   below the cutoff `rcond` is treated as an exact zero, and rho is the
#'   smallest residual only within the numerical range of `A`. A feasible but
#'   ill-conditioned system can therefore be returned with rho > 0; check the
#'   residuals of the original rows.
#' - **Accuracy of Step 2.** The second step is verified to the tolerance
#'   tol_v = sqrt(`tolerance`) * s_u (feasibility, not optimality); values
#'   near an active bound may differ from the exact minimizer of Step 2 by a
#'   small multiple of the solver tolerance. A polished solution
#'   (`status$polish` = `TRUE`, with a diagonal `Z` for every alpha) is exact
#'   up to rounding within the supported range of row scales (see the rclsp
#'   README).
#' - **No model rows.** LPPinv has no model rows, so `r` > 1,
#'   `nrmse_partial`, `r2_partial`, `ttest(partial = TRUE)` and
#'   `cv_alpha()` have no effect or are not informative.
#' - **Dense linear algebra.** All matrices are dense, and every solve
#'   computes an SVD of the (i + j) x (p + i) canonical matrix and passes it to
#'   CVXR, so time and memory grow quickly with the number of variables (see the
#'   rclsp README).
#'
#' @references
#' Bolotov, I. (2025). CLSP: Linear Algebra Foundations of a Modular
#' Two-Step Convex Optimization-Based Estimator for Ill-Posed Problems.
#' \emph{Mathematics}, \emph{13}(21), 3476. \doi{10.3390/math13213476}
#'
#' @seealso \link[rclsp]{clsp}, \code{\link{lppinvError}},
#'   \link[CVXR]{CVXR-package}
#'
#' @examples
#' # LPRLS/QPRLS, based on an underdetermined problem with x >= 0
#'
#' set.seed(123456789)
#'
#' # sample (dataset): underdetermined LP/QP matrices and right-hand sides
#' # that may be inconsistent with them
#' A_ub   <- matrix(rnorm(50 * 500), nrow = 50L)
#' A_eq   <- matrix(rnorm(25 * 500), nrow = 25L)
#' b_ub   <- rnorm(50)
#' b_eq   <- rnorm(25)
#' model  <- lppinv(
#'               A_ub = A_ub, A_eq = A_eq, b_ub = b_ub, b_eq = b_eq,
#'               non_negative = TRUE,      # x >= 0 (default)
#'               r = 1L,                   # a solution without refinement
#'               alpha = 1.0               # unique, minimum-norm (alpha = 1)
#'           )
#'
#' # results
#' x      <- as.numeric(model$x)
#' s      <- as.numeric(model$y)          # slacks of the A_ub rows
#' cat("status:", model$status$step1, "/", model$status$final, "\n")
#' cat("x hat: min =", round(min(x), 4), " max =", round(max(x), 4),
#'     " zeros =", sum(x == 0), "of", length(x), "\n")
#' cat("slacks: min =", round(min(s), 4), "\n")
#' cat(sprintf("rho = %.1e  residual = %.1e\n", model$rho, model$residual))
#' cat(sprintf("max(A_ub %%*%% x - b_ub) = %.1e\n", max(A_ub %*% x - b_ub)))
#' cat(sprintf("max|A_eq %%*%% x - b_eq| = %.1e\n",
#'             max(abs(A_eq %*% x - b_eq))))
#'
#' print(summary(model))
#'
#' # LP: maximize x1 + 2 x2 subject to x1 + x2 <= 4, x1 - x2 <= 1,
#' # x1 + 3 x2 <= 9, x >= 0
#'
#' c      <- c(-1, -2)                    # an LP solver minimizes c'x
#' A_ub   <- rbind(c(1,  1),
#'                 c(1, -1),
#'                 c(1,  3))
#' b_ub   <- c(4, 1, 9)
#' # the LP optimum (a vertex), e.g. by an LP solver
#' x_lp   <- c(1.5, 2.5)
#' # c is accepted, but not used
#' model  <- lppinv(c = c, A_ub = A_ub, b_ub = b_ub)
#'
#' # results
#' cat("LP:     x =", round(x_lp, 4), "  c'x =", round(sum(c * x_lp), 4), "\n")
#' cat("lppinv: x =", round(as.numeric(model$x), 4),
#'     "  c'x =", round(sum(c * model$x), 4), "\n")
#' cat("slacks s = b_ub - A_ub %*% x:", round(as.numeric(model$y), 4), "\n")
#' cat(sprintf("rho = %.1e  status: %s\n", model$rho, model$status$final))
#'
#' # Infeasible constraints: x1 + x2 <= 1 and x1 + x2 = 3, x >= 0
#'
#' A_ub   <- matrix(c(1, 1), 1L)
#' b_ub   <- 1
#' A_eq   <- matrix(c(1, 1), 1L)
#' b_eq   <- 3
#' for (weight in c(1, 1e3)) {            # weight of the equality row
#'   model <- lppinv(A_ub = A_ub, b_ub = b_ub,
#'                   A_eq = weight * A_eq, b_eq = weight * b_eq)
#'   x     <- as.numeric(model$x)
#'   cat(sprintf("weight = %g: x = [%s], x1 + x2 = %.4f, s = %.4f\n", weight,
#'               paste(round(x, 4), collapse = " "), sum(x), model$y[1, 1]))
#'   cat(sprintf(paste0(
#'     "  rho = %.4f, residual = %.4f, step1 = %s, final = %s, ",
#'     "kappaA = %.1f\n"), model$rho, model$residual,
#'     model$status$step1, model$status$final, model$kappaA))
#' }
#'
#' # Bounds and slack signs: x1 + x2 + x3 <= 2, x1 - x3 = 0.5, x2 = 2.5
#' # (infeasible for x >= 0)
#'
#' A_ub   <- matrix(c(1, 1, 1), 1L)
#' b_ub   <- 2
#' A_eq   <- rbind(c(1, 0, -1),
#'                 c(0, 1,  0))
#' b_eq   <- c(0.5, 2.5)
#' cases  <- list("x >= 0 (default)      " = list(),
#'                "x2 <= 2, x3 = 0.25    " =
#'                  list(bounds = list(c(0, NA), c(0, 2), c(0.25, 0.25))),
#'                "x >= 0, free slack    " = list(slack_sign = FALSE),
#'                "x unbounded, s >= 0   " = list(non_negative = FALSE))
#' for (label in names(cases)) {
#'   model <- do.call(lppinv, c(list(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq,
#'                                   b_eq = b_eq), cases[[label]]))
#'   x     <- as.numeric(model$x)
#'   cat(sprintf("%s: x = [%s], s = %7.4f, rho = %.4f\n", label,
#'               paste(sprintf("%.4f", x), collapse = " "), model$y[1, 1],
#'               model$rho))
#'   cat(sprintf("%24sA_ub %%*%% x = %.4f, A_eq %%*%% x = [%s]\n", "",
#'               A_ub %*% x,
#'               paste(sprintf("%.4f", A_eq %*% x), collapse = " ")))
#' }
#'
#' # Step 2: alpha selects among the equally well-fitting solutions (x >= 0,
#' # inconsistent rows); x = vec(X) row by row, X 3 x 3: row sums
#' # [1, 10, 10] and column sums [1, 10, 11] (21 vs 22), trace(X) <= 5
#'
#' A_eq   <- rbind(kronecker(diag(3), matrix(1, 1L, 3L)),  # row sums
#'                 kronecker(matrix(1, 1L, 3L), diag(3)))  # column sums
#' b_eq   <- c(1, 10, 10, 1, 10, 11)
#' A_ub   <- matrix(as.numeric(diag(3)), 1L)               # trace
#' b_ub   <- 5
#' # Lasso, Elastic Net, Ridge
#' for (alpha in c(0, 0.5, 1)) {
#'   model <- lppinv(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq, b_eq = b_eq,
#'                   alpha = alpha)
#'   cat(sprintf(
#'     "alpha = %.1f: rho = %.4f, residual = %.4f, solver = %s, final = %s\n",
#'     alpha, model$rho, model$residual, model$status$solver,
#'     model$status$final))
#'   print(round(matrix(model$x, 3L, byrow = TRUE), 4))
#' }
#' cat("trace slack s =", round(model$y[1, 1], 4), "\n")
#' tryCatch(lppinv(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq, b_eq = b_eq,
#'                 alpha = c(0, 1)),
#'          lppinvError = function(e)
#'            cat("lppinvError:", conditionMessage(e), "\n"))
#'
#' # Reading the results: status, Step 1 vs Step 2, summary and a bootstrap
#' # t-test
#'
#' set.seed(123456789)
#' A_ub   <- abs(matrix(rnorm(10 * 40), nrow = 10L))  # A_ub x >= 0 if x >= 0
#' b_ub   <- runif(10, 1, 2)
#' A_eq   <- matrix(rnorm(5 * 40), nrow = 5L)
#' b_eq   <- as.numeric(A_eq %*% runif(40))           # consistent with x >= 0
#' b_ub[1] <- -1                                      # infeasible first row
#' model  <- lppinv(A_ub = A_ub, b_ub = b_ub, A_eq = A_eq, b_eq = b_eq)
#'
#' # results
#' for (key in names(model$status)) {
#'   val  <- model$status[[key]]
#'   cat(sprintf("%-12s:", key),
#'       if (is.null(val)) "NULL" else format(val), "\n")
#' }
#' cat(sprintf("rho = %.6f  residual = %.6f\n", model$rho, model$residual))
#' cat(sprintf("||zhat|| (Step 1) = %.6f  ||z|| (Step 2) = %.6f\n",
#'             sqrt(sum(model$zhat^2)), sqrt(sum(model$z^2))))
#' cat(sprintf("violation of the first row: %.6f\n",
#'             sum(A_ub[1, ] * model$x) - b_ub[1]))
#'
#' print(summary(model))
#'
#' cat("  Bootstrap t-test:\n")
#' tt     <- rclsp::ttest(model, sample_size = 30L, seed = 123456789L)
#' for (kw in names(tt)) cat(sprintf("    %s: %.6f\n", kw, tt[[kw]]))
#'
#' @export
lppinv <- function(c=NULL, A_ub=NULL, b_ub=NULL, A_eq=NULL, b_eq=NULL, ...,
                   non_negative=TRUE, bounds=NULL, replace_value=NA_real_,
                   tolerance=sqrt(.Machine$double.eps), cond_tolerance=NULL,
                   slack_sign=TRUE) {
  # data, not code: do.call() would evaluate an unevaluated expression
  lang <- Filter(is.language,
                 c(mget(setdiff(names(formals()), "..."), environment()),
                   list(...)))
  if (length(lang))
    stop(.error(sprintf("%s must be data, not an unevaluated expression.",
                        names(lang)[1L])))
  # NULL: the default, also for the bound check of x
  if (is.null(tolerance))
    tolerance <- sqrt(.Machine$double.eps)
  # scalar options, validated before any use
  for (name in c("non_negative", "slack_sign")) {
    v <- get(name)
    if (!((is.logical(v) && length(v) == 1L && !is.na(v)) ||
          (is.numeric(v) && length(v) == 1L && v %in% c(0, 1))))
      stop(.error(sprintf("%s must be TRUE or FALSE.", name)))
  }
  if (!is.null(replace_value) &&
      !((is.numeric(replace_value) || identical(replace_value, NA)) &&
        length(replace_value) == 1L))
    stop(.error("replace_value must be NULL, NA or a number."))
  # at least one complete constraint set (A_ub, b_ub) or (A_eq, b_eq), and
  # no matrix without its right-hand side (or vice versa)
  if (!(((!is.null(A_ub) && !is.null(b_ub)) ||
         (!is.null(A_eq) && !is.null(b_eq))) &&
        !xor(is.null(A_ub), is.null(b_ub)) &&
        !xor(is.null(A_eq), is.null(b_eq))))
    stop(.error(paste0("At least one complete constraint set (A_ub, b_ub) ",
                       "or (A_eq, b_eq) must be provided.")))
  if (!is.null(A_ub)) {
    A_ub <- .as.rows(A_ub, "A_ub")
    b_ub <- .as.rhs(b_ub, "b_ub")
    if (any(is.infinite(b_ub) & b_ub < 0))             # A_ub x <= -Inf
      stop(.error(paste0("b_ub must not contain -Inf (no x satisfies ",
                         "A_ub %*% x <= -Inf).")))
    if (nrow(A_ub) != nrow(b_ub))
      stop(.error(sprintf(paste0("A_ub and b_ub must have the same number ",
                                 "of rows: %d vs %d."), nrow(A_ub),
                          nrow(b_ub))))
    n_vars <- ncol(A_ub)                               # number of variables
  }
  if (!is.null(A_eq)) {
    A_eq <- .as.rows(A_eq, "A_eq")
    b_eq <- .as.rhs(b_eq, "b_eq")
    if (any(is.infinite(b_eq)))                        # A_eq %*% x = +-Inf
      stop(.error("b_eq must not contain Inf or -Inf."))
    if (nrow(A_eq) != nrow(b_eq))
      stop(.error(sprintf(paste0("A_eq and b_eq must have the same number ",
                                 "of rows: %d vs %d."), nrow(A_eq),
                          nrow(b_eq))))
    n_vars <- ncol(A_eq)                               # number of variables
  }

  # (bounds), (b) Normalize the bounds, construct the right-hand side
  bounds <- .lp.bounds(bounds, n_vars, non_negative)   # x >= 0 by default
  b      <- matrix(numeric(0L), ncol=1L)
  if (!is.null(b_ub)) b <- rbind(b, b_ub)
  if (!is.null(b_eq)) b <- rbind(b, b_eq)

  # (C), (S) Construct conformable blocks for the design matrix A
  if (!is.null(A_ub) && !is.null(A_eq)) if (ncol(A_ub) != ncol(A_eq))
    stop(.error(sprintf(paste0("A_ub and A_eq must have the same number of ",
                               "columns: %d vs %d."), ncol(A_ub),
                        ncol(A_eq))))
  C <- matrix(numeric(0L), nrow=0L, ncol=n_vars)
  S <- matrix(numeric(0L), nrow=0L, ncol=0L)
  if (!is.null(A_ub)) {
    C <- A_ub
    S <- diag(1, nrow=nrow(A_ub))
  }
  if (!is.null(A_eq)) {
    C <- rbind(C, A_eq)
    S <- rbind(S, matrix(0, nrow=nrow(A_eq), ncol=ncol(S)))
  }

  # (result) Perform the estimation
  stopifnot(nrow(C) == nrow(S), nrow(C) == nrow(b))
  dots <- list(...)
  if (length(dots) > 0L && (is.null(names(dots)) || any(names(dots) == "")))
    stop(.error("Arguments passed in ... must be named."))
  alpha <- dots$alpha
  if (is.list(alpha) || length(alpha) > 1L)
    stop(.error(paste0("alpha must be a single value in [0, 1]; selection ",
                       "by NRMSE was removed in 5.0.0.")))
  dots <- dots[setdiff(names(dots), c("problem", "C", "S", "M", "b"))]

  # drop the rows with b_ub = Inf and their slack columns
  finite_rows  <- !(b[, 1L] %in% Inf)
  nonzero_cols <- colSums(S[finite_rows, , drop=FALSE] != 0) > 0
  if (!any(finite_rows))
    stop(.error(paste0("At least one constraint with a finite right-hand ",
                       "side must be provided.")))
  result <- do.call(rclsp::clsp, c(list(problem="general",
                                        C=C[finite_rows, , drop=FALSE],
                                        S=S[finite_rows, nonzero_cols,
                                            drop=FALSE],
                                        b=b[finite_rows, , drop=FALSE],
                                        bounds=bounds,
                                        slack_sign=slack_sign,
                                        tolerance=tolerance,
                                        cond_tolerance=cond_tolerance),
                                   dots))

  # (result) Replace out-of-bound values with replace_value
  # NULL: no cell is replaced (as in rtmpinv), not NA
  if (!is.null(replace_value)) {
    x        <- result$x
    out      <- which((x < result$x_lb - tolerance) |
                      (x > result$x_ub + tolerance))
    x[out]   <- replace_value
    result$x <- x
  }

  result
}
################################################################################
# Ancillary functions
################################################################################
.no.factor <- function(x, name) {
  # a factor would become its level codes (factor(c("red", "blue")) as 2,
  # 1), a date or time (Date, POSIXct, POSIXlt, difftime) the days or
  # seconds since 1970 (or a count in the units of a difftime), and a
  # complex number its real part; they signal an lppinvError at any depth of
  # a list or a data frame (the rows list(list(1 + 2i, 0), ...) lost their
  # imaginary parts, list(list(factor(2), 0), ...) became level codes)
  walk <- function(v) {
    if (is.factor(v))
      stop(.error(sprintf("%s must be numeric, not a factor.", name)))
    if (inherits(v, c("Date", "POSIXt", "difftime")))  # (POSIXlt: a list)
      stop(.error(sprintf(paste0("%s must be numeric, not a date or time ",
                                 "(convert it to numbers explicitly)."),
                          name)))
    if (is.complex(v))
      stop(.error(sprintf("%s must be real, not complex.", name)))
    if (is.list(v)) for (e in v) walk(e)
  }
  walk(x)
  invisible(NULL)
}
.as.rhs <- function(b, name="b") {
  # a right-hand side as a column; complex values and lists that are not
  # single numbers (a ragged list cannot be coerced) signal an lppinvError
  if (is.complex(b) || (is.list(b) && any(vapply(b, is.complex, NA))))
    stop(.error(sprintf("%s must be real, not complex.", name)))
  .no.factor(b, name)
  if (is.list(b) && !all(vapply(b, function(e) (is.numeric(e) ||
                                 is.logical(e)) && length(e) == 1L, NA)))
    stop(.error(sprintf("%s must be a numeric vector.", name)))
  # e.g. a function
  tryCatch(matrix(as.numeric(unlist(b)), ncol=1L), error=function(e)
    stop(.error(sprintf("%s must be a numeric vector.", name))))
}
.as.rows <- function(A, name="A") {
  # a matrix, a data frame, a list of rows or a vector (one row) as a matrix;
  # complex values and rows of unequal length (rbind() would recycle them)
  # signal an lppinvError
  if (is.complex(A) || (is.list(A) && any(vapply(A, is.complex, NA))))
    stop(.error(sprintf("%s must be real, not complex.", name)))
  .no.factor(A, name)
  if (is.list(A) && !is.data.frame(A) &&
      length(unique(vapply(A, length, 1L))) > 1L)
    stop(.error(sprintf("%s must have rows of equal length.", name)))
  # e.g. a function or an environment
  tryCatch({
    if      (is.data.frame(A)) A <- as.matrix(A)
    else if (is.list(A))       A <- do.call(rbind, lapply(A, as.numeric))
    if (is.null(dim(A)))       A <- matrix(A, nrow=1L)
    A <- as.matrix(A)
    storage.mode(A) <- "double"
    A
  }, error=function(e)
    stop(.error(sprintf("%s must be a numeric matrix.", name))))
}
.lp.bounds <- function(bounds, n_vars, non_negative) {
  # normalize bounds to an n_vars x 2 matrix (NA = unbounded side)
  lo0    <- if (isTRUE(non_negative)) 0 else NA_real_
  scalar <- function(v) is.null(v) || ((is.numeric(v) || is.logical(v)) &&
                                       length(v) == 1L)
  is_two <- function(v) (is.list(v) && length(v) == 2L &&
                         all(vapply(v, scalar, logical(1L)))) ||
                        ((is.numeric(v) || is.logical(v)) &&
                         is.null(dim(v)) && length(v) == 2L)
  pair   <- function(v) {
    if (!is_two(v)) stop(.error(msg))
    if (is.list(v)) vapply(v, function(s) if (is.null(s)) NA_real_ else
                             as.numeric(s), numeric(1L))
    else            as.numeric(v)
  }
  if (is.null(bounds)) bounds <- c(lo0, NA_real_)
  msg    <- "Each bounds element must be a (low, high) pair."
  pairs  <- if (is.matrix(bounds)) {
              if (ncol(bounds) != 2L) stop(.error(msg))
              lapply(seq_len(nrow(bounds)), function(k) bounds[k, ])
            } else if (is_two(bounds)) list(bounds)
            else if (is.list(bounds)) bounds
            else stop(.error(msg))
  if (length(pairs) != 1L && length(pairs) != n_vars)
    stop(.error(sprintf(paste0("Bounds length %d does not match number of ",
                               "variables %d."), length(pairs), n_vars)))
  lohi   <- matrix(unlist(lapply(pairs, pair)), ncol=2L, byrow=TRUE)
  lohi   <- lohi[rep_len(seq_len(nrow(lohi)), n_vars), , drop=FALSE]
  if (isTRUE(non_negative) && any(!is.na(lohi) & lohi < 0))
    stop(.error(paste0("Negative lower or upper bounds are not allowed in ",
                       "linear programs.")))
  miss   <- is.na(lohi[, 1L]) & !is.nan(lohi[, 1L])    # NA lower: 0 if x >= 0
  lohi[miss, 1L] <- lo0
  lohi
}
# an extra line to even the total number
