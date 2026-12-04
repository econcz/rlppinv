#' Conditions signaled by LPPinv
#'
#' @description
#' Malformed or incompatible inputs of \code{\link{lppinv}} are signaled as
#' R conditions of class \code{c("lppinvError", "error", "condition")} (the
#' counterpart of \code{LPPinvInputError} in the Python package
#' \pkg{pylppinv}). They can be caught selectively, e.g.
#' \code{tryCatch(lppinv(...), lppinvError = function(e) ...)}. The
#' condition carries the elements \code{message} and \code{code}
#' (\code{NULL} unless an error code is given).
#'
#' Errors detected by the underlying CLSP estimator (e.g. lo > hi in
#' \code{bounds}, \code{NA} or \code{NaN} entries, an invalid scalar
#' \code{alpha} or \code{Z}) are conditions of class \code{"clspError"} (see
#' \code{\link[rclsp]{clspError}}). Warnings are issued only by \pkg{rclsp}
#' (a bounded first step that did not converge, a second step that fell back
#' to \code{zhat}, rows of a connected block of the canonical matrix that
#' differ in scale by more than 10^12); the outcome of a fit is recorded in
#' its \code{status}.
#'
#' @section Messages:
#' - **At least one complete constraint set (A_ub, b_ub) or (A_eq, b_eq)
#'   must be provided.** Neither pair is given, or a matrix without its
#'   right-hand side (or vice versa).
#' - **A_ub and b_ub must have the same number of rows: .... / A_eq and
#'   b_eq must have the same number of rows: ....** Non-conformable right-hand
#'   side.
#' - **A_ub and A_eq must have the same number of columns: ....**
#'   Different numbers of variables.
#' - **b_ub must not contain -Inf (no x satisfies A_ub \%*\% x <=
#'   -Inf). / b_eq must not contain Inf or -Inf.** An impossible constraint; it
#'   is not dropped, since that would hide the infeasibility.
#' - **At least one constraint with a finite right-hand side must be
#'   provided.** All rows have `b_ub` = `Inf`.
#' - **Bounds length ... does not match number of variables .... / Each
#'   bounds element must be a (low, high) pair.** Malformed `bounds`, including
#'   empty lists, zero-length numeric vectors and zero-row matrices.
#' - **Negative lower or upper bounds are not allowed in linear
#'   programs.** A negative bound (including `-Inf`) with
#'   `non_negative = TRUE`; use `non_negative = FALSE`.
#' - **alpha must be a single value in \[0, 1\]; selection by NRMSE was
#'   removed in 5.0.0.** A vector or list of alpha (the version refers to
#'   pylppinv/pyclsp 5.0.0, i.e. rlppinv 3.0.0).
#' - **Arguments passed in ... must be named.** An unnamed (positional)
#'   argument after `b_eq`.
#' - **non_negative must be TRUE or FALSE. / slack_sign must be TRUE or
#'   FALSE. / replace_value must be NULL, NA or a number.** A malformed scalar
#'   option (e.g. `NA` or a vector).
#' - **A_eq must be data, not an unevaluated expression.** (likewise the
#'   other arguments) An unevaluated expression, e.g. `quote(x)`, which
#'   `do.call()` would evaluate.
#' - **A_ub must be a numeric matrix. / A_ub must have rows of equal
#'   length. / b_ub must be a numeric vector.** (likewise `A_eq`, `b_eq`)
#'   Data that cannot be read as a matrix or a vector, e.g. a function or an
#'   environment, or rows of unequal length (which `rbind()` would recycle).
#' - **A_eq must be numeric, not a factor. / A_eq must be real, not
#'   complex.** (likewise `A_ub`, `b_ub`, `b_eq`) A factor, which would
#'   become its level codes (`b_eq = factor(c("red", "blue"))` gave x = (2, 1)),
#'   or a complex number, which would lose its imaginary part. This holds also
#'   at any depth of a list or a data frame (rows given as lists,
#'   `list(list(factor(2), 0), ...)` or `list(list(1 + 2i, 0), ...)`,
#'   bypassed the check of the outer list).
#' - **A_eq must be numeric, not a date or time (convert it to numbers
#'   explicitly).** (likewise `A_ub`, `b_ub`, `b_eq`) A `Date`,
#'   `POSIXct`, `POSIXlt` or `difftime`, also at any depth of a list
#'   or a data frame (rows given as lists of dates were read as days before). It
#'   would become its days or seconds since 1970 (the same dates gave x =
#'   (20454, 20455) as `Date`).
#' - **argument 1 matches multiple formal arguments** An abbreviated
#'   argument name that matches several arguments, e.g. `lppinv(A = ...)` for
#'   `A_ub` and `A_eq`. R matches the names before `lppinv()` runs, so
#'   this is R's own *simpleError*, not an `lppinvError`; use the full
#'   names.
#'
#' @examples
#' e <- tryCatch(lppinv(A_ub = diag(2), b_ub = c(1, -Inf)),
#'               lppinvError = function(e) e)
#' class(e)
#' conditionMessage(e)
#'
#' @name lppinvError
#' @aliases lppinvError
NULL
.error <- function(message="An error occurred in LPPinv", code=NULL) {
  full <- if (is.null(code)) message else sprintf("%s [Code: %s]", message,
                                                  as.character(code))
  structure(class=c("lppinvError", "error", "condition"),
            list(message=full, call=NULL, code=code))
}
# an extra line to even the total number
