# Ancillary functions of the test suite (ported from tests/test_lppinv.py of
# pylppinv 5.1.0; the random problems and their scipy/CLARABEL references
# are read from fixtures/lp_cases.R)
TOL      <- 1e-8                                       # numerical tolerance
A_UB     <- rbind(c(1,  1),                            # small LP
                  c(1, -1))
B_UB     <- c(4, 1)
A_EQ     <- matrix(c(1, 2), 1L)
B_EQ     <- 5

.close <- function(a, b, tol=TOL)
  isTRUE(all(abs(as.numeric(a) - as.numeric(b)) <= tol))

.canonical <- function(A_ub, b_ub, A_eq, b_eq) {
  # [A_ub | I; A_eq | 0] and [b_ub; b_eq]
  n_ub <- if (is.null(A_ub)) 0L else nrow(A_ub)
  n    <- ncol(if (is.null(A_ub)) A_eq else A_ub)
  A    <- matrix(0, 0L, n + n_ub)
  if (!is.null(A_ub)) A <- rbind(A, cbind(A_ub, diag(1, n_ub)))
  if (!is.null(A_eq)) A <- rbind(A, cbind(A_eq, matrix(0, nrow(A_eq), n_ub)))
  list(A=A, b=c(b_ub, b_eq))
}

.lp <- function(...) {                                 # small LP, x >= 0
  args <- utils::modifyList(list(A_ub=A_UB, b_ub=B_UB, A_eq=A_EQ, b_eq=B_EQ),
                            list(...))
  do.call(lppinv, args)
}

.fit <- function(cs, ...)                              # fit a fixture case
  lppinv(A_ub=cs$A_ub, b_ub=cs$b_ub, A_eq=cs$A_eq, b_eq=cs$b_eq, ...)
