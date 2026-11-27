## Submission

This is a major update of rlppinv (3.0.0, previously 2.0.0). Version 3.0.0
implements the methodology of version 5.0.0 of the Python implementation
(pylppinv, based on pyclsp 5.0.0) and requires rclsp >= 3.0.0, which is
submitted at the same time: bounds and non-negativity are enforced exactly,
the inequality slacks are signed, and the canonical form contains only the
constraint rows. The changes, including the breaking ones, are listed in
NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes

* Checked locally with `R CMD check --as-cran --no-manual` on macOS (arm64),
  R 4.5.3, rclsp 3.0.0 (which requires CVXR >= 1.9.3), CVXR 1.9.3,
  S7 1.0.0.

