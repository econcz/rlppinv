## Resubmission

This resubmission of 3.1.0 fixes the NOTE on the HTML manual of the
incoming pre-tests of 5 Dec 2026 (rlppinv_3.1.0_20261205_220423): the help
page of `lppinv()` wrote the status `"fallback: <reason>"` in roxygen
markdown emphasis, which passed `<reason>` to the HTML manual as a tag. It is
now a code span (`\code{"fallback: <reason>"}`), as in rclsp. The NOTE on the
possibly misspelled word "Bolotov" is a false positive: it is the author's
surname in the reference in Description. rclsp 3.1.0 is now on CRAN.

## Submission

This is a major update of rlppinv (3.1.0; the version on CRAN is 2.0.0, and
version 3.0.0 was not submitted). Version 3.1.0 implements the methodology
of version 5.1.0 of the Python implementation (pylppinv) and requires
rclsp (>= 3.1.0), which was submitted first: bounds and non-negativity are
enforced exactly, the inequality slacks are signed, and the canonical form
contains only the constraint rows. The changes, including the breaking ones,
are listed in NEWS.md under 3.0.0 and 3.1.0.

## R CMD check results

0 errors | 0 warnings | 0 notes (locally)

* Checked locally with `R CMD check --as-cran`, including the PDF manual,
  on macOS (arm64), R 4.5.3, rclsp 3.1.0, CVXR 1.9.3, S7 1.0.0,
  highs 1.15.1.2.
* The test suite also passes with R 4.5.3 on Windows 11 and on Linux
  (aarch64).
* The incoming pre-tests are expected to show one NOTE, "Possibly
  misspelled words in DESCRIPTION: Bolotov": it is the author's surname in
  the method reference, which is new in the Description of this version.

## Reverse dependencies

There are no reverse dependencies.
