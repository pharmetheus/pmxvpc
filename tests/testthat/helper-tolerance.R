# Tolerance for snapshots of anything fitted by binless().
#
# binless() fits percentile curves with quantreg::rqss(). Quantile-regression
# solutions are often not unique, so different machines and package versions
# can settle on different, equally valid solutions even with lambda fixed.
# Measured against CI on 30 Sep 2026: mean relative difference 4e-5 to 2e-4,
# and up to 1% at single points. Snapshots are recorded locally and checked
# strictly there (this is what protects refactoring); on CI they are checked
# loosely, as a sanity net.
binless_tol <- function() {
  if (identical(Sys.getenv("CI"), "true")) 1e-3 else 1e-6
}

# The binless reference files were recorded on another machine and reproduce
# here only to about 1e-4, so the strict local check for them is 1e-4.
binless_ref_tol <- function() {
  if (identical(Sys.getenv("CI"), "true")) 1e-3 else 1e-4
}
