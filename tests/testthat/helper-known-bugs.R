# Known bugs: tests assert the correct behaviour. Until the bug is fixed they
# are wrapped so the suite stays green, and they turn red if the bug is fixed
# without removing the wrapper. Set PMXVPC_KNOWN_BUGS=run to see them fail.
expect_known_bug <- function(code, id) {
  if (identical(Sys.getenv("PMXVPC_KNOWN_BUGS"), "run")) {
    code
  } else {
    testthat::expect_failure(code, message = NULL)
  }
}
