# Shared by the tests of binless() guards (test-p7b-*.R).
g_base <- function(od, sd) {
  simulated(observed(od, x = TIME, yobs = DV), sd, ysim = DV)
}
g_L <- c(2, 2, 2)
