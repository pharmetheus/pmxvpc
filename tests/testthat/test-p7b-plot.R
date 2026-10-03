# Plotting a binless or smoothed VPC with an empty percentile band.

g_draw <- function(g) {
  pdf(NULL)
  on.exit(dev.off())
  print(g)
  invisible(TRUE)
}

test_that("vpcplot() draws a binless VPC whose percentile band is empty (all NA)", {
  d <- sim_small(nid = 40, nrep = 30)
  for (p in c(0.5, 0.8)) {
    v <- g_base(d$od, d$sd) %>%
      censoring(lloq = quantile(d$od$DV, p)) %>%
      binless(optimize = FALSE, lambda = g_L) %>%
      vpcstats()
    expect_true(v$stats[, any(all(is.na(lo) | is.na(hi))), by = qname][, any(V1)])
    expect_error(g_draw(vpcplot(v)), NA, label = paste("LLOQ at quantile", p))
    expect_error(g_draw(vpcplot(v, facet = TRUE)), NA, label = paste("facet, LLOQ at", p))
  }
})

test_that("a band that is empty in one stratum only is left out of that panel", {
  d <- sim_small(nid = 40, nrep = 30)
  # GRP B is 20 times higher, so the lower percentiles of GRP A only are
  # below the LLOQ everywhere
  d$od[GRP == "B", DV := DV * 20]
  d$sd[GRP == "B", DV := DV * 20]
  lloq <- quantile(d$od[GRP == "A"]$DV, 0.8)
  o <- g_base(d$od, d$sd) %>%
    stratify(~GRP) %>%
    censoring(lloq = lloq)
  v <- o %>%
    binless(optimize = FALSE, lambda = g_L) %>%
    vpcstats()
  na <- v$stats[, .(empty = all(is.na(lo) | is.na(hi))), by = .(GRP, qname)]
  expect_true(any(na$empty))
  expect_false(all(na$empty))
  expect_error(g_draw(vpcplot(v)), NA)
  expect_error(g_draw(vpcplot(v, facet = TRUE)), NA)
  # the smoothed binned VPC has the same guard
  vb <- o %>%
    binning(bin = TIME) %>%
    vpcstats()
  nab <- vb$stats[, .(empty = all(is.na(lo) | is.na(hi))), by = .(GRP, qname)]
  expect_true(any(nab$empty) && !all(nab$empty))
  expect_error(g_draw(vpcplot(vb, smooth = TRUE)), NA)
  expect_error(g_draw(vpcplot(vb, smooth = TRUE, facet = TRUE)), NA)
})
