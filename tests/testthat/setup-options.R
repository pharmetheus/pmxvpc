# Many tests use a handful of replicates for speed. simulated() warns about
# fewer than 20 (internal option, not a user feature); switch the warning off
# for the suite. The AE10 tests turn it back on with withr::local_options().
options(pmxvpc.min_replicates_warning = FALSE)
