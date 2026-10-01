# Thins the example files in inst/extdata (done once, for pmxvpc 1.2.0).
#
# The files read by the tests and the vignettes were 439 MB. This script keeps
# the first `nrep` replicates of each simulation table and, for REP-data, a
# stratified sample of the subjects, and writes every number in its shortest
# exact form (no padding, no trailing zeros). The files keep their names, their
# columns and their header lines, so pmxdata reads them as before.
#
# It is documentation of how the files were made: it needs the original
# extdata, which is in the git history before this change, e.g.
#   git archive 9f65976 inst/extdata | tar -x -C <src>
# Run it as: Rscript data-raw/thin-extdata.R <src>/inst/extdata inst/extdata

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
src <- args[1]
dst <- args[2]

# rcVPC: 50 replicates, enough for a stable 90% interval of the simulated
# percentiles; four tables of 50 replicates are about 8 MB.
nrep <- 50
rows_per_rep <- 675 # records per replicate, the same as the rows of xptab1.csv

# The shortest string that reads back as the same double; other tokens
# (NaN, text) are kept, trimmed.
compact <- function(x) {
  n <- suppressWarnings(as.numeric(x))
  trimws(ifelse(is.na(n), x, sprintf("%.15g", n)))
}

# Comma separated table without a header, first `n` rows.
thin_csv <- function(file, n = Inf, header_lines = 0) {
  lines <- if (header_lines > 0) readLines(file.path(src, file), header_lines)
  d <- fread(file.path(src, file),
    header = FALSE, colClasses = "character", skip = header_lines,
    nrows = n
  )
  d <- d[, lapply(.SD, compact)]
  out <- file.path(dst, file)
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  if (header_lines > 0) writeLines(lines, out)
  fwrite(d, out, col.names = FALSE, quote = FALSE, append = header_lines > 0)
}

dir.create(file.path(dst, "rcVPC"), showWarnings = FALSE, recursive = TRUE)
file.copy(file.path(src, "rcVPC", "FactorsColors.csv"), file.path(dst, "rcVPC"),
  overwrite = TRUE
)
thin_csv("rcVPC/xptab1.csv", header_lines = 2)
for (f in c("vpctab2", "vpctab2a", "vpctab3", "vpctab3a")) {
  thin_csv(file.path("rcVPC", paste0(f, ".csv")), n = nrep * rows_per_rep)
}

# REP-data: whitespace separated NONMEM tables with two header lines.
set.seed(20260101)
x <- fread(file.path(src, "REP-data", "xptab7"), skip = 1, colClasses = "character")
v <- fread(file.path(src, "REP-data", "vpctab7"), skip = 1, colClasses = "character")
ids <- unique(x[, .(ID, STUDYID)])
keep <- ids[, .SD[sample(.N, min(.N, max(8, ceiling(0.15 * .N))))], by = STUDYID]$ID
write_nm <- function(d, name) {
  hdr <- readLines(file.path(src, "REP-data", name), 2)
  out <- file.path(dst, "REP-data", name)
  dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
  writeLines(c(hdr[1], paste0(" ", paste(names(d), collapse = " "))), out)
  fwrite(d[, lapply(.SD, compact)],
    out,
    sep = " ", col.names = FALSE, quote = FALSE, append = TRUE
  )
}
write_nm(x[ID %in% keep], "xptab7")
write_nm(v[ID %in% keep], "vpctab7")
file.copy(file.path(src, "REP-data", "FactorsColors.csv"),
  file.path(dst, "REP-data"),
  overwrite = TRUE
)
