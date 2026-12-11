# pmxvpc 1.4.0

## Dropout VPCs

[dropout()](https://pharmetheus.github.io/pmxvpc/reference/dropout.html)
declares the records after the dropout of a subject, in the observed and in
the simulated data. The flagged values are left out of the percentiles of
both, so that a model is not judged against the subjects who stayed in the
study with simulations of every subject.
[vpcstats()](https://pharmetheus.github.io/pmxvpc/reference/vpcstats.html)
also returns `pctmiss`, the percentage of records after dropout in each bin,
observed and simulated, as a check of the dropout model. Dropout flags combine
with stratification, censoring, prediction correction and reference correction
in binned VPCs of continuous data.
[addPlannedRows()](https://pharmetheus.github.io/pmxvpc/reference/addPlannedRows.html)
adds the planned records after dropout to observed data that hold only the
records with an observation. The new example data are `dropout_obs`,
`dropout_sim` and `dropout_ref`.

## Simulated data with rows of their own

[simulated()](https://pharmetheus.github.io/pmxvpc/reference/simulated.html)
has a new argument `paired`. With `paired = FALSE` the simulated data need not
have the rows of the observed data: the subjects can be simulated at other
times, and records can be absent, for example the records after a simulated
dropout. This is for observed data that hold only the records with an
observation, as in a study with dropout, and for simulations made in other
software than the estimation.
The time (`xsim`), the replicate (`repl`), the strata, the limits of
quantification, the bins and the prediction of the simulated rows are read
from the simulated data.
[predcorrect()](https://pharmetheus.github.io/pmxvpc/reference/predcorrect.html)
has the new argument `median.pred` for the median prediction of a bin with
such data, and
[dropout()](https://pharmetheus.github.io/pmxvpc/reference/dropout.html)
then needs no flag for a data set in which the records after dropout are
absent. Binned VPCs of continuous data are supported. The new example data are
`dropout_sim_unpaired`. The statistics of VPCs with paired rows and without
dropout flags are the same as in 1.3.0.

## Propensity-score-matched VPCs

[matchETAs()](https://pharmetheus.github.io/pmxvpc/reference/matchETAs.html)
is the first step of a propensity-score-matched VPC (pmVPC). A pmVPC is meant
for data in which doses, dosing intervals or sampling times were adapted to
measured concentrations. In each replicate, `matchETAs()` draws one set of ETAs
per subject and gives each observed subject the drawn set closest to the
estimated ETAs of that subject. The design is then simulated with these ETAs,
and the VPC of the simulations is an ordinary VPC. The packages MatchIt and optmatch
are needed. The method and an example with dosing intervals adapted to
measured troughs are described in the new
[deep dive on pmVPCs](https://pharmetheus.github.io/pmxvpc/articles/Part3-deep-dive-pmVPC.html).

## Changes to existing behaviour

- **Missing values of the independent variable.**
  [observed()](https://pharmetheus.github.io/pmxvpc/reference/observed.html)
  stops with an error when `x` has a missing value, and names the number of
  such records and the first row. Before, a binned VPC kept or left out such
  records depending on how the bins were formed, in some cases without a
  warning; a binless VPC stopped already. Remove the records or fill in `x`
  first.

# pmxvpc 1.3.0

1.3.0 adds an optional check that the simulated data are in the same order as
the observed data. The outer percentile areas of VPC plots have a darker
default fill. The VPC statistics are the same as in 1.2.1.

## Other notable additions

- **Check of the order of the simulated data.**
  [simulated()](https://pharmetheus.github.io/pmxvpc/reference/simulated.html)
  has a new argument `check`, for example `check = c(ID, TIME)`. It stops with
  an error if a replicate does not have the same values in these columns as the
  observed data, row by row. It is off by default.

## Changes to existing behaviour

- **Argument `loess.ypc` removed.** The argument `loess.ypc` of
  [binless()](https://pharmetheus.github.io/pmxvpc/reference/binless.html),
  deprecated in 1.2.0, is removed. A call that still passes it stops with an
  error. Delete the argument: a prediction correction always uses the LOESS
  correction in a binless VPC.
- **Darker outer percentile areas.**
  [vpcplot()](https://pharmetheus.github.io/pmxvpc/reference/vpcplot.html)
  draws the confidence areas of the outer percentiles with a darker default
  fill, so that they are visible on the default ggplot2 theme.

# pmxvpc 1.2.1

pmxvpc is now open source, under the GNU General Public License, version 3 or
later, and is developed on [GitHub](https://github.com/pharmetheus/pmxvpc).
The VPC statistics and plots are the same as in 1.2.0.

## Changes to existing behaviour

- **Installation without PhRame.** PhRame is no longer needed to install
  pmxvpc. It is needed only for the stamp of
  [vpcplot()](https://pharmetheus.github.io/pmxvpc/reference/vpcplot.html)
  with `add.stamp = TRUE`. When PhRame is not installed, `vpcplot()` stops
  with an error about the missing package.
- **Reference-corrected VPC deep dive without pmxdata.** In the
  [deep dive on reference-corrected VPCs](https://pharmetheus.github.io/pmxvpc/articles/Part3-deep-dive-rcVPC.html),
  the example NONMEM tables are read with `data.table::fread()` instead of
  pmxdata, so the vignette can be built without Pharmetheus packages.

# pmxvpc 1.2.0

1.2.0 is a repair and documentation release. The headline changes are:

- **The bugs are fixed.** Every known bug in pmxvpc has been fixed, each with a
  test that failed before the fix, and CI now checks every change. Several
  fixes change numbers in VPCs you have already made: read **Changes that
  affect results** before regenerating a figure you have shipped. Also the bugs
  fixed in tidyvpc since pmxvpc was branched from it in 2021 have been fixed
  (except #49: binless VPCs with ALQ censoring and no prediction correction,
  which are planned for a later release).
- **The package is fully documented,** with a quick start, a walkthrough and
  three deep dives, and runnable examples for every exported function (see
  **Full documentation**).

Where pmxvpc and PsN differed, pmxvpc now follows PsN: how bins are formed,
how censored values are treated under prediction correction, and that
percentiles at or below the LLOQ are not reported.

## Full documentation

- **Five vignettes**, also on the pkgdown site:
  - [1. Quick start](https://pharmetheus.github.io/pmxvpc/articles/Part1-quick-start.html):
    a VPC and a prediction-corrected VPC in a few steps.
  - [2. Walkthrough](https://pharmetheus.github.io/pmxvpc/articles/Part2-walkthrough.html):
    every step, with binning, stratification, censoring, prediction
    correction, categorical VPCs, plotting and npde.
  - Deep dives:
    [binning methods](https://pharmetheus.github.io/pmxvpc/articles/Part3-deep-dive-binning.html),
    [binless VPCs](https://pharmetheus.github.io/pmxvpc/articles/Part3-deep-dive-binless.html)
    and
    [reference-corrected VPCs](https://pharmetheus.github.io/pmxvpc/articles/Part3-deep-dive-rcVPC.html),
    including an exposure-response rcVPC with the observations moved to the
    end of treatment.
- **Runnable examples everywhere.** Every exported function has examples that
  run on bundled data, including `refcorrect()` and `refcorrectCFB()` with the
  new synthetic data sets `rc_obs`, `rc_sim`, `rc_ref`, `rc_sim_pred` and
  `rc_ref_pred`, and `er_obs`, `er_sim` and `er_ref` for the exposure-response
  rcVPC.
- **References:** the pcVPC (Bergstrand et al. 2011), rcVPC (Ibrahim et al.
  2025) and binless VPC (Jamsen et al. 2018) methods are cited where they are
  used.

## Changes that affect results

### Prediction correction

- `predcorrect()` before `binning()` corrects with the median PRED of each
  bin, the same as after `binning()`. It used the median of the whole data set.
- On the normal scale, a PRED of 0 or below gives an `NA` corrected value and a
  warning with the count. tidyvpc gives 0 for a PRED of 0.
- A missing PRED no longer turns its whole bin `NA`.

### Censoring

- With prediction correction, each simulated value is censored by its own value
  against the limit, as in PsN, and censoring declared in `observed()` works
  exactly like `censoring()`.
- Declaring an LLOQ (ULOQ) switches censoring on, as in PsN. Before, it took at
  least one flagged observed record: with none, simulated percentiles at or
  below the LLOQ were reported, `pctblq` was missing, binless prediction
  correction kept the simulated values below the LLOQ, and `observed(lloq = )`
  without `blq` did nothing. Without `blq`, records with `DV < lloq` are
  flagged (likewise `alq` and `uloq`).
- With prediction correction and BLQ + ALQ censoring, the simulated ALQ flags
  stay with their own records; they were misaligned by up to 19%.
- With prediction correction and ALQ-only censoring, the simulated intervals
  are computed; they were all `NA`.
- Percentiles at or below the LLOQ, or at or above the ULOQ, are reported as
  `NA`, for binning and binless VPCs, as in PsN.
- `censoring()` stops when a limit has a length other than 1 or one per
  observation, instead of recycling it.

### Binning

- Bins are (floor, ceiling], as in PsN: a value on a break goes to the lower
  bin, and the first bin also includes its lower edge. Bin labels change from
  `[2,4)` to `(2,4]`, and the first one is `[b1,b2]`.
- `binning(bin = "ntile")` and the other count-based methods never split tied
  x values across bins, so bins no longer depend on row order and may differ in
  size.
- `vpcstats()` sorts the requested percentiles, so `only.median` and
  `only.outer.pcnl` pick the right ones.
- The bins of `"pam"` and `"centers"` are labelled with their centre to 3
  significant digits (`2.6`, not `2.6037494105492`).
- `bininfo()` puts bins on a variable (e.g. `bin = NTIME`) in the order of the
  variable, not of their smallest x, and where they overlap in x it places
  `xleft` and `xright` halfway between the median x of neighbouring bins. The
  boxes and boundaries of a binned VPC on a variable change accordingly.

### Reference-corrected VPCs

- Without `IDV_refcorr`, the simulated x of `refcorrect()` and
  `refcorrectCFB()` is the observed x of its record; it was the reference x.
  Binned VPCs are unchanged.
- With `IDV_refcorr = TRUE`, a reference IDV prediction of 0 no longer gives a
  `NaN` x.

### npde

- `npde()` numbers the replicates correctly, ranks each simulated value against
  its own observation, and decorrelates as the npde package does. Every `ewres`
  and `npde` value changes.

### Binless VPCs

- `binless()` chooses its smoothing (lambda per percentile and stratum, the
  LOESS span) by a grid search. The
  choice is now the minimum of the criterion and the same on every machine.
  **Every binless VPC with the default `optimize = TRUE` changes.**
- The default search interval for log-lambda is relative to the range of x,
  `log(range) + c(-3, 4)` per stratum, so x in hours, minutes or days gives
  the same VPC (the old `c(0, 7)` gave curves up to 82% of their range
  apart). On x in hours over a day it is about the old interval, and the
  bundled default VPC is close to 1.1's. Below it the SIC can prefer far more
  flexible curves, above all for the outer percentiles (bundled q0.95: at
  -4.1, a curve of 75 parameters): a warning names each percentile and
  stratum chosen at an end of the interval. The outer percentiles will be
  revisited. A `lambda` or `optimization.interval` you give is in the units
  of x, as before.
- Curves with more than n / 2 effective parameters (n records) are never
  chosen. The criterion falls without limit as a curve approaches the data,
  and with x in minutes it chose curves equal to the data.
- The criterion counts a curve's parameters as its kinks + 2. The same as
  before on ordinary data; it no longer depends on the unit of the DV (DV in
  molar units changed curves by up to 31%) or counts every BLQ record stored
  as 0 that the curve passes through.
- Each binless percentile curve is the exact solution of its quantile
  smoothing spline. quantreg's solver could stop early ("tiny diagonals"
  warnings), up to 14% off at a point, and biased the lambda search.
  **Binless VPCs change, also with a fixed `lambda`**, and take about 1.25
  times as long (2.2 times with 2000 observations).
- `binless()` after `predcorrect()`, in either order, always applies the LOESS
  prediction correction. Before, without `loess.ypc = TRUE`, the result was
  uncorrected but labelled prediction corrected.
- With prediction correction and censoring, censored values are left out of
  the fits, as in `binning()` and PsN. Each fitted curve runs from the first to
  the last x of its uncensored values, without gaps at censored records, and
  is `NA` beyond, where it has no data. The simulated interval at an x is taken
  over the replicates whose curve reaches it, and is `NA` where fewer than 20
  do (all of them, with fewer than 20 replicates).
- A binless simulated interval at an x shared by several records counts each
  replicate once. It counted each record.
- `pctblq` of a binless VPC is the percentage below the LLOQ at x, from 0 to
  100 as for `binning()`: a binomial GAM of the BLQ indicator, for the
  observed data and for each replicate. It was a cumulative
  fraction over the sorted x (0 to 1, and sometimes negative).
- Where the LLOQ varies within an x, `binless()` reports no percentile at or
  below the highest LLOQ there, as `binning()` does. It used the median LLOQ.
- Stratified binless VPCs with BLQ compare each simulated value with its own
  record's LLOQ.
- `binless()` no longer merges strata whose names collide when joined with
  `"."` (`A = 1, B = 5.5` and `A = 1.5, B = 5` were fitted as one). Their
  `names(strat.split)` are then prefixed by the variable (`"A_1.B_5.5"`).
- The LOESS span of a binless prediction correction is searched only among
  spans where the AICc is defined. Before, a small stratum (about 30 records
  or fewer) could get a span at which the fit interpolates PRED, and then no
  correction at all, silently. A stratum too small for any span is an error
  that names it.

## Other notable additions

- **A smaller package:** about 23 MB installed instead of 1.1 GB. The example
  data are thinned to 50 replicates and no longer need Git LFS.
- **Categorical VPCs:** `vpcstats(levels =)` declares the categories and their
  order. A category seen only in the simulations is shown, and one missing from
  the simulations gets proportion 0 instead of an error.
- **Stratified plots:** `vpcplot(facet = TRUE)` works for stratified
  continuous and categorical VPCs, and binned plots for any stratification
  formula (`. ~ GENDER`, `~GENDER * STUDY`) and any stratum name.
- `applyPMXbins()` bins a VPC at the exact bin edges of a PMXbins binning
  (PMXbins 1.3.0 or later), per stratum if stratified, so that a VPC and an
  exploratory plot put every observation in the same bin. It stops for bins
  that are not closed on the right. Based on the implementation by Ari
  Brekkan.
- **Predictions from a column:** `refcorrectCFB(ypred =)` reads the population
  prediction of the change from baseline from the simulated and reference data,
  as `refcorrect()` does, so the separate `PRED_simdata` and `PRED_refdata` are
  no longer needed. `xpred` does the same for the prediction of the independent
  variable; it and `IDV_refcorr` are experimental.
- **No side effects:** `censoring()`, `predcorrect()`, `binning()`,
  `stratify()`, `vpcstats()` and `vpcplot()` leave the object they are given
  unchanged, so several VPCs can be built from one base object.
- **Input checks** with clear errors in `observed()`, `simulated()`,
  `stratify()`, `binning()`, `binless()`, `vpcstats()`, `refcorrect()` and
  `refcorrectCFB()`: lengths, missing values, whole replicates, the REP and REF
  columns, and calls in the wrong order.
- `npde()` warns when the records of an ID are not in time order, which the
  decorrelated residuals depend on, and says how many replicates it needs.
  `refcorrect()` and `refcorrectCFB()` stop when the IDV has no variation
  across replicates (`IDV_refcorr = TRUE`). `binless()` checks `lambda`,
  `optimization.interval` and `span`; `vpcplot()` checks the length of
  `color.sim.stat` and `lty.obs.stat`.
- `binless()` accepts a user `lambda` for any stratification, matched to the
  strata by name, and an LLOQ that varies within a stratum.
- `vpcplot(size.sim.stat =)` sets the width of the percentile lines.
- `vpcplot()` draws a VPC with a percentile band that is empty (heavy
  censoring), also in one stratum only. It failed with "'gpar' element 'fill'
  must not be length 0".

## Changes to existing behaviour

- An unknown or misspelt named argument is an error. Before, it was silently
  ignored, so for example `censoring(BLQ = ...)` did no censoring.
- `binless()` after `refcorrect()` or `refcorrectCFB()` is an error. It used
  to run and return an uncorrected result labelled reference corrected; use
  `binning()` for a reference-corrected VPC.
- A categorical `vpcstats()` stops when a limit is declared in `censoring()` or
  `observed()`, as it already did for a flagged record. Before, the limit was
  ignored.
- `simulated()` stops with 1 replicate and warns with fewer than 20, as PsN
  requires.
- `binning()` requires `nbins` of at least 2, as PsN does.
- A classInt binning method (`"jenks"`, `"kmeans"`, ...) on a stratum whose x
  has a single value gives that stratum one bin. It stopped with "single
  unique value" (tidyvpc #51).
- `binning()` warns when `nbins` is given to a method that ignores it
  (`"dpih"`, `"fixed"`, `"centers"`, `"breaks"`). It was ignored silently.
- `binless()` requires x to take at least three distinct values in every
  stratum. With two, it stopped with an error from inside quantreg. After
  `predcorrect()` this counts the uncensored observed values; with fewer
  (e.g. 94% BLQ) it stops with a clear error instead of failing inside
  quantreg or returning an all-`NA` observed curve.
- `vpcstats()` stops on `qpred` of 0 or 1, duplicated or missing, and on a
  `conf.level` outside (0, 1). `binless()` stops on a non-finite
  `optimization.interval` or `lambda`, on `Inf` in the DV or x, and on a
  constant observed DV when optimizing.
- `stratify()` stops on a missing value in a stratification variable and after
  `binning()` or `binless()`.
- `binless(loess.ypc =)` is deprecated: LOESS correction is automatic after
  `predcorrect()`. It warns and will be removed.
- `binless()` without `predcorrect()` warns when a ULOQ is declared: it
  ignores the ULOQ, and fits the values above it as they are.
- The `obsdata` argument of `refcorrect()` and `refcorrectCFB()` is deprecated
  and has no effect.
- `runShinyVPC()` is removed, and `fastDummies`, `shiny` and `remotes` are no
  longer needed.
