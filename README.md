
<!-- README.md is generated from README.Rmd. Please edit that file -->

# pmxvpc

The goal of pmxvpc is to make it easy to create visual predictive checks
(VPCs) for pharmacometric models. It computes the observed and simulated
percentiles for continuous data and the observed and simulated
proportions for categorical data, and plots them with ggplot2.

pmxvpc supports

- binning of the independent variable, or binless VPCs;
- prediction-corrected VPCs (pcVPC);
- reference-corrected VPCs (rcVPC), including change from baseline;
- censoring (BLQ data);
- stratification;
- normalised prediction distribution errors (npde).

pmxvpc is a fork of [tidyvpc](https://github.com/certara/tidyvpc),
extended by Pharmetheus AB. See the `NOTICE` file for the origin and the
licence of the original work.

## Installation

pmxvpc is proprietary and is not on CRAN. If you have access to the
private repository, install the development version from
[GitHub](https://github.com/) with:

``` r
# install.packages("devtools")
devtools::install_github("pharmetheus/pmxvpc")
```

To get a stable release, download the file whose name starts with pmxvpc
from the releases page of the repository, and install it with
`install.packages`, for example:

``` r
install.packages("path_to_release.tar.gz")
```

The vignette sources are in `vignettes/`. Once the package is installed,
run `browseVignettes("pmxvpc")` to read the versions built at install
time.

## Example of using pmxvpc

This is a basic example that creates a VPC of a continuous variable from
the observed and simulated data bundled with the package. The data must
have no missing `DV`, the observed data must be ordered by subject and
time, and the simulated data by replicate, subject and time. See
`?obs_data` and `?sim_data`.

First attach the packages.

``` r
library(pmxvpc)
library(magrittr)
```

Keep the observation records.

``` r
obs <- obs_data[MDV == 0]
sim <- sim_data[MDV == 0]
```

Describe the data, bin on the nominal time and calculate the
percentiles. `vpcstats()` runs the calculation.

``` r
vpc <- observed(obs, x = TIME, yobs = DV) %>%
  simulated(sim, ysim = DV) %>%
  binning(bin = NTIME) %>%
  vpcstats()
```

Plot the result.

``` r
vpcplot(vpc, show.points = FALSE)
```

<img src="man/figures/README-vpc-plot-1.png" alt="" width="100%" />

## Further information

Censoring, stratification, prediction and reference correction, binless
VPCs and npde are described in the package vignettes:

1.  Quick start
2.  Walkthrough
3.  Deep dive: reference-corrected VPCs

Once the package is installed you can issue the command
`browseVignettes("pmxvpc")`. The vignettes and the function reference
are also on the internal pkgdown site. The changes in each release are
in `NEWS.md`.
