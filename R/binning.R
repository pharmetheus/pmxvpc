#' Binning methods for Visual Predictive Check (VPC)
#'
#' @details The binning methods are \code{"ntile"}, \code{"eqcut"} and
#'   \code{"pam"} (these three need \code{nbins}), \code{"centers"} and
#'   \code{"breaks"} (your own centres or limits), and the methods of
#'   \code{\link[classInt]{classIntervals}}: \code{"equal"},
#'   \code{"quantile"}, \code{"pretty"}, \code{"sd"}, \code{"kmeans"},
#'   \code{"hclust"}, \code{"bclust"}, \code{"fisher"}, \code{"jenks"},
#'   \code{"dpih"} and \code{"fixed"} (your own limits, in
#'   \code{fixedBreaks}). You may also bin directly on an x-variable (one bin
#'   per value, e.g. the nominal time) or give a function. For an explanation
#'   of the \code{classInt} methods see \code{\link[classInt]{classIntervals}}.
#'
#'   \code{nbins} is optional for the \code{classInt} methods. \code{"pretty"}
#'   and \code{"sd"} take it as a hint: the number of bins can be different.
#'   \code{"dpih"} (the bin width is chosen from the data), \code{"fixed"},
#'   \code{"centers"} and \code{"breaks"} ignore it, with a warning.
#'
#'   The bins of \code{"pam"} and \code{"centers"} are labelled with their
#'   centre, to 3 significant digits (more if that is needed to tell them
#'   apart).
#'
#' @title binning
#'   With unpaired rows (\code{simulated(paired = FALSE)}) the bins are formed
#'   on the observed rows, as with paired rows, and the simulated rows are then
#'   placed in them. When \code{bin} is a variable, such as a nominal time, it
#'   is read from the simulated data as well, and so is \code{altx}. With a
#'   binning method, a simulated row gets the bin whose interval
#'   (\code{xleft} to \code{xright} of \code{\link{bininfo}}, within its
#'   stratum) holds its x-variable; a value on the border of two bins goes to
#'   the later bin. A simulated row whose x-variable is outside the range of
#'   the observed data, or whose bin has no observed record, is left out of
#'   the statistics, and a warning gives the number of such rows. A numeric
#'   \code{xbin} cannot be used.
#'
#' @param o tidyvpc object
#' @param bin Character string indicating binning method or unquoted variable
#'   name if binning on x-variable. "kmeans" option for this argument is similar
#'   to the "auto" option in PsN binning method.
#' @param data Observed data supplied in \code{observed()} function
#' @param xbin Character string indicating midpoint type for binning: one of
#'   \code{"xmedian"} (default), \code{"xmean"}, \code{"xmin"},
#'   \code{"xmax"}, \code{"xmid"}, \code{"xleft"}, \code{"xright"} or
#'   \code{"xcenter"} (see \code{\link{bininfo}}). A numeric vector or a
#'   function is also accepted.
#' @param centers Numeric vector of centers for binning. Use \code{bin = "centers"} if supplying centers
#' @param breaks Numeric vector of breaks for binning. Use \code{bin = "breaks"} if supplying breaks
#' @param nbins Whole number of at least 2 indicating the number of bins to use.
#'   To use a different number of bins per stratum, supply a \code{data.frame}
#'   with the stratification variables and a column \code{nbins}, e.g.
#'   \code{data.frame(GENDER = c("M", "F"), nbins = c(3, 5))}.
#'   \code{"dpih"}, \code{"fixed"}, \code{"centers"} and \code{"breaks"} ignore
#'   \code{nbins}, with a warning; \code{"pretty"} and \code{"sd"} take it as a
#'   hint, so the number of bins can be different.
#' @param altx  Unquoted variable name in observed data for alternative x-variable binning
#' @param stratum List indicating the name of stratification variable and level if using different binning methods by strata
#' @param by.strata Logical indicating whether binning should be performed by strata
#' @param ... Further arguments for the binning method, e.g. \code{iter.max} for
#'   \code{bin = "kmeans"}, \code{fixedBreaks} for \code{bin = "fixed"} or
#'   \code{quantile.type} for \code{bin = "eqcut"}; they are passed on to
#'   \code{\link[classInt]{classIntervals}} (and to \code{kmeans},
#'   \code{hclust} or \code{dpih} for those styles). A function given as \code{bin}
#'   receives them as well. Named arguments that the method cannot take are an
#'   error.
#' @return Updates \code{tidyvpcobj} with \code{data.frame} containing bin information including left/right boundaries and midpoint as specified in \code{xbin} argument
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{predcorrect}} \code{\link{stratify}} \code{\link{binless}} \code{\link{vpcstats}}
#' @examples
#' require(magrittr)
#'
#' # Binning on x-variable NTIME
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   binning(bin = NTIME) %>%
#'   vpcstats()
#'
#' # Binning using ntile and xmean for midpoint
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   binning(bin = "ntile", nbins = 8, xbin = "xmean") %>%
#'   vpcstats()
#'
#' # Binning using centers
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   binning(bin = "centers", centers = c(1, 3, 5, 7)) %>%
#'   vpcstats()
#'
#' # Different Binning for each level of Strata
#' vpc <- observed(obs_data, x = TIME, yobs = DV) %>%
#'   simulated(sim_data, ysim = DV) %>%
#'   stratify(~GENDER) %>%
#'   binning(stratum = list(GENDER = "M"), bin = "jenks", nbins = 5, by.strata = TRUE) %>%
#'   binning(stratum = list(GENDER = "F"), bin = "pam", nbins = 4, by.strata = TRUE) %>%
#'   vpcstats()
#'
#' # Binning Categorical DV using rounded time variable
#'
#' vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat) %>%
#'   simulated(sim_cat_data, ysim = DV) %>%
#'   binning(bin = round(agemonths, 0)) %>%
#'   vpcstats(vpc.type = "categorical")
#'
#' @export
binning <- function(o, ...) UseMethod("binning")

#' @rdname binning
#' @export
binning.tidyvpcobj <- function(o,
                               bin,
                               data = o$data,
                               xbin = "xmedian",
                               centers,
                               breaks,
                               nbins,
                               altx,
                               stratum = NULL,
                               by.strata = TRUE,
                               ...) {
  keep <- i <- NULL
  . <- list
  relabel <- FALSE
  # The expressions of `bin` and `altx` are kept: with unpaired rows
  # (simulated(paired = FALSE)) they are evaluated in the simulated data too.
  binq <- rlang::enquo(bin)
  altxq <- if (!missing(altx)) rlang::enquo(altx)

  # If xbin is numeric, then that is the bin
  xbin <- rlang::eval_tidy(rlang::enquo(xbin), data)
  if (is.character(xbin)) {
    xbin.choices <- c(
      "xmedian", "xmean", "xmin", "xmax", "xmid", "xleft", "xright", "xcenter"
    )
    if (length(xbin) != 1 || !xbin %in% xbin.choices) {
      stop(
        "xbin must be one of ",
        paste0('"', xbin.choices, '"', collapse = ", "),
        ", a numeric vector or a function; not ",
        paste0('"', utils::head(xbin, 3), '"', collapse = ", "),
        call. = FALSE
      )
    }
  }
  if (is.numeric(xbin)) {
    if (.unpaired(o)) {
      stop(
        "A numeric `xbin` cannot be used with unpaired rows ",
        "(simulated(paired = FALSE)): it gives a bin for the observed rows only. ",
        "Give the variable in `bin`, which is read from both data sets.",
        call. = FALSE
      )
    }
    if (length(xbin) != nrow(o$obs)) {
      stop("A numeric xbin be of length equal to the number of observations")
    }
    bin <- xbin
  } else {
    if (missing(bin) && !missing(centers)) {
      bin <- "centers"
    } else if (missing(bin) && !missing(breaks)) {
      bin <- "breaks"
    } else if (missing(bin)) {
      stop(
        "`bin` must be specified: a binning method (e.g. \"ntile\", \"kmeans\"), ",
        "a variable to bin on, or centers or breaks.",
        call. = FALSE
      )
    } else {
      bin <- rlang::eval_tidy(rlang::enquo(bin), data)
    }
  }

  # If you don't want to bin on the observed x, you can specify an alternate x for binning
  if (missing(altx)) {
    x <- o$obs$x
  } else {
    x <- rlang::eval_tidy(rlang::enquo(altx), data)
  }

  if (!missing(nbins)) {
    nbins <- rlang::eval_tidy(rlang::enquo(nbins), data)
    # a data.frame (stratum columns + nbins) is validated by .check_nbins()
    if (!is.data.frame(nbins)) {
      .check_nbins_value(nbins)
    }
    if (
      is.numeric(nbins) && !is.null(o$strat) && (length(nbins) == nrow(o$strat))
    ) {
      nbins <- data.table(nbins)[, .(nbins = unique(nbins)), by = o$strat]
    }
  }

  args <- lapply(rlang::enquos(...), rlang::eval_tidy, data = data)

  by.strata <- isTRUE(by.strata)

  # Check if specific stratum selected (can be more than 1), setup filter
  if (!is.null(stratum)) {
    if (!is.list(stratum)) {
      stop("stratum must be a list, data.frame or data.table")
    }
    if (is.null(o$strat)) {
      stop("No stratification has been specified")
    }
    if (!by.strata) {
      stop("by.strata must be TRUE when stratum is specified")
    }
    if (is.null(names(stratum)) || any(!names(stratum) %in% names(o$strat))) {
      stop(
        "stratum must be a named list of stratification variables (",
        paste0(names(o$strat), collapse = ", "), "); got: ",
        paste0(names(stratum), collapse = ", "),
        call. = FALSE
      )
    }
    filter <- copy(o$strat)[, keep := FALSE]
    filter[as.data.table(stratum), keep := TRUE, on = names(stratum)]
    filter <- filter$keep
    if (!any(filter)) {
      stop(
        "No observations match the stratum level(s) ",
        paste0(names(stratum), " = ", vapply(stratum, function(l) paste(l, collapse = "/"), ""), collapse = ", "),
        ". Check the spelling of the stratum level(s).",
        call. = FALSE
      )
    }
  } else {
    filter <- rep(TRUE, nrow(o$obs)) # Keep all
  }

  # Named arguments in ... go to the binning method: reject the ones that it
  # cannot take (a misspelt argument would otherwise be ignored silently)
  .check_binning_args(args, bin, is.numeric(xbin))

  # If xbin is numeric, then that is the bin
  if (is.numeric(xbin)) {
    if (length(xbin) != nrow(o$obs)) {
      stop("A numeric xbin be of length equal to the number of observations")
    }
    bin <- xbin
  } else if (is.character(bin) && length(bin) == 1) {
    # The centres of these methods are numbers: label the bins with a few digits
    relabel <- bin %in% c("pam", "centers")
    # Methods that do not use nbins at all (pretty and sd take it as a hint)
    if (!missing(nbins) && bin %in% c("dpih", "fixed", "centers", "breaks")) {
      warning(
        "nbins is ignored by bin = \"", bin, "\"",
        if (bin == "dpih") " (the bin width is chosen from the data)",
        call. = FALSE
      )
    }
    known.classInt.styles <- c(
      "fixed",
      "sd",
      "equal",
      "pretty",
      "quantile",
      "kmeans",
      "hclust",
      "bclust",
      "fisher",
      "jenks",
      "dpih"
    )

    if (bin == "centers") {
      if (missing(centers)) {
        stop("centers must be specified to use this binning method")
      }
      if (!by.strata && is.data.frame(centers)) {
        stop("by.strata must be TRUE when centers is a data.frame")
      }
      bin <- nearest(centers)
    } else if (bin == "breaks") {
      if (missing(breaks)) {
        stop("breaks must be specified to use this binning method")
      }
      if (!by.strata && is.data.frame(breaks)) {
        stop("by.strata must be TRUE when breaks is a data.frame")
      }
      bin <- cut_at(breaks)
    } else if (bin == "ntile") {
      if (missing(nbins)) {
        stop("nbins must be specified to use this binning method")
      }
      bin <- bin_by_ntile(nbins)
    } else if (bin == "eqcut") {
      if (missing(nbins)) {
        stop("nbins must be specified to use this binning method")
      }
      bin <- bin_by_eqcut(nbins)
    } else if (bin == "pam") {
      if (missing(nbins)) {
        stop("nbins must be specified to use this binning method")
      }
      bin <- bin_by_pam(nbins)
    } else if (bin %in% known.classInt.styles) {
      if (missing(nbins)) {
        nbins <- NULL
      }
      bin <- bin_by_classInt(bin, nbins)
    } else {
      stop(sprintf("Unknown binning method: %s", bin))
    }
  }

  # The bins come from a variable (one value per row), not from a method.
  bin.by.variable <- !is.function(bin)
  if (is.function(bin)) {
    xdat <- data.table(i = seq_len(nrow(o$obs)), x = x)
    if (any(is.na(xdat[filter]$x))) {
      warning("x contains missing values, which could affect binning")
    }
    if (any(is.infinite(xdat[filter]$x))) {
      warning("x contains non-finite values, which could affect binning")
    }
    if (by.strata && !is.null(o$strat)) {
      sdat <- copy(o$strat)
      temp <- xdat[
        filter,
        .(i = i, j = do.call(bin, c(list(x), args, .BY))),
        by = sdat[filter]
      ]
      j <- temp[order(i), j]
    } else {
      j <- xdat[filter, do.call(bin, c(list(x), args))]
    }
    if (length(j) != sum(filter)) {
      stop("The binning function did not return the right number of elements")
    }
  } else if (length(bin) == nrow(o$obs)) {
    j <- bin[filter]
  } else {
    stop("Incorrect binning specification")
  }
  o <- .own(o, "obs")
  if (relabel && is.numeric(j)) {
    lev <- sort(unique(j))
    j <- factor(j, levels = lev, labels = .signif_labels(lev))
  }
  o$obs[filter, bin := as.factor(j)]
  bin <- o$obs$bin

  if (!is.null(o$strat)) {
    stratbin <- data.table(o$strat, bin)
  } else {
    stratbin <- data.table(bin)
  }
  o <- update(o, .stratbin = stratbin, bin.by.strata = by.strata)

  # With unpaired rows the simulated rows get bins of their own.
  if (.unpaired(o)) {
    o <- .binSimRows(
      o,
      binq = binq, by.variable = bin.by.variable, altxq = altxq, stratum = stratum
    )
  }

  # Assign an x value to each bin
  if (is.numeric(xbin)) {
    xbin <- data.table(xbin = xbin)[, .(xbin = unique(xbin)), by = stratbin]
  } else if (is.character(xbin) && length(xbin) == 1) {
    bi <- bininfo(o)
    xbin <- data.table(bi[, names(stratbin), with = FALSE], xbin = bi[[xbin]])
  } else if (is.function(xbin)) {
    xbin <- data.table(x = x)[, .(xbin = xbin(x)), by = stratbin]
  } else {
    stop("Invalid xbin")
  }
  vpc.method <- list(method = "binning")
  o <- update(o, xbin = xbin, vpc.method = vpc.method)

  # predcorrect() was called before binning(): redo the correction with the
  # per-bin median PRED, quietly: predcorrect() has already warned about
  # records with a missing PRED or PRED <= 0. A reference correction (rcVPC,
  # cortype "Reference") is left alone.
  if (isTRUE(o$cor) && identical(o$cortype, "Prediction") && !is.null(o$pred)) {
    o <- .own(o, c("obs", "sim"))
    o <- .applyPredcorrect(o, pred = o$pred, log = isTRUE(o$cor.log), warn = FALSE)
  }
  o
}

# Internal function: labels for numbers, with as few significant digits as it
# takes (3 at least) to keep them unique.
.signif_labels <- function(x) {
  for (dig in 3:15) {
    lab <- formatC(x, digits = dig, width = 1)
    if (!anyDuplicated(lab)) {
      break
    }
  }
  lab
}

# The bins of the simulated rows of an object with unpaired rows
# (simulated(paired = FALSE)), after the observed rows have their bins. When
# the bins come from a variable (`by.variable`), the variable is read from
# the simulated data. Otherwise a simulated row gets the bin whose interval
# (xleft to xright of bininfo(), within its stratum) holds its x; an x on the
# border of two bins goes to the later bin. A simulated row whose bin has no
# observed row in its stratum is outside all bins: it gets no bin, and a
# warning gives the number of such rows. `stratum` restricts the call to some
# strata, as in binning().
.binSimRows <- function(o, binq, by.variable, altxq = NULL, stratum = NULL) {
  keep <- bin <- NULL
  n <- nrow(o$sim)
  strat.names <- names(o$strat)
  simstrat <- o$simstrat

  selected <- rep(TRUE, n)
  if (!is.null(stratum)) {
    sel <- copy(simstrat)[, keep := FALSE]
    sel[as.data.table(stratum), keep := TRUE, on = names(stratum)]
    selected <- sel$keep
  }

  if (by.variable) {
    value <- .evalSim(o, binq, "bin")
    if (length(value) != n) {
      stop(
        sprintf(
          paste0(
            "`bin` gives %d values in the simulated data, which have %d rows. ",
            "With unpaired rows (simulated(paired = FALSE)), a variable to ",
            "bin on must be a column of the simulated data as well."
          ),
          length(value), n
        ),
        call. = FALSE
      )
    }
    new <- as.character(value)
  } else {
    x <- if (is.null(altxq)) o$sim$x else .evalSim(o, altxq, "altx")
    bi <- bininfo(o)
    bi <- bi[!is.na(bin)]
    new <- rep(NA_character_, n)
    # the bin of the rows `rows`, among the bins `b` of their stratum
    place <- function(rows, b) {
      b <- b[order(b$xleft)]
      k <- findInterval(x[rows], b$xleft)
      k[k < 1] <- NA
      inside <- !is.na(k) & x[rows] <= b$xright[k]
      new[rows[inside]] <<- as.character(b$bin[k[inside]])
    }
    if (length(strat.names) > 0) {
      strata <- unique(bi[, strat.names, with = FALSE])
      for (s in seq_len(nrow(strata))) {
        rows <- simstrat[strata[s], on = strat.names, which = TRUE, nomatch = NULL]
        place(rows, bi[strata[s], on = strat.names])
      }
    } else {
      place(seq_len(n), bi)
    }
  }

  # A bin counts only where the observed data have it, in the same stratum.
  observed <- unique(o$.stratbin)[!is.na(bin)]
  observed[, bin := as.character(bin)]
  candidate <- data.table(bin = new)
  if (length(strat.names) > 0) {
    candidate <- data.table(simstrat, candidate)
  }
  hit <- observed[candidate, on = names(candidate), which = TRUE, mult = "first"]
  new[is.na(hit)] <- NA

  simbin <- if (is.null(o$.simbin)) rep(NA_character_, n) else o$.simbin
  simbin[selected] <- new[selected]
  nout <- sum(is.na(new[selected]))
  if (nout > 0) {
    warning(
      sprintf(
        paste0(
          "%d of the %d simulated rows%s are outside all bins and are left ",
          "out of the statistics: their x-variable is outside the range of ",
          "the observed data, or their bin has no observed record."
        ),
        nout, sum(selected),
        if (is.null(stratum)) "" else " of the strata binned in this call"
      ),
      call. = FALSE
    )
  }

  simstratbin <- data.table(bin = factor(simbin, levels = levels(o$obs$bin)))
  if (length(strat.names) > 0) {
    simstratbin <- data.table(simstrat, simstratbin)
  }
  update(o, .simbin = simbin, .simstratbin = simstratbin)
}
