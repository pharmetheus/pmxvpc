#' Different functions that perform binning.
#'
#' @param breaks A numeric vector of values that designate cut points between bins.
#' @param centers A numeric vector of values that designate the center of each bin.
#' @param nbins The number of bins to split the data into.
#' @param style a binning style (see ?classInt::classIntervals for details).
#' @return Each of these functions returns a function of a single numeric
#' vector `x` that assigns each value of `x` to a bin. The bins of `cut_at()`
#' (and so of the methods that cut at breaks) are (floor, ceiling], as in PsN,
#' and the first bin also includes its lower edge, the first break; values
#' below the first break form a bin of their own.
#' @examples
#'
#' x <- c(rnorm(10, 1, 1), rnorm(10, 3, 2), rnorm(20, 5, 3))
#' centers <- c(1, 3, 5)
#' nearest(centers)(x)
#'
#' breaks <- c(2, 4)
#' cut_at(breaks)(x)
#'
#' bin_by_eqcut(nbins = 4)(x)
#' bin_by_ntile(nbins = 4)(x)
#'
#' \donttest{
#' bin_by_pam(nbins = 4)(x)
#' bin_by_classInt("pretty", nbins = 4)(x)
#' }
#'
#' @name binningfunctions
NULL

#' @rdname binningfunctions
#' @export
cut_at <- function(breaks) {
  breaks <- .check_breaks(breaks)
  function(x, ..., right = FALSE) {
    breaks <- .resolve_breaks(breaks, ...)
    breaks <- sort(unique(breaks))
    if (!is.null(dim(x))) {
      x <- as.vector(x)
    }
    # Bins are (floor, ceiling], and the first bin, which starts at the first
    # break, also includes that edge: [b1, b2], (b2, b3], ... A value on a
    # break goes to the lower bin, whatever the other values are. Values below
    # the first break form a bin of their own, and values above the last break
    # form the last bin.
    g <- findInterval(x, breaks, left.open = TRUE, rightmost.closed = TRUE)
    ng <- length(breaks)
    lo <- c(min(x, na.rm = TRUE), breaks)
    hi <- c(breaks, max(x, na.rm = TRUE))
    # Labels, as cut() would make them (3 significant digits, more if needed
    # to tell the bins apart).
    present <- sort(unique(g[!is.na(g)]))
    for (dig in 3:15) {
      lab <- paste0(
        ifelse(present <= 1, "[", "("),
        formatC(lo[present + 1], digits = dig, width = 1),
        ",",
        formatC(hi[present + 1], digits = dig, width = 1),
        ifelse(present == 0, ")", "]")
      )
      if (!anyDuplicated(lab)) {
        break
      }
    }
    # A factor, its levels in the order of the bins (the labels do not sort
    # in that order)
    factor(lab[match(g, present)], levels = lab)
  }
}

#' @rdname binningfunctions
#' @export
nearest <- function(centers) {
  centers <- .check_centers(centers)
  function(x, ...) {
    centers <- .resolve_centers(centers, ...)
    centers <- sort(unique(centers))
    dist <- function(a, b) abs(a - b)
    d <- outer(x, centers, dist)
    m <- apply(d, 1, which.min)
    centers[m]
  }
}

#' @rdname binningfunctions
#' @export
bin_by_ntile <- function(nbins) {
  nbins <- .check_nbins(nbins)
  function(x, ...) {
    nbins <- .resolve_nbins(nbins, ...)

    # Mimic the function from dplyr
    len <- sum(!is.na(x))
    # Tied x values stay together (the first of them decides the bin), so the
    # result does not depend on the row order.
    r <- rank(x, ties.method = "min", na.last = "keep")
    as.integer(floor(nbins * (r - 1) / len + 1))
  }
}

#' @rdname binningfunctions
#' @export
bin_by_eqcut <- function(nbins) {
  nbins <- .check_nbins(nbins)
  function(x, ..., quantile.type = 7) {
    nbins <- .resolve_nbins(nbins, ...)

    # Mimic the function from table1
    breaks <- quantile(
      x,
      probs = seq.int(nbins - 1) / nbins,
      na.rm = TRUE,
      type = quantile.type
    )
    cut_at(breaks)(x)
  }
}

#' @rdname binningfunctions
#' @export
bin_by_pam <- function(nbins) {
  has_cluster <- requireNamespace("cluster", quietly = TRUE)
  if (!has_cluster) {
    stop(
      "Package 'cluster' is required to use the binning method. Please install it."
    )
  }
  nbins <- .check_nbins(nbins)
  function(x, ...) {
    nbins <- .resolve_nbins(nbins, ...)

    centers <- sort(cluster::pam(x, nbins)$medoids)
    nearest(centers)(x)
  }
}

#' @rdname binningfunctions
#' @export
bin_by_classInt <- function(style, nbins = NULL) {
  has_classInt <- requireNamespace("classInt", quietly = TRUE)
  if (!has_classInt) {
    stop(
      "Package 'classInt' is required to use the binning method. Please install it."
    )
  }
  style <- style
  if (!is.null(nbins)) {
    nbins <- .check_nbins(nbins)
  }
  function(x, ...) {
    # A single x value (e.g. a stratum sampled at one time) is one bin;
    # classIntervals() stops on it (tidyvpc #51).
    if (length(unique(x)) < 2) {
      return(cut_at(rep(x[1], 2))(x))
    }
    args <- list(var = x, style = style)
    if (!is.null(nbins)) {
      nbins <- .resolve_nbins(nbins, ...)
      args$n <- nbins
    }
    args <- c(args, list(...))
    if (style %in% c("kmeans", "hclust", "dpih")) {
      # These don't accept '...' arguments
      args1 <- args[intersect(
        names(args),
        methods::formalArgs(classInt::classIntervals)
      )]
      args2 <- if (style == "kmeans") {
        args[intersect(names(args), methods::formalArgs(stats::kmeans))]
      } else if (style == "hclust") {
        args[intersect(names(args), methods::formalArgs(stats::hclust))]
      } else if (style == "dpih") {
        has_KernSmooth <- requireNamespace("KernSmooth", quietly = TRUE)
        if (!has_KernSmooth) {
          stop(
            "Package 'KernSmooth' is required to use the binning method. Please install it."
          )
        }
        args[intersect(names(args), methods::formalArgs(KernSmooth::dpih))]
      } else {
        list()
      }
      args <- c(args1, args2)
    }
    args <- args[!duplicated(args)]
    breaks <- do.call(classInt::classIntervals, args)$brks
    cut_at(breaks)(x)
  }
}

#' Perform a consistency check on observed and simulated data.
#'
#' This function performs a simple consistency check on an observed and
#' simulated dataset to make sure they are consistent with respect to ordering
#' as required by the other functions used in the VPC calculation.
#'
#' The consistency check is performed by comparing a combination of unique
#' subject identifier (ID) and time. Both `data.frame`s must be given with
#' those in positions 1 and 2 repectively.
#'
#' @param obs,sim A `data.frame` with 2 columns (see Details).
#' @param tol A tolerance for comparing time values.
#' @return The number of replicates contained in `sim`.
#' @seealso \code{\link{observed}}, \code{\link{simulated}}.
#' @examples
#' \donttest{
#'
#' require(data.table)
#'
#' check_order(obs_data[, .(ID, TIME)], sim_data[, .(ID, TIME)])
#' }
#' @export
check_order <- function(obs, sim, tol = 1e-5) {
  if (nrow(sim) %% nrow(obs) != 0) {
    stop("Rows in sim is not a multiple of rows in obs")
  }
  if (is.numeric(obs[[1]])) {
    obs[[1]] <- as.numeric(obs[[1]])
  }
  if (is.numeric(sim[[1]])) {
    sim[[1]] <- as.numeric(sim[[1]])
  }
  if (is.factor(obs[[1]])) {
    obs[[1]] <- as.character(obs[[1]])
  }
  if (is.factor(sim[[1]])) {
    sim[[1]] <- as.character(sim[[1]])
  }
  if (!identical(rep(obs[[1]], len = nrow(sim)), sim[[1]])) {
    stop("ID columns are not identical")
  }
  if (!all(abs(rep(obs[[2]], len = nrow(sim)) - sim[[2]]) < tol)) {
    stop("Time columns are not equal")
  }
  nrow(sim) / nrow(obs)
}

# Internal function
.check_centers <- function(centers) {
  if (is.data.frame(centers)) {
    centers <- as.data.table(centers)
    if (is.null(centers$centers)) {
      stop("centers data.frame must contain column centers")
    }
    if (any(is.na(centers$centers))) {
      stop("centers cannot contain missing values")
    }
    keycols <- setdiff(names(centers), "centers")
    setkeyv(centers, keycols)
  } else if (is.numeric(centers)) {
    if (any(is.na(centers))) {
      stop("centers cannot contain missing values")
    }
  } else {
    stop("centers must be a numeric vector or data.frame")
  }
  centers
}

# Internal function
.resolve_centers <- function(centers, ...) {
  if (is.data.table(centers)) {
    keycols <- key(centers)
    key <- as.data.table(list(...)[keycols])
    centers <- unique(centers[key]$centers)
  }
  if (is.null(centers) || !is.numeric(centers) || any(is.na(centers))) {
    stop("invalid centers")
  }
  centers
}

# Internal function
.check_breaks <- function(breaks) {
  if (is.data.frame(breaks)) {
    breaks <- as.data.table(breaks)
    if (is.null(breaks$breaks)) {
      stop("breaks data.frame must contain column breaks")
    }
    if (any(is.na(breaks$breaks))) {
      stop("breaks cannot contain missing values")
    }
    keycols <- setdiff(names(breaks), "breaks")
    setkeyv(breaks, keycols)
  } else if (is.numeric(breaks)) {
    if (any(is.na(breaks))) {
      stop("breaks cannot contain missing values")
    }
  } else {
    stop("breaks must be a numeric vector or data.frame")
  }
  breaks
}

# Internal function
.resolve_breaks <- function(breaks, ...) {
  if (is.data.table(breaks)) {
    keycols <- key(breaks)
    key <- as.data.table(list(...)[keycols])
    breaks <- breaks[key]$breaks
  }
  if (is.null(breaks) || !is.numeric(breaks) || any(is.na(breaks))) {
    stop("invalid breaks")
  }
  breaks
}

# Internal function
.check_nbins <- function(nbins) {
  if (is.data.frame(nbins)) {
    nbins <- as.data.table(nbins)
    if (is.null(nbins$nbins)) {
      stop("nbins data.frame must contain column nbins")
    }
    if (any(is.na(nbins$nbins))) {
      stop("nbins cannot contain missing values")
    }
    .check_nbins_value(nbins$nbins)
    keycols <- setdiff(names(nbins), "nbins")
    setkeyv(nbins, keycols)
  } else if (is.numeric(nbins) && length(nbins) == 1) {
    if (any(is.na(nbins))) {
      stop("nbins cannot contain missing values")
    }
    .check_nbins_value(nbins)
  } else {
    stop("nbins must be a numeric vector of length 1 or data.frame")
  }
  nbins
}

# Internal function: the number of bins is a whole number of at least 2 (as in
# PsN; a single bin is not a binned VPC).
.check_nbins_value <- function(nbins) {
  if (!is.numeric(nbins) || any(!is.finite(nbins)) ||
    any(nbins < 2) || any(nbins != round(nbins))) {
    stop("nbins must be a whole number of at least 2 (number of bins), not ",
      paste(utils::head(unique(nbins), 3), collapse = ", "),
      call. = FALSE
    )
  }
  invisible(nbins)
}

# Internal function
.resolve_nbins <- function(nbins, ...) {
  if (is.data.table(nbins)) {
    keycols <- key(nbins)
    key <- as.data.table(list(...)[keycols])
    nbins <- unique(nbins[key]$nbins)
  }
  if (
    is.null(nbins) ||
      !(is.numeric(nbins) && length(nbins) == 1 && !is.na(nbins))
  ) {
    stop("nbins must be uniquely determined")
  }
  nbins
}

# Internal function: the names of the extra arguments (in `...` of binning())
# that a binning method can take. NULL means that anything goes (the method
# is not known).
.binning_allowed_args <- function(bin) {
  ci <- setdiff(
    methods::formalArgs(classInt::classIntervals),
    c("var", "n", "style", "...")
  )
  fa <- function(f, drop) setdiff(methods::formalArgs(f), c(drop, "..."))
  switch(bin,
    centers = ,
    breaks = ,
    ntile = ,
    pam = character(),
    eqcut = "quantile.type",
    fixed = c(ci, "fixedBreaks"),
    sd = ,
    equal = ,
    fisher = ,
    jenks = ci,
    pretty = c(ci, fa(utils::getS3method("pretty", "default"), c("x", "n"))),
    quantile = c(ci, fa(utils::getS3method("quantile", "default"), c("x", "probs"))),
    kmeans = c(ci, fa(stats::kmeans, c("x", "centers"))),
    hclust = c(ci, fa(stats::hclust, "d")),
    dpih = c(ci, if (requireNamespace("KernSmooth", quietly = TRUE)) {
      fa(KernSmooth::dpih, "x")
    }),
    bclust = if (requireNamespace("e1071", quietly = TRUE)) {
      c(ci, fa(e1071::bclust, c("x", "centers")))
    },
    NULL
  )
}

# Internal function: stop at named arguments that the binning method cannot
# take. `bin` is what was given as bin (a method name, a function or a vector).
.check_binning_args <- function(args, bin, numeric.xbin = FALSE) {
  nms <- names(args)
  nms <- nms[!is.na(nms) & nms != ""]
  if (!length(nms)) {
    return(invisible())
  }
  if (numeric.xbin) {
    allowed <- character()
  } else if (is.function(bin)) {
    return(invisible()) # a user-supplied function takes what it declares
  } else if (is.character(bin) && length(bin) == 1) {
    allowed <- .binning_allowed_args(bin)
  } else {
    allowed <- character()
  }
  if (is.null(allowed)) {
    return(invisible())
  }
  unknown <- setdiff(nms, allowed)
  if (!length(unknown)) {
    return(invisible())
  }
  # Name the arguments of binning() itself and the accepted ones as hints
  known <- c(setdiff(methods::formalArgs(binning.tidyvpcobj), c("o", "...")), allowed)
  hint <- vapply(unknown, function(u) {
    close <- agrep(u, known, max.distance = 0.3, value = TRUE)
    if (length(close)) sprintf("%s (did you mean %s?)", u, paste0("`", close[1], "`")) else u
  }, "")
  stop(
    "Unknown argument", if (length(unknown) > 1) "s", " to binning(): ",
    paste(hint, collapse = ", "), ". ",
    if (length(allowed)) {
      paste0(
        "The binning method ",
        if (is.character(bin) && length(bin) == 1) paste0("\"", bin, "\" ") else "",
        "takes: ", paste(allowed, collapse = ", "), "."
      )
    } else {
      "The binning method takes no further arguments."
    },
    call. = FALSE
  )
}
