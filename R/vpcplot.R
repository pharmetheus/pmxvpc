#' Plot a VPC object.
#'
#' Use ggplot2 graphics to plot and customize the appearance of VPC
#'
#' @title vpcplot
#' @param x A VPC object.
#' @param show.boundaries If \code{TRUE} the bin boundary be displayed, default
#'   is \strong{TRUE}. Only applicable for continuous vpc; ignored for
#'   categorical vpc.
#' @param show.stats If \code{TRUE} the VPC stats are displayed. Only
#'   applicable for continuous vpc; categorical plots always show the
#'   statistics.
#' @param only.median If \code{TRUE} only the median data are shown for
#'   continuous VPC. Default is \strong{FALSE}. Ignored for
#'   categorical vpc.
#' @param only.outer.pcnl If \code{TRUE} only the outer percentile data are
#'   shown for continuous VPC. Default is \strong{FALSE}. Ignored for
#'   categorical vpc.
#' @param cat.levels The numeric vector representing the category levels of the
#'   dependent variable. Only applicable for categorical vpc. If a subset of the
#'   categories present in the original data is provided, only those categories
#'   present in \code{cat.levels} will be used for plotting. If
#'   \code{cat.labels} is not given, the labels default to the levels.
#' @param cat.labels The factor labels of the categories of the dependent
#'   variable that will be used for plotting. This option must be used along
#'   with \code{cat.levels} and the length of this argument must be the same as
#'   the length of \code{cat.levels}. Defaults to the values of
#'   \code{cat.levels}. The order of values in \code{cat.labels}
#'   should correspond to the order of the values in \code{cat.levels}. Only
#'   applicable for categorical vpc
#' @param cat.labels.color The colors for the factor labels of the categories of
#'   the dependent variable that will be used for plotting. This option must be
#'   used along with \code{cat.levels} and \code{cat.labels} and the length of
#'   this argument must be the same as the length of \code{cat.labels}. The
#'   order of values in \code{cat.labels.color} should correspond to the order
#'   of the values in \code{cat.labels}. Only applicable for categorical vpc
#'   with \code{facet = FALSE}
#' @param cat.labels.lty The linetypes for the factor labels of the categories of
#'   the dependent variable that will be used for plotting. This option must be
#'   used along with \code{cat.levels} and \code{cat.labels} and the length of
#'   this argument must be the same as the length of \code{cat.labels}. The
#'   order of values in \code{cat.labels.lty} should correspond to the order
#'   of the values in \code{cat.labels}. Only applicable for categorical vpc
#'   with \code{facet = FALSE}
#' @param cat.obs.color is the color of the median observed data for
#'   categorical vpc with \code{facet = FALSE}. Default is \strong{"#F4ADAD"}
#' @param cat.fct.obs.color is the color of the median observed data for
#'   categorical vpc with \code{facet = TRUE}. Default is \strong{"#F4ADAD"}
#' @param cat.fct.sim.color is the color of the median simulated data and
#'   associated confidence interval for categorical vpc with \code{facet =
#'   TRUE}. Default is \strong{"lightgrey"}
#' @param show.points If \code{TRUE} the observed data points are plotted,
#'   default is \strong{FALSE}. Only applicable for continuous vpc.
#' @param color.points Color for the observed data points. Default is
#'   \strong{"black"}
#' @param color.obs.stat Color for the percentiles of the observed data for
#'   continuous vpc. Default is \strong{"black"}
#' @param lty.obs.stat A character vector of linetypes for the percentiles, from
#'   low to high of the observed data for continuous vpc. Default is
#'   \strong{c("dashed","solid","dashed")}
#' @param color.sim.stat A character vector of colors for the percentiles and
#'   the confidence intervals, from low to high of the simulated data for
#'   continuous vpc. Default is \strong{c("grey55", "#F4ADAD", "grey55")}
#' @param size.sim.stat A number giving the width of the percentile lines in a
#'   continuous vpc. Default \code{NULL} uses \strong{0.5} for binning and
#'   \strong{0.25} for binless.
#' @param alpha.sim.stat A number between 0 and 1 giving the transparency of
#'   the shaded confidence intervals for the simulated percentiles. Default is
#'   \strong{0.4}.
#' @param xlab A character label for the x-axis. To remove x-axis label set
#'   \code{xlab = NULL}
#' @param ylab A character label for the y-axis. To remove y-axis label set
#'   \code{ylab = NULL}
#' @param legend.position A character string specifying the position of the
#'   legend.
#' @param facet If \code{TRUE} either the resulting plot is automatically split
#'   into different facets by category (for categorical vpc), or different
#'   percentiles of the data are split into different facetted panels (for
#'   continuous vpc). Default is \strong{FALSE}
#' @param facet.scales A character string specifying the `scales` argument to
#'   use for facetting.
#' @param facet.label If \strong{TRUE}, show labels of the facet variable,
#'   default is \strong{FALSE}
#' @param logy if \code{TRUE} the y-axis is on a logarithmic scale, otherwise on
#'   a linear scale. This option is available only for continuous vpc. Default
#'   is \strong{FALSE}. Ignored for categorical vpc.
#' @param smooth if \code{TRUE} the plotting is performed using smooth by
#'   connecting bin midpoints. If \code{FALSE} shows bins as rectangular boxes.
#'   This option is availabe only for continuous vpc with binning. Default is
#'   \strong{FALSE}
#' @param PI.identify.outlier if \strong{TRUE} the outlying percentiles of the
#'   observations are shown. Default is \strong{FALSE}.
#' @param add.stamp if \strong{TRUE} adds a stamp with the source directory and
#'   time of generation at the bottom of the plot using
#'   \code{\link[PhRame]{add_stamp}}. The stamp needs the Pharmetheus package
#'   PhRame, which is not on CRAN. Default is \strong{FALSE}. If there is any
#'   variable defined in
#'   the global environment with the same name, ie. \code{add.stamp}, this
#'   argument will assume the globally defined value of \code{add.stamp}, unless
#'   \code{add.stamp} argument is explicitly defined when this function is
#'   called.
#' @param ... additional arguments passed to \code{\link[PhRame]{add_stamp}}.
#'   Only allowed when \code{add.stamp} is \strong{TRUE}; otherwise an unknown
#'   or misspelt named argument is an error.
#'
#' @importFrom rlang peek_option
#'
#' @return A `ggplot` object.
#'
#' @seealso \code{ggplot}
#'
#' @examples
#' require(magrittr)
#'
#' obs <- obs_data[MDV == 0]
#' sim <- sim_data[MDV == 0]
#'
#' vpc <- observed(obs, x = TIME, yobs = DV) %>%
#'   simulated(sim, ysim = DV) %>%
#'   binning(bin = NTIME) %>%
#'   vpcstats()
#'
#' vpcplot(vpc)
#'
#' # Log y-axis, observed points
#' vpcplot(vpc, logy = TRUE, show.points = TRUE, xlab = "Time (h)")
#' @export vpcplot
#'

vpcplot <- function(x, ...) UseMethod("vpcplot")

#' @rdname vpcplot
#' @export

vpcplot.tidyvpcobj <- function(x,
                               show.boundaries = TRUE,
                               show.stats = !is.null(x$stats),
                               only.median = FALSE,
                               only.outer.pcnl = FALSE,
                               cat.levels = NULL,
                               cat.labels = NULL,
                               cat.labels.color = NULL,
                               cat.labels.lty = NULL,
                               cat.obs.color = "#F4ADAD",
                               cat.fct.obs.color = "#F4ADAD",
                               cat.fct.sim.color = "lightgrey",
                               show.points = FALSE,
                               color.points = "black",
                               color.obs.stat = "black",
                               lty.obs.stat = c("dashed", "solid", "dashed"),
                               color.sim.stat = c("grey55", "#F4ADAD", "grey55"),
                               alpha.sim.stat = 0.4,
                               size.sim.stat = NULL,
                               xlab = NA,
                               ylab = NA,
                               legend.position = "top",
                               facet = FALSE,
                               facet.scales = "free",
                               facet.label = FALSE,
                               logy = FALSE,
                               smooth = FALSE,
                               PI.identify.outlier = FALSE,
                               add.stamp = FALSE,
                               ...) {
  # Adjust add.stamp if needed
  if ("add.stamp" %in% ls(envir = .GlobalEnv) & missing(add.stamp)) {
    add.stamp <- get("add.stamp", envir = .GlobalEnv)
  } else {
    add.stamp
  }
  # `...` is forwarded to add_stamp() only
  if (!isTRUE(add.stamp)) rlang::check_dots_empty()
  # PhRame is in Suggests: stop before the plot is built if it is missing
  if (isTRUE(add.stamp) && !.phrame_installed()) {
    stop(
      "add.stamp = TRUE needs the package PhRame, which is not installed.",
      call. = FALSE
    )
  }

  # Check median and outer pclt
  if (only.median & only.outer.pcnl) {
    stop(
      "Both only.median and only.outer.pcnl can not be TRUE. At least one of these two variables must be FALSE."
    )
  }

  vpc <- x

  # (the legend and the facets are made from the statistics, also when
  # show.stats = FALSE)
  if (is.null(vpc$stats)) {
    stop(
      "There are no statistics to plot: call vpcstats() before vpcplot().",
      call. = FALSE
    )
  }

  vpc.type <- vpc$vpc.type

  if (is.null(vpc.type)) {
    vpc.type <- "continuous"
  }

  has_ggplot2 <- requireNamespace("ggplot2", quietly = TRUE)
  if (!has_ggplot2) {
    stop(
      "Package \"ggplot2\" is required for plotting. Please install it to use this method."
    )
  }

  if (vpc.type == "continuous") {
    g <- .vpcplot_continuous(
      vpc,
      show.boundaries = show.boundaries, show.stats = show.stats,
      only.median = only.median, only.outer.pcnl = only.outer.pcnl,
      show.points = show.points, color.points = color.points,
      color.obs.stat = color.obs.stat, lty.obs.stat = lty.obs.stat,
      color.sim.stat = color.sim.stat, alpha.sim.stat = alpha.sim.stat,
      size.sim.stat = size.sim.stat, xlab = xlab, ylab = ylab,
      legend.position = legend.position, facet = facet,
      facet.scales = facet.scales, logy = logy, smooth = smooth,
      PI.identify.outlier = PI.identify.outlier
    )
  } else {
    g <- .vpcplot_categorical(
      vpc,
      cat.levels = cat.levels, cat.labels = cat.labels,
      cat.labels.color = cat.labels.color, cat.labels.lty = cat.labels.lty,
      cat.obs.color = cat.obs.color, cat.fct.obs.color = cat.fct.obs.color,
      cat.fct.sim.color = cat.fct.sim.color, alpha.sim.stat = alpha.sim.stat,
      xlab = xlab, ylab = ylab, legend.position = legend.position,
      facet = facet, facet.scales = facet.scales, facet.label = facet.label
    )
  }

  if (add.stamp) {
    g <- PhRame::add_stamp(g, ...)
  }

  g
}

# ---- vpcplot(): continuous VPC ------------------------------------------------

# The plot of a continuous VPC: the simulated bands and the observed
# percentiles (binless, binned or smoothed) or just the points, the bin
# boundaries, the legend and the facets.
.vpcplot_continuous <- function(vpc, show.boundaries, show.stats, only.median,
                                only.outer.pcnl, show.points, color.points,
                                color.obs.stat, lty.obs.stat, color.sim.stat,
                                alpha.sim.stat, size.sim.stat, xlab, ylab,
                                legend.position, facet, facet.scales, logy,
                                smooth, PI.identify.outlier) {
  leg <- .vpcplot_legend_items(
    vpc$stats, only.median, only.outer.pcnl,
    color.sim.stat, lty.obs.stat, color.obs.stat
  )
  vpc$stats <- leg$stats

  # Set xlab and ylab
  if (!is.null(ylab)) {
    if (paste(ylab) == "NA") {
      ylab <- "Concentration"
      if (isTRUE(vpc$cor)) {
        ylab <- paste0(ylab, "\n", vpc$cortype, " Corrected")
      }
    }
  }

  if (!is.null(xlab)) {
    if (paste(xlab) == "NA") {
      xlab <- "Time"
    }
  }

  if (show.stats) {
    if (!is.null(vpc$rqss.obs.fits)) {
      g <- .vpcplot_binless_stats(
        vpc, leg, alpha.sim.stat, size.sim.stat, show.points, color.points,
        color.obs.stat, PI.identify.outlier
      )
    } else {
      g <- .vpcplot_binned_stats(
        vpc, leg, smooth, alpha.sim.stat, size.sim.stat, show.points,
        color.points, color.obs.stat, PI.identify.outlier
      )
    }
  } else {
    g <- ggplot2::ggplot(vpc$strat)

    if (show.points) {
      g <- g +
        .vpcplot_points_layer(vpc, color.points) +
        ggplot2::scale_shape_manual(
          name = NULL,
          values = leg$myShape
        ) +
        ggplot2::guides(
          shape = ggplot2::guide_legend(
            override.aes = list(color = color.points, size = 3),
            order = 1
          )
        )
    }
  }

  g <- g +
    ggplot2::theme(
      legend.key.width = ggplot2::unit(2, "lines"),
      legend.position = legend.position,
      legend.box = "vertical",
      legend.title = element_text(size = rel(0.85)),
      legend.margin = margin(t = 0, unit = "cm")
    ) +
    ggplot2::labs(x = xlab, y = ylab)

  if (show.boundaries) {
    g <- .vpcplot_boundaries(g, vpc)
  }

  g <- .vpcplot_continuous_facets(g, vpc, facet, facet.scales)

  if (isTRUE(logy)) {
    g <- g +
      ggplot2::scale_y_log10(labels = function(n) {
        format(n, scientific = FALSE)
      })
  }
  g
}

# The legend items of a continuous plot, and the statistics reduced to the
# percentiles asked for with only.median or only.outer.pcnl.
.vpcplot_legend_items <- function(stats, only.median, only.outer.pcnl,
                                  color.sim.stat, lty.obs.stat,
                                  color.obs.stat) {
  qlvls <- levels(stats$qname)
  qlbls <- paste0(100 * as.numeric(sub("^q", "", qlvls)), "%")

  fillTitle <- "%s%% CI of predicted percentiles"
  colLtyTitle <- "Observed percentiles"

  # Filter data if needed
  if (only.median & !only.outer.pcnl) {
    stats <- stats[
      qname %in% levels(qname)[ceiling(length(levels(qname)) / 2)]
    ] %>%
      droplevels()
    fillTitle <- "%s%% CI of predicted percentile"
    colLtyTitle <- "Observed percentile"
    color.sim.stat <- color.sim.stat[ceiling(length(color.sim.stat) / 2)]
    lty.obs.stat <- lty.obs.stat[ceiling(length(lty.obs.stat) / 2)]
    qlvls <- qlvls[ceiling(length(qlvls) / 2)]
    qlbls <- qlbls[ceiling(length(qlbls) / 2)]
  }

  if (!only.median & only.outer.pcnl) {
    stats <- stats[!qname %in% levels(qname)[2]] %>% droplevels()
    color.sim.stat <- color.sim.stat[c(1, length(color.sim.stat))]
    lty.obs.stat <- lty.obs.stat[c(1, length(lty.obs.stat))]
    qlvls <- qlvls[c(1, length(qlvls))]
    qlbls <- qlbls[c(1, length(qlbls))]
  }

  # Prepare manual legend items
  for (arg in c("color.sim.stat", "lty.obs.stat")) {
    if (length(get(arg)) != length(qlvls)) {
      stop(
        "`", arg, "` must have one value per percentile plotted (",
        length(qlvls), "), not ", length(get(arg)), ".",
        call. = FALSE
      )
    }
  }
  myFill <- color.sim.stat
  names(myFill) <- qlvls

  myCols <- rep(color.obs.stat, length(myFill))
  names(myCols) <- qlvls

  myLty <- lty.obs.stat
  names(myLty) <- qlvls

  myShape <- c(1, 8, NA) ## Changed by NJ
  names(myShape) <- c("Observation", "Outlier", "good")

  list(
    stats = stats, qlvls = qlvls, qlbls = qlbls, fillTitle = fillTitle,
    colLtyTitle = colLtyTitle, myFill = myFill, myCols = myCols,
    myLty = myLty, myShape = myShape
  )
}

# A band with no value at all in a panel (percentile by stratum), e.g. one
# entirely below the LLOQ, is left out of the ribbon layer: ggplot2 cannot
# draw it (a fill of length 0).
.vpcplot_nonempty_bands <- function(stats, strat) {
  lo <- hi <- NULL
  stats[,
    .SD[any(!is.na(lo) & !is.na(hi))],
    by = c("qname", names(strat))
  ]
}

# Binless VPC: the bands and the observed percentiles are curves in x.
.vpcplot_binless_stats <- function(vpc, leg, alpha.sim.stat, size.sim.stat,
                                   show.points, color.points, color.obs.stat,
                                   PI.identify.outlier) {
  x <- y <- NULL
  myData <- data.table::copy(vpc$stats)

  if (PI.identify.outlier) {
    myData <- .vpcplot_flag_outliers(myData)
  }

  # Start the plot object. The statistics are NA below the LLOQ (without
  # prediction correction) and where a curve has no data (with it, outside
  # the uncensored x range): left out (na.rm) without a ggplot2 warning.
  g <- ggplot2::ggplot(myData, ggplot2::aes(x = x)) +
    ggplot2::geom_ribbon(
      data = .vpcplot_nonempty_bands(myData, vpc$strat),
      ggplot2::aes(
        ymin = lo,
        ymax = hi,
        fill = qname,
        col = qname,
        group = qname
      ),
      alpha = alpha.sim.stat,
      col = NA,
      na.rm = TRUE
    ) +
    do.call(ggplot2::geom_line, c(
      list(
        mapping = ggplot2::aes(y = y, linetype = qname, color = qname),
        na.rm = TRUE
      ),
      .lw(if (is.null(size.sim.stat)) 0.25 else size.sim.stat)
    ))

  .vpcplot_finish_stats(
    g, vpc, leg, myData, show.points, color.points, color.obs.stat,
    PI.identify.outlier
  )
}

# Binned (or smoothed) VPC: the bands are boxes over the bins.
.vpcplot_binned_stats <- function(vpc, leg, smooth, alpha.sim.stat,
                                  size.sim.stat, show.points, color.points,
                                  color.obs.stat, PI.identify.outlier) {
  y <- NULL
  if (smooth) {
    myData <- data.table::copy(vpc$stats)
  } else {
    if (!is.null(vpc$strat)) {
      onVar <- c(names(vpc$strat), "bin")
    } else {
      onVar <- "bin"
    }
    binInfo <- bininfo(vpc)
    myData <- vpc$stats[binInfo, on = onVar]
  }

  if (PI.identify.outlier) {
    myData <- .vpcplot_flag_outliers(myData)
  }

  # Start the plot object
  g <- ggplot2::ggplot(myData, ggplot2::aes(x = xbin))

  # Create smooth or bin boxes. With censoring and no prediction correction,
  # the statistics of the bins below the LLOQ are NA (PsN's rule): they are
  # left out of the plot (na.rm) without ggplot2 warning about them.
  if (smooth) {
    g <- g +
      ggplot2::geom_ribbon(
        data = .vpcplot_nonempty_bands(myData, vpc$strat),
        ggplot2::aes(
          ymin = lo,
          ymax = hi,
          fill = qname,
          col = qname,
          group = qname
        ),
        alpha = alpha.sim.stat,
        col = NA,
        na.rm = TRUE
      )
  } else {
    g <- g +
      ggplot2::geom_rect(
        aes(
          xmin = xleft,
          xmax = xright,
          ymin = lo,
          ymax = hi,
          fill = qname,
          col = qname,
          group = qname
        ),
        alpha = alpha.sim.stat,
        col = NA,
        na.rm = TRUE
      )
  }

  # Add simulated percentiles
  g <- g +
    do.call(ggplot2::geom_line, c(
      list(
        mapping = ggplot2::aes(y = y, linetype = qname, color = qname),
        na.rm = TRUE
      ),
      .lw(if (is.null(size.sim.stat)) 0.5 else size.sim.stat)
    ))

  .vpcplot_finish_stats(
    g, vpc, leg, myData, show.points, color.points, color.obs.stat,
    PI.identify.outlier
  )
}

# What the binless and the binned plots have in common after the bands and
# lines: the outliers, the observed points, the legend scales and guides.
.vpcplot_finish_stats <- function(g, vpc, leg, myData, show.points,
                                  color.points, color.obs.stat,
                                  PI.identify.outlier) {
  y <- NULL
  # Plot outliers
  if (PI.identify.outlier) {
    g <- g +
      ggplot2::geom_point(
        data = filter(myData, outLier != "good"),
        ggplot2::aes(y = y, shape = outLier),
        color = color.obs.stat,
        size = 3
      )
  }

  # Plot observed data points
  if (show.points) {
    g <- g + .vpcplot_points_layer(vpc, color.points)
  }

  has.outliers <- PI.identify.outlier && any(myData$outLier != "good")
  # Name the shape levels drawn: ggplot2 < 3.4.0 would otherwise show every
  # named value of the manual scale, unused ones included.
  shape.breaks <- c(
    if (show.points) "Observation",
    if (has.outliers) "Outlier"
  )
  g <- .vpcplot_stat_scales(g, leg, vpc$conf.level, shape.breaks)
  .vpcplot_stat_guides(
    g, PI.identify.outlier, show.points, color.points, color.obs.stat,
    has.outliers = has.outliers
  )
}

# Adds the column outLier: "Outlier" where the observed percentile is outside
# the simulated band, "good" otherwise.
.vpcplot_flag_outliers <- function(myData) {
  y <- NULL
  myData[
    ,
    outLier := ifelse(
      is.na(y),
      "good",
      ifelse(y < lo | y > hi, "Outlier", "good")
    )
  ]
}

# The layer of the observed points (not the censored ones), on the scale that
# the plot is drawn on.
.vpcplot_points_layer <- function(vpc, color.points) {
  x <- y <- fct <- NULL
  points.dat <- copy(vpc$obs)
  if (isTRUE(vpc$cor)) {
    if (isTRUE(vpc$loess.ypc)) {
      points.dat[, y := l.ypc]
    } else {
      points.dat[, y := ypc]
    }
  }

  if (isTRUE(vpc$lnDV)) {
    points.dat[, y := exp(y)]
  }

  points.dat <- points.dat[!(blq | alq)]
  # A record after dropout (dropout()) is not an observation.
  if (!is.null(points.dat$miss)) {
    points.dat <- points.dat[miss == FALSE]
  }
  ggplot2::geom_point(
    data = points.dat[, fct := "Observation"],
    ggplot2::aes(x = x, y = y, shape = fct),
    color = color.points,
    size = 1,
    alpha = 0.4
  )
}

# The manual scales that make up the legend of the bands and percentiles.
.vpcplot_stat_scales <- function(g, leg, conf.level,
                                 shape.breaks = names(leg$myShape)) {
  g +
    ggplot2::scale_fill_manual(
      name = sprintf(leg$fillTitle, 100 * conf.level),
      values = leg$myFill,
      breaks = leg$qlvls,
      labels = leg$qlbls
    ) +
    ggplot2::scale_color_manual(
      name = leg$colLtyTitle,
      values = leg$myCols,
      breaks = leg$qlvls,
      labels = leg$qlbls
    ) +
    ggplot2::scale_linetype_manual(
      name = leg$colLtyTitle,
      values = leg$myLty,
      breaks = leg$qlvls,
      labels = leg$qlbls
    ) +
    ggplot2::scale_shape_manual(
      name = NULL,
      values = leg$myShape,
      breaks = shape.breaks
    )
}

# The order and appearance of the legend entries. The shape legend has one
# entry per shape level present in the plot (observed points, outliers), so the
# colours to override are those of the levels present.
.vpcplot_stat_guides <- function(g, PI.identify.outlier, show.points,
                                 color.points, color.obs.stat,
                                 has.outliers = PI.identify.outlier) {
  shape.colors <- c(
    if (show.points) color.points,
    if (PI.identify.outlier && has.outliers) color.obs.stat
  )
  g <- g +
    ggplot2::guides(
      color = ggplot2::guide_legend(order = if (length(shape.colors)) 2 else 1),
      linetype = ggplot2::guide_legend(order = if (length(shape.colors)) 2 else 1),
      fill = ggplot2::guide_legend(order = if (length(shape.colors)) 3 else 2)
    )
  if (length(shape.colors)) {
    g <- g +
      ggplot2::guides(
        shape = ggplot2::guide_legend(
          override.aes = list(
            color = shape.colors,
            size = rep(3, length(shape.colors))
          ),
          order = 1
        )
      )
  }
  g
}

# The rug of the bin boundaries (binned VPCs only).
.vpcplot_boundaries <- function(g, vpc) {
  x <- NULL
  . <- list
  if (is.null(vpc$rqss.obs.fits)) {
    if (!is.null(vpc$strat)) {
      binInfo <- bininfo(vpc)
      boundaries <- binInfo[,
        .(x = sort(unique(c(xleft, xright)))),
        by = names(vpc$strat)
      ]
    } else {
      binInfo <- bininfo(vpc)
      boundaries <- binInfo[, .(x = sort(unique(c(xleft, xright))))]
    }

    g <- g +
      do.call(ggplot2::geom_rug, c(
        list(data = boundaries, mapping = ggplot2::aes(x = x), sides = "t"),
        .lw(1)
      ))
  }
  g
}

# Facets of a continuous plot: by percentile (facet = TRUE) and/or by stratum.
.vpcplot_continuous_facets <- function(g, vpc, facet, facet.scales) {
  strat_names <- names(vpc$strat)
  if (!is.null(vpc$strat)) {
    # Backtick the names so that non-syntactic ones survive as.formula().
    strat_names <- paste0("`", strat_names, "`")
  }

  if (facet) {
    if (!is.null(vpc$strat)) {
      g <- g +
        ggplot2::facet_grid(
          as.formula(paste(
            "qname ~",
            paste0(strat_names, collapse = " + "),
            sep = " "
          )),
          scales = facet.scales,
          as.table = FALSE
        )
    } else {
      g <- g +
        ggplot2::facet_grid(
          qname ~ .,
          scales = facet.scales,
          as.table = FALSE
        )
    }
  } else {
    if (!is.null(vpc$strat)) {
      # Rows and columns as in the stratification formula; vars() of symbols
      # copes with names that are not syntactic (e.g. `I(DOSE > 100)`).
      layout <- vpc$strat.layout
      if (is.null(layout)) {
        layout <- list(rows = character(), cols = names(vpc$strat))
      }
      sv <- function(nm) {
        if (length(nm)) ggplot2::vars(!!!rlang::syms(nm)) else NULL
      }
      g <- g + ggplot2::facet_grid(
        rows = sv(layout$rows), cols = sv(layout$cols), scales = facet.scales
      )
    }
  }
  g
}

# ---- vpcplot(): categorical VPC ----------------------------------------------

.vpcplot_categorical <- function(vpc, cat.levels, cat.labels, cat.labels.color,
                                 cat.labels.lty, cat.obs.color,
                                 cat.fct.obs.color, cat.fct.sim.color,
                                 alpha.sim.stat, xlab, ylab, legend.position,
                                 facet, facet.scales, facet.label) {
  vpc$stats <- .vpcplot_cat_levels(
    vpc$stats, cat.levels, cat.labels, cat.labels.color
  )

  # Set xlab and ylab
  if (!is.null(ylab)) {
    if (is.na(ylab)) {
      ylab <- sprintf(
        "Observed/Simulated proportions with %s%% CI",
        100 * vpc$conf.level
      )
    }
  }
  if (!is.null(xlab)) {
    if (is.na(xlab)) xlab <- "Time"
  }

  if (vpc$vpc.method$method == "binless") {
    xvar <- sym("x")
  }
  if (vpc$vpc.method$method != "binless") {
    xvar <- sym("xbin")
  }

  g <- .vpcplot_cat_layers(vpc$stats, xvar, facet, alpha.sim.stat, cat.obs.color)
  g <- .vpcplot_cat_facets(g, vpc$strat, facet, facet.scales, facet.label)

  if (facet) {
    g <- g +
      scale_color_manual(
        name = NULL,
        breaks = c("Observed median", "Simulated median"),
        values = c(cat.fct.obs.color, cat.fct.sim.color),
        labels = c(
          "Observed median",
          sprintf("Simulated median with %s%% CI", 100 * vpc$conf.level)
        )
      ) +
      scale_fill_manual(
        name = NULL,
        breaks = c("Observed median", "Simulated median"),
        values = c(NA, cat.fct.sim.color),
        labels = c(
          "Observed median",
          sprintf("Simulated median with %s%% CI", 100 * vpc$conf.level)
        )
      ) +
      guides(
        fill = guide_legend(order = 1),
        color = guide_legend(order = 1)
      ) +
      ggplot2::theme(legend.box = "horizontal")
  } else {
    g <- .vpcplot_cat_legend(
      g, vpc$stats, vpc$conf.level, cat.labels.color, cat.labels.lty
    )
  }

  g +
    ggplot2::theme(
      legend.position = legend.position,
      legend.spacing = unit(.1, "cm"),
      legend.direction = "horizontal",
      legend.key.size = unit(.90, "cm"),
      legend.title = element_text(size = rel(0.85)),
      legend.margin = margin(t = 0, unit = "cm")
    ) +
    ggplot2::labs(x = xlab, y = ylab)
}

# Restricts the statistics to the category levels asked for with cat.levels
# and labels them with cat.labels; checks the three arguments agree.
.vpcplot_cat_levels <- function(stats, cat.levels, cat.labels,
                                cat.labels.color) {
  if (!is.null(cat.levels)) {
    if (is.null(cat.labels)) {
      cat.labels <- cat.levels
    }
    cat.levels <- paste0("prop", cat.levels)

    if (!any(levels(stats$pname) %in% cat.levels)) {
      stop(
        "At least one of the values in cat.levels must match one of the category levels that are present in the data.\n"
      )
    }
    if (length(cat.levels) != length(cat.labels)) {
      stop("Length of cat.levels does not match the length of cat.labels.\n")
    }
    if (
      !is.null(cat.labels.color) &&
        length(cat.levels) != length(cat.labels.color)
    ) {
      stop(
        "Length of cat.levels does not match the length of cat.labels.color.\n"
      )
    }
    stats <- stats %>%
      filter(as.character(pname) %in% cat.levels) %>%
      droplevels()

    stats$pname <- factor(
      stats$pname,
      levels = cat.levels,
      labels = cat.labels
    )
  }
  stats
}

# The lines, ribbons and points of the categorical plot.
.vpcplot_cat_layers <- function(stats, xvar, facet, alpha.sim.stat,
                                cat.obs.color) {
  y <- type <- NULL
  if (facet) {
    ggplot() +
      geom_line(
        data = stats %>% mutate(type = "Observed median"),
        aes(x = !!xvar, y = y, color = type),
        alpha = 0.7
      ) +
      geom_ribbon(
        data = stats %>% mutate(type = "Simulated median"),
        aes(x = !!xvar, ymin = lo, ymax = hi, group = pname, fill = type),
        alpha = alpha.sim.stat,
        col = NA
      ) +
      geom_line(
        data = stats %>% mutate(type = "Simulated median"),
        aes(x = !!xvar, y = md, group = pname, color = type)
      ) +
      geom_point(
        data = stats %>% mutate(type = "Observed median"),
        aes(x = !!xvar, y = y, color = type, fill = type),
        alpha = 0.6
      )
  } else {
    ggplot(stats, aes(x = !!xvar)) +
      geom_line(
        aes(y = y, linetype = pname),
        alpha = 0.7,
        color = cat.obs.color
      ) +
      geom_ribbon(
        aes(ymin = lo, ymax = hi, fill = pname, color = pname, group = pname),
        alpha = alpha.sim.stat,
        col = NA
      ) +
      geom_line(aes(y = md, col = pname, group = pname)) +
      geom_point(aes(x = !!xvar, y = y), alpha = 0.6, color = cat.obs.color)
  }
}

# Facets of a categorical plot: by category (facet = TRUE) and/or by stratum.
.vpcplot_cat_facets <- function(g, strat, facet, facet.scales, facet.label) {
  stratnames <- names(strat)
  if (!is.null(strat)) {
    # Backtick the names so that non-syntactic ones survive as.formula().
    names(strat) <- paste0("`", stratnames, "`")
  }

  if (facet) {
    if (!is.null(strat)) {
      #### Fixed by CA ####
      if (facet.label) {
        g <- g +
          ggplot2::facet_grid(
            as.formula(paste(
              paste0(names(strat), collapse = " + "),
              "~",
              "pname",
              sep = " "
            )),
            scales = facet.scales,
            as.table = TRUE,
            labeller = label_both
          )
      } else {
        g <- g +
          ggplot2::facet_grid(
            as.formula(paste(
              paste0(names(strat), collapse = " + "),
              "~",
              "pname",
              sep = " "
            )),
            scales = facet.scales,
            as.table = TRUE
          )
      }
    } else {
      if (facet.label) {
        g <- g +
          ggplot2::facet_grid(
            ~pname,
            scales = facet.scales,
            as.table = FALSE,
            labeller = label_both
          )
      } else {
        g <- g +
          ggplot2::facet_grid(~pname, scales = facet.scales, as.table = FALSE)
      }
    }
  } else {
    if (!is.null(strat)) {
      g <- g + ggplot2::facet_wrap(
        ggplot2::vars(!!!rlang::syms(stratnames)),
        scales = facet.scales
      )
    }
  }
  g
}

# The legend of the categorical plot when it is not faceted by category.
.vpcplot_cat_legend <- function(g, stats, conf.level, cat.labels.color,
                                cat.labels.lty) {
  if (is.null(cat.labels.color)) {
    myCols <- .get_colors(length(levels(stats$pname)))
  }
  if (!is.null(cat.labels.color)) {
    myCols <- cat.labels.color
  }

  if (is.null(cat.labels.lty)) {
    myLty <- .get_lines(length(levels(stats$pname)))
  }
  if (!is.null(cat.labels.lty)) {
    myLty <- cat.labels.lty
  }
  g +
    scale_color_manual(
      name = sprintf("Simulated median with %s%% CI", 100 * conf.level),
      breaks = levels(stats$pname),
      values = myCols,
      labels = levels(stats$pname)
    ) +
    scale_fill_manual(
      name = sprintf("Simulated median with %s%% CI", 100 * conf.level),
      breaks = levels(stats$pname),
      values = myCols,
      labels = levels(stats$pname)
    ) +
    scale_linetype_manual(
      name = "Observed median",
      breaks = levels(stats$pname),
      values = myLty,
      labels = levels(stats$pname)
    ) +
    guides(
      fill = guide_legend(order = 2),
      color = guide_legend(order = 2),
      linetype = guide_legend(order = 1)
    ) +
    ggplot2::theme(legend.box = "vertical")
}


.get_colors <- function(n) {
  colors <- c("green", "blue", "red", "orange", "purple", "yellow")
  if (n <= 1) {
    return("black")
  }
  # Beyond six categories, recycle the palette.
  rep_len(colors, n)
}


.get_lines <- function(n) {
  lines <- c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash")
  if (n <= 1) {
    return("solid")
  }
  rep_len(lines, n)
}

# TRUE when PhRame, which draws the stamp of add.stamp = TRUE, is installed.
# A function of its own, so that the tests can mock it.
.phrame_installed <- function() requireNamespace("PhRame", quietly = TRUE)
