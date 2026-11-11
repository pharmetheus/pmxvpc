#' reference corrected Visual Predictive Check (rcVPC)
#' @details This function creates a reference corrected Visual Predictive Check (rcVPC).
#'
#' \strong{The REP and REF columns.} Each simulated record is paired with the
#' record of the simulated reference data (\code{refdata}) that has the same
#' \code{REP} and \code{REF} values, so \code{simdata} and \code{refdata}
#' (and \code{PRED_simdata} and \code{PRED_refdata} when
#' \code{IDV_refcorr = TRUE}) must all contain these two columns:
#' \itemize{
#'   \item \code{REP}: the replicate number of the simulation. The replicates
#'   must follow the order of the simulated data given to
#'   \code{\link{simulated}}; the numbering need not start at 1.
#'   \item \code{REF}: an identifier of the observation within a replicate,
#'   the same in every replicate and the same in the simulated and the
#'   reference data, e.g. the row number of the observed record. A record in
#'   \code{simdata} and the record in \code{refdata} that describe the same
#'   observation (same subject and time, simulated with the reference
#'   settings) must have the same \code{REF}. The reference-correction
#'   variability is calculated per \code{REF}, across replicates.
#' }
#' A missing column, a \code{REP}/\code{REF} combination missing from a
#' reference data set, or a different number of rows in \code{simdata} and the
#' simulated data is an error.
#'
#' When \code{IDV_refcorr = TRUE}, the observations with an independent
#' variable equal to 0 (in the observed \code{x}) are removed from the object,
#' including from the data stored in it, so that \code{\link{censoring}},
#' \code{\link{stratify}} and \code{\link{binning}} see the same rows. The
#' \code{x} given to \code{\link{observed}} should then be the same variable,
#' on the same scale, as \code{xref}.
#'
#' Without \code{IDV_refcorr}, the independent variable of the observed and
#' simulated data is left as it is and \code{xref} is not used.
#'
#' The independent variable must vary between the replicates (the correction
#' divides by its standard deviation across them): it is an error if it is the
#' same in every replicate, as a nominal time is.
#'
#' On the normal scale (\code{log = FALSE}) the variability correction takes
#' the logarithm of the simulated and reference values, so a value that is
#' zero or negative gives \code{NA} for all the records with the same
#' \code{REF}; a warning reports the number of such values.
#' @title refcorrect
#' @param o tidyvpc object
#' @param yref dependent variable
#' @param xref independent variable (used if \code{IDV_refcorr = TRUE})
#' @param ypred population prediction variable
#' @param refdata simulated reference data; must contain the columns \code{REP} and \code{REF}
#'   (see Details)
#' @param obsdata Deprecated and unused. A warning is given if it is supplied.
#' @param simdata simulated data, with the columns \code{REP} and \code{REF}
#'   (see Details); by default the simulated data stored in \code{o}
#' @param PRED_simdata the simulated data with the prediction variable of the independent variable, with the same variable name as xref (legacy; not required if \code{xpred} is supplied)
#' @param PRED_refdata the simulated reference data with the prediction variable of the independent variable, with the same variable name as xref (legacy; not required if \code{xpred} is supplied)
#' @param log logical indicating whether the DV was modeled on the logarithmic scale; by default taken from \code{o}
#' @param IDV_refcorr experimental, not yet recommended for routine use: if
#'   \code{TRUE}, the independent variable is reference corrected as well
#' @param xpred experimental, used only with \code{IDV_refcorr = TRUE}: variable
#'   name for the prediction of the independent variable in \code{simdata} and
#'   \code{refdata}. If supplied, \code{PRED_simdata} and \code{PRED_refdata}
#'   are not required.
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return Updates \code{tidyvpcobj} with required information to performing Reference correction which include \code{cor} logical indicating whether
#'   corrected VPC is to be performed, \code{cor.log} logical indicating whether the DV is on a log-scale.
#' @references Ibrahim MMA, Jonsson EN, Bergstrand M (2025). The
#'   Reference-Corrected Visual Predictive Check: A More Intuitive Diagnostic
#'   for Non-Linear Mixed Effects Models. \emph{The AAPS Journal} 27(4):86.
#'   \doi{10.1208/s12248-025-01065-2}
#' @examples
#' require(magrittr)
#'
#' # rc_obs, rc_sim and rc_ref are synthetic: the same study design
#' # simulated with the doses of the design (rc_sim) and with a reference
#' # dose of 200 mg for everyone (rc_ref). REF identifies the observation
#' # within a replicate; REP is the replicate.
#' vpc <- observed(rc_obs, x = TIME, yobs = DV) %>%
#'   simulated(rc_sim, ysim = DV) %>%
#'   refcorrect(refdata = rc_ref, yref = DV, xref = TIME, ypred = PRED) %>%
#'   binning(bin = TIME) %>%
#'   vpcstats(qpred = c(0.1, 0.5, 0.9))
#'
#' vpcplot(vpc, logy = TRUE, xlab = "Time (h)", ylab = "Concentration (mg/L)")
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{binning}} \code{\link{vpcstats}}
#' @export
# Function to calculate rpvcDV and rpvcDVobs for DV:
refcorrect <- function(o, ...) UseMethod("refcorrect")

#' @rdname refcorrect
#' @export
refcorrect.tidyvpcobj <- function(o,
                                  yref,
                                  xref,
                                  ypred,
                                  refdata,
                                  obsdata = NULL,
                                  simdata = o$simdata,
                                  PRED_simdata = NULL,
                                  PRED_refdata = NULL,
                                  IDV_refcorr = FALSE,
                                  xpred = NULL,
                                  log = o$lnDV,
                                  ...) {
  rlang::check_dots_empty()
  if (!is.null(o$vpc.method)) {
    stop("refcorrect() should be used before binning()")
  }
  if (!missing(obsdata)) {
    warning(
      "refcorrect(): the `obsdata` argument is deprecated and unused; ",
      "it will be removed in a future version.",
      call. = FALSE
    )
  }

  DV <- rlang::enquo(yref)
  PRED <- rlang::enquo(ypred)
  XPRED <- rlang::enquo(xpred)
  has_xpred <- !rlang::quo_is_null(XPRED)
  nrep <- max(o$sim$repl)

  # The prediction data sets are read only for the prediction of the
  # independent variable, and only when it does not come from xpred.
  require_pred <- IDV_refcorr && !has_xpred
  .rc_check_unused(
    "refcorrect", has_xpred, IDV_refcorr, require_pred,
    PRED_simdata, PRED_refdata
  )

  .rc_check_input(
    "refcorrect",
    o,
    simdata = simdata,
    refdata = refdata,
    PRED_simdata = if (IDV_refcorr && !has_xpred) PRED_simdata else NULL,
    PRED_refdata = if (IDV_refcorr && !has_xpred) PRED_refdata else NULL,
    require_pred = require_pred
  )

  if (IDV_refcorr) {
    IDV <- rlang::enquo(xref)
    if (has_xpred) {
      merged_data <- .rcp_merge_idv_xpred(
        o, nrep, simdata, refdata, DV, PRED, IDV, XPRED
      )
    } else {
      merged_data <- .rcp_merge_idv(
        o, nrep, simdata, refdata, PRED_simdata, PRED_refdata, DV, PRED, IDV
      )
    }
  } else {
    merged_data <- .rcp_merge(o, nrep, simdata, refdata, DV, PRED)
  }

  if (!log) {
    .rc_warn_nonpositive(
      "refcorrect", merged_data,
      c("sim_DV", "ref_DV", "sim_PRED", "ref_PRED"), 0
    )
  }

  merged_data <- .rcp_correct(merged_data, log)
  if (IDV_refcorr) merged_data <- .rc_idv_columns(merged_data)

  o <- .rc_scale_and_store(
    o, merged_data, IDV_refcorr,
    function(m) .rcp_rpvc(m, log),
    idv.name = if (IDV_refcorr) rlang::as_label(IDV), fun = "refcorrect"
  )

  update(o, cor = TRUE, cortype = "Reference", cor.log = log)
}

# ---- refcorrect(): the pieces specific to it ---------------------------------

# Merges the observed and simulated data with the reference data, without
# correcting the independent variable.
.rcp_merge <- function(o, nrep, simdata, refdata, DV, PRED) {
  # Read observed DV
  obsDV <- rep(o$obs$y, nrep)

  # Read PRED and simulated DV:
  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsDV,
      sim_DV = o$sim$y,
      sim_PRED = !!PRED,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  # Read simulated DVref & PREDref:
  sim2 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_PRED = !!PRED,
      ref_DV = !!DV
    ) %>%
    dplyr::select(NREF, ref_PRED, ref_DV)

  .rc_merge("refcorrect", sim1, sim2, names = "refdata")
}

# The same with the correction of the independent variable (IDV_refcorr).
.rcp_merge_idv <- function(o, nrep, simdata, refdata, PRED_simdata,
                           PRED_refdata, DV, PRED, IDV) {
  # Read observed DV
  obsDV <- rep(o$obs$y, nrep)
  obsIDV <- rep(o$obs$x, nrep)

  # Read PRED and simulated DV:
  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsDV,
      sim_DV = o$sim$y,
      obs_IDV = obsIDV,
      sim_IDV = !!IDV,
      sim_PRED = !!PRED,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  # Read PRED of IDV:
  sim2 <- PRED_simdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      IDV_PRED = !!IDV
    ) %>%
    dplyr::select(NREF, IDV_PRED)

  # Read simulated DVref & PREDref:
  sim3 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_DV = !!DV,
      ref_PRED = !!PRED,
      ref_IDV = !!IDV
    ) %>%
    dplyr::select(NREF, ref_PRED, ref_DV, ref_IDV)

  # Read PRED of ref_IDV:
  sim4 <- PRED_refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_IDV_PRED = !!IDV
    ) %>%
    dplyr::select(NREF, ref_IDV_PRED)

  .rc_merge(
    "refcorrect", sim1, sim2, sim3, sim4,
    names = c("PRED_simdata", "refdata", "PRED_refdata")
  ) %>%
    .rc_ridv_ipred()
}

# The same with IDV_refcorr using xpred column directly from simdata and refdata
.rcp_merge_idv_xpred <- function(o, nrep, simdata, refdata, DV, PRED, IDV, XPRED) {
  obsDV <- rep(o$obs$y, nrep)
  obsIDV <- rep(o$obs$x, nrep)

  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsDV,
      sim_DV = o$sim$y,
      obs_IDV = obsIDV,
      sim_IDV = !!IDV,
      sim_PRED = !!PRED,
      IDV_PRED = !!XPRED,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  sim2 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_DV = !!DV,
      ref_PRED = !!PRED,
      ref_IDV = !!IDV,
      ref_IDV_PRED = !!XPRED
    ) %>%
    dplyr::select(NREF, ref_PRED, ref_DV, ref_IDV, ref_IDV_PRED)

  .rc_merge("refcorrect", sim1, sim2, names = "refdata") %>%
    .rc_ridv_ipred()
}

# Prediction corrected DV and ODV (pc step of the correction).
.rcp_correct <- function(merged_data, log) {
  if (log) {
    merged_data %>%
      dplyr::mutate(
        lnDVref = ref_DV,
        rpcDV = sim_DV + (ref_PRED - sim_PRED),
        lnrpcDV = rpcDV,
        rpcDVobs = obs_DV + (ref_PRED - sim_PRED),
        lnrpcDVobs = rpcDVobs
      )
  } else {
    merged_data %>%
      dplyr::mutate(
        lnDVref = log(ref_DV),
        rpcDV = sim_DV * ref_PRED / sim_PRED,
        lnrpcDV = log(rpcDV),
        rpcDVobs = obs_DV * ref_PRED / sim_PRED,
        lnrpcDVobs = log(rpcDVobs)
      )
  }
}

# Variability corrected DV and ODV (rpvc step of the correction).
.rcp_rpvc <- function(merged_data, log) {
  if (log) {
    merged_data %>%
      dplyr::mutate(
        rpvcDV = ref_PRED + (lnrpcDV - ref_PRED) * (SDlnDVref / SDlnrpcDV),
        rpvcDVobs = ref_PRED +
          (lnrpcDVobs - ref_PRED) * (SDlnDVref / SDlnrpcDV)
      )
  } else {
    merged_data %>%
      dplyr::mutate(
        rpvcDV = exp(
          log(ref_PRED) + (lnrpcDV - log(ref_PRED)) * (SDlnDVref / SDlnrpcDV)
        ),
        rpvcDVobs = exp(
          log(ref_PRED) +
            (lnrpcDVobs - log(ref_PRED)) * (SDlnDVref / SDlnrpcDV)
        )
      )
  }
}

#' No ref correction for Visual Predictive Check (VPC)
#'
#' Optional function to use indicating no ref correction for VPC.
#'
#' @title norefcorrect
#' @param o tidyvpcobj
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @examples
#' require(magrittr)
#'
#' # Reference correct, then switch the correction off again
#' vpc <- observed(rc_obs, x = TIME, yobs = DV) %>%
#'   simulated(rc_sim, ysim = DV) %>%
#'   refcorrect(refdata = rc_ref, yref = DV, xref = TIME, ypred = PRED) %>%
#'   norefcorrect() %>%
#'   binning(bin = TIME) %>%
#'   vpcstats()
#' @export
norefcorrect <- function(o, ...) UseMethod("norefcorrect")

#' @rdname norefcorrect
#' @export
norefcorrect.tidyvpcobj <- function(o, ...) {
  rlang::check_dots_empty()
  update(o, cor = FALSE)
}

# ---- Helpers shared by refcorrect() and refcorrectCFB() ----------------------

# Checks the REP and REF columns of a data set used by the reference
# correction; `fn` is the calling function and `name` the argument.
# Stops when xpred, PRED_simdata or PRED_refdata is given but would not be
# read, so that a call never silently drops an argument.
.rc_check_unused <- function(fn, has_xpred, IDV_refcorr, require_pred,
                             PRED_simdata, PRED_refdata) {
  if (has_xpred && !IDV_refcorr) {
    stop(
      fn, "(): `xpred` is used only with IDV_refcorr = TRUE.",
      call. = FALSE
    )
  }
  given <- c(
    PRED_simdata = !is.null(PRED_simdata),
    PRED_refdata = !is.null(PRED_refdata)
  )
  if (!require_pred && any(given)) {
    stop(
      fn, "(): ", paste0("`", names(given)[given], "`", collapse = " and "),
      " not used: the predictions come from `ypred`",
      if (IDV_refcorr) " and `xpred`",
      ". Give either the prediction columns or the prediction data sets.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

.rc_check_columns <- function(fn, name, data) {
  if (!is.data.frame(data)) {
    stop(
      fn, "(): `", name, "` must be a data.frame",
      if (is.null(data)) " (it is NULL)." else ".",
      call. = FALSE
    )
  }
  missing_cols <- setdiff(c("REP", "REF"), names(data))
  if (length(missing_cols) > 0) {
    stop(
      fn, "(): `", name, "` has no ", paste(missing_cols, collapse = " or "),
      " column. ", fn, "() pairs each row of `simdata` with the row of ",
      "`refdata` that has the same REP and REF, so all the simulated data ",
      "sets need both: REP is the replicate number and REF identifies the ",
      "observation within a replicate (the same in every replicate and in ",
      "every data set). See ?", fn, ".",
      call. = FALSE
    )
  }
  for (col in c("REP", "REF")) {
    if (anyNA(data[[col]]) || !is.numeric(data[[col]])) {
      stop(
        fn, "(): the ", col, " column of `", name,
        "` must be numeric without missing values.",
        call. = FALSE
      )
    }
  }
  invisible(data)
}

# Input checks for the reference correction. Errors name the argument at fault.
.rc_check_input <- function(fn, o, simdata, refdata, PRED_simdata,
                            PRED_refdata, require_pred) {
  if (is.null(o$sim) || is.null(o$obs)) {
    stop(
      fn, "(): observed() and simulated() must be applied before ", fn,
      "().",
      call. = FALSE
    )
  }
  .rc_check_columns(fn, "simdata", simdata)
  .rc_check_columns(fn, "refdata", refdata)
  if (require_pred) {
    .rc_check_columns(fn, "PRED_simdata", PRED_simdata)
    .rc_check_columns(fn, "PRED_refdata", PRED_refdata)
  } else {
    if (!is.null(PRED_simdata)) .rc_check_columns(fn, "PRED_simdata", PRED_simdata)
    if (!is.null(PRED_refdata)) .rc_check_columns(fn, "PRED_refdata", PRED_refdata)
  }

  # The observed and simulated values are paired with simdata by position.
  if (nrow(simdata) != nrow(o$sim)) {
    stop(
      fn, "(): `simdata` has ", nrow(simdata), " rows but the simulated ",
      "data given to simulated() has ", nrow(o$sim), ".",
      call. = FALSE
    )
  }
  rep_order <- match(simdata$REP, unique(simdata$REP))
  if (!identical(as.integer(rep_order), as.integer(o$sim$repl))) {
    stop(
      fn, "(): REP in `simdata` does not number the replicates in the order ",
      "of the simulated data given to simulated() (replicate 1 first, then ",
      "replicate 2, and so on, with the same number of rows in each).",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Joins the simulated data (`sim1`, with the columns .row and .repl added by
# the caller) to the other data sets by NREF = REP * 1E8 + REF, checks that
# every simulated row found exactly one partner in each, and returns the rows
# in the order of the simulated data. merge() would return them sorted by NREF,
# which is a different order whenever simdata is not sorted by REP and REF.
.rc_merge <- function(fn, sim1, sim2, sim3 = NULL, sim4 = NULL, names) {
  others <- Filter(Negate(is.null), list(sim2, sim3, sim4))
  # `names` gives the argument of each partner, in the order sim2, sim3, sim4.
  if (length(names) != length(others)) {
    stop("internal error: .rc_merge() names do not match the data sets.")
  }
  for (i in seq_along(others)) {
    nref <- others[[i]]$NREF
    if (anyDuplicated(nref) > 0) {
      stop(
        fn, "(): `", names[i], "` has several rows with the same REP and ",
        "REF; REP and REF must identify one row.",
        call. = FALSE
      )
    }
    absent <- !(sim1$NREF %in% nref)
    if (any(absent)) {
      stop(
        fn, "(): ", sum(absent), " of the ", nrow(sim1), " rows of `simdata` ",
        "have no row in `", names[i], "` with the same REP and REF (e.g. REP ",
        sim1$REP[absent][1], ", REF ", sim1$REF[absent][1], ").",
        call. = FALSE
      )
    }
  }

  if (length(others) == 1) {
    merged <- merge(sim1, sim2, by = "NREF")
  } else {
    merged <- merge(
      merge(sim1, sim2, by = "NREF"),
      merge(sim4, sim3, by = "NREF"),
      by = "NREF"
    )
  }
  if (nrow(merged) != nrow(sim1)) {
    stop(
      fn, "(): merging `simdata` with the reference data gave ", nrow(merged),
      " rows instead of ", nrow(sim1), ".",
      call. = FALSE
    )
  }
  merged[order(merged$.row), ]
}

# Warns, with a count, about simulated and reference values that make the
# logarithm of the normal-scale variability correction undefined (value <=
# `lb`): the reference-corrected values of their REF group are NA.
.rc_warn_nonpositive <- function(fn, data, cols, lb) {
  bad <- Reduce(`|`, lapply(cols, function(col) {
    value <- data[[col]]
    !is.na(value) & value <= lb
  }))
  n <- sum(bad)
  if (n > 0) {
    refs <- sort(unique(data$REF[bad]))
    warning(
      fn, "(): ", n, " simulated or reference value(s) of ",
      paste(cols, collapse = ", "), " are <= ", lb,
      ", which cannot be log-transformed on the normal scale. The reference ",
      "corrected values are NA for REF ",
      paste(utils::head(refs, 10), collapse = ", "),
      if (length(refs) > 10) ", ..." else "",
      " (", length(refs), " REF value(s)).",
      call. = FALSE
    )
  }
  invisible(n)
}

# Removes the observations with x == 0 (and NA) from every row-aligned
# component of `o`: obs, sim, data, strat, pred and simdata. `merged_data` is
# the merged reference-correction data after the same rows were dropped, used
# to check that the two agree.
.rc_drop_x0 <- function(o, merged_data) {
  keep_obs <- !is.na(o$obs$x) & o$obs$x != 0
  keep_sim <- rep(keep_obs, max(o$sim$repl))
  if (sum(keep_sim) != nrow(merged_data)) {
    stop("internal error: the rows kept in the object and in the merged ",
      "reference data differ.",
      call. = FALSE
    )
  }
  rows <- function(x, .rc_keep_) {
    if (is.null(x) || NROW(x) != length(.rc_keep_)) {
      return(x)
    }
    if (data.table::is.data.table(x)) {
      x[.rc_keep_]
    } else if (is.data.frame(x)) {
      x[.rc_keep_, , drop = FALSE]
    } else {
      x[.rc_keep_]
    }
  }
  o$obs <- rows(o$obs, keep_obs)
  o$sim <- rows(o$sim, keep_sim)
  o$data <- rows(o$data, keep_obs)
  o$strat <- rows(o$strat, keep_obs)
  o$pred <- rows(o$pred, keep_obs)
  o$simdata <- rows(o$simdata, keep_sim)
  o
}

# The ratio of the reference to the simulated prediction of the independent
# variable (1 where either is below 1E-6), added to the merged data, and the
# observations with an observed x of 0 removed (they are not corrected).
.rc_ridv_ipred <- function(merged_data) {
  merged_data %>%
    dplyr::mutate(
      RIDV_IPRED = ifelse(
        ref_IDV_PRED < 1E-6 | IDV_PRED < 1E-6,
        1,
        ref_IDV_PRED / IDV_PRED
      )
    ) %>%
    filter(obs_IDV != 0)
}

# The corrected independent variable on the log scale (with the reference
# values), after the prediction correction of the DV.
.rc_idv_columns <- function(merged_data) {
  merged_data %>%
    dplyr::mutate(
      lnIDVref = log_protected(ref_IDV),
      rpcIDV = sim_IDV * RIDV_IPRED,
      lnrpcIDV = log_protected(rpcIDV),
      rpcIDVobs = obs_IDV * RIDV_IPRED,
      lnrpcIDVobs = log_protected(rpcIDVobs)
    )
}

# Adds the standard deviation, by REF, of each of `vars` as SD<var>.
.rc_add_sd <- function(merged_data, vars) {
  for (v in vars) {
    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, v, by = "REF"),
      by = "REF"
    ) %>%
      rename(!!paste0("SD", v) := "SD")
  }
  merged_data
}

# The variability correction of the independent variable. The centre of the
# correction is the logarithm of the reference IDV prediction, protected
# against a prediction of 0 as lnIDVref is.
.rc_idv_rpvc <- function(merged_data) {
  merged_data %>%
    dplyr::mutate(lnIDV_centre = log_protected(ref_IDV_PRED)) %>%
    dplyr::mutate(
      rpvcIDV = exp(
        lnIDV_centre +
          (lnrpcIDV - lnIDV_centre) * (SDlnIDVref / SDlnrpcIDV)
      ),
      rpvcIDVobs = exp(
        lnIDV_centre +
          (lnrpcIDVobs - lnIDV_centre) * (SDlnIDVref / SDlnrpcIDV)
      )
    )
}

# The variability correction of the independent variable divides by the
# standard deviation, across the replicates, of the reference IDV and of the
# corrected simulated IDV: it is not defined when either is zero or missing
# (an IDV that is the same in every replicate, e.g. a nominal time).
.rc_check_idv_sd <- function(merged_data, idv.name, fun) {
  bad <- function(sd) any(is.na(sd) | sd < 1e-10)
  what <- c(
    if (bad(merged_data$SDlnIDVref)) "in the reference data (refdata)",
    if (bad(merged_data$SDlnrpcIDV)) {
      "of the simulated data (simdata, after the prediction correction)"
    }
  )
  if (length(what)) {
    stop(
      fun, "(): the independent variable `", idv.name, "` has a zero or ",
      "missing standard deviation across the replicates ",
      paste(what, collapse = " and "), ", so it cannot be reference ",
      "corrected (IDV_refcorr = TRUE; the correction divides by it). ",
      "The independent variable has to vary between replicates (it should ",
      "be simulated, not a nominal time); use IDV_refcorr = FALSE otherwise.",
      call. = FALSE
    )
  }
  invisible()
}

# The steps after the prediction correction, shared by refcorrect() and
# refcorrectCFB(): the standard deviations by REF, the variability correction
# (`add_rpvc` adds rpvcDV and rpvcDVobs) and the write-back into the object.
.rc_scale_and_store <- function(o, merged_data, idv, add_rpvc,
                                idv.name = "xref", fun = "refcorrect") {
  ## Calculate SD of DV, DVref (and IDV, IDVref)
  merged_data <- .rc_add_sd(
    merged_data,
    c("lnrpcDV", "lnDVref", if (idv) c("lnrpcIDV", "lnIDVref"))
  )

  ## Calculate rpvc for DV, ODV (and IDV, ODV):
  merged_data <- add_rpvc(merged_data)

  if (idv) {
    .rc_check_idv_sd(merged_data, idv.name, fun)
    merged_data <- .rc_idv_rpvc(merged_data)

    # Observations with x == 0 are not corrected: they are removed from every
    # component of the object, so that the rows of o$data, o$strat, o$pred,
    # o$obs, o$sim and o$simdata stay aligned.
    o <- .rc_drop_x0(o, merged_data)

    first <- merged_data$.repl == 1
    o$obs$ypc <- merged_data$rpvcDVobs[first]
    o$sim$ypc <- merged_data$rpvcDV
    o$obs$x <- merged_data$rpvcIDVobs[first]
    o$sim$x <- merged_data$rpvcIDV
  } else {
    # x of the observed and the simulated data is left as it is: each
    # simulated row keeps the observed x of its row.
    o$obs$ypc <- merged_data$rpvcDVobs[merged_data$.repl == 1]
    o$sim$ypc <- merged_data$rpvcDV
  }
  o
}
