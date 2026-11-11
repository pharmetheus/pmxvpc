#' reference corrected Visual Predictive Check (rcVPC) for the change from baseline
#' @details This function creates a reference corrected Visual Predictive Check (rcVPC) for the change from baseline.
#' It works on the normal scale only: the correction uses the lower bound
#' \code{lb} and the \code{log} argument has no effect on the calculation
#' (it is only stored in the object as \code{cor.log}).
#'
#' \strong{The REP and REF columns.} Each simulated record is paired with the
#' record of the simulated reference data (\code{refdata}) that has the same
#' \code{REP} and \code{REF} values, so \code{simdata} and \code{refdata}
#' (and \code{PRED_simdata} and \code{PRED_refdata} when used) must all contain these two
#' columns:
#' \itemize{
#'   \item \code{REP}: the replicate number of the simulation. The replicates
#'   must follow the order of the simulated data given to
#'   \code{\link{simulated}}; the numbering need not start at 1.
#'   \item \code{REF}: an identifier of the observation within a replicate,
#'   the same in every replicate and in all four data sets, e.g. the row
#'   number of the observed record. The variability correction is calculated
#'   per \code{REF}, across replicates.
#' }
#' A missing column, a \code{REP}/\code{REF} combination missing from one of
#' the other data sets, or a different number of rows in \code{simdata} and the
#' simulated data is an error.
#'
#' When \code{IDV_refcorr = TRUE}, the observations with an independent
#' variable equal to 0 (in the observed \code{x}) are removed from the object,
#' including from the data stored in it, so that \code{\link{censoring}},
#' \code{\link{stratify}} and \code{\link{binning}} see the same rows. The
#' \code{x} given to \code{\link{observed}} should then be the same variable,
#' on the same scale, as \code{xref}. Without \code{IDV_refcorr}, the
#' independent variable of the observed and simulated data is left as it is
#' and \code{xref} is not used.
#'
#' The independent variable must vary between the replicates (the correction
#' divides by its standard deviation across them): it is an error if it is the
#' same in every replicate, as a nominal time is.
#'
#' A simulated or reference value at or below \code{lb} cannot be
#' log-transformed; it gives \code{NA} for all the records with the same
#' \code{REF}, and a warning reports the number of such values.
#' @title refcorrectCFB
#' @param o tidyvpc object
#' @param lb lower bound for the change from baseline, e.g., -100.
#' @param yref variable name for the change from baseline data item, it should be the same name across the following three input data
#' @param xref independent variable (used if \code{IDV_refcorr = TRUE})
#' @param refdata the simulated reference data; must contain the columns \code{REP} and \code{REF}
#'   (see Details)
#' @param ypred variable name for the change from baseline population prediction in
#'   \code{simdata} and \code{refdata}. If supplied, \code{PRED_simdata} and
#'   \code{PRED_refdata} are not required.
#' @param obsdata Deprecated and unused. A warning is given if it is supplied.
#' @param simdata simulated data, with the columns \code{REP} and \code{REF}
#'   (see Details); by default the simulated data stored in \code{o}
#' @param PRED_refdata change from baseline prediction for the simulated reference data
#'   (legacy; not required if \code{ypred} is supplied)
#' @param PRED_simdata change from baseline prediction for the simulated data
#'   (legacy; not required if \code{ypred} is supplied)
#' @param log has no effect: \code{refcorrectCFB()} works on the normal scale
#'   only. The value (by default taken from \code{o}) is stored as \code{cor.log}.
#' @param IDV_refcorr experimental, not yet recommended for routine use: if
#'   \code{TRUE}, the independent variable is reference corrected as well
#' @param xpred experimental, used only with \code{IDV_refcorr = TRUE}: variable
#'   name for the prediction of the independent variable in \code{simdata} and
#'   \code{refdata}. If supplied, \code{PRED_simdata} and \code{PRED_refdata}
#'   are not required for the independent variable.
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return Updates \code{tidyvpcobj} with required information to performing Reference correction which include \code{cor} logical indicating whether
#'   corrected VPC is to be performed.
#' @references Ibrahim MMA, Jonsson EN, Bergstrand M (2025). The
#'   Reference-Corrected Visual Predictive Check: A More Intuitive Diagnostic
#'   for Non-Linear Mixed Effects Models. \emph{The AAPS Journal} 27(4):86.
#'   \doi{10.1208/s12248-025-01065-2}
#' @examples
#' require(magrittr)
#'
#' # rc_obs, rc_sim and rc_ref are synthetic. CFB is a change from baseline (per
#' # cent); PRED_CFB holds its population prediction.
#' vpc <- observed(rc_obs, x = TIME, yobs = CFB) %>%
#'   simulated(rc_sim, ysim = CFB) %>%
#'   refcorrectCFB(
#'     lb = -100,
#'     yref = CFB,
#'     ypred = PRED_CFB,
#'     refdata = rc_ref
#'   ) %>%
#'   binning(bin = TIME) %>%
#'   vpcstats(qpred = c(0.1, 0.5, 0.9))
#'
#' vpcplot(vpc, xlab = "Time (h)", ylab = "Change from baseline (%)")
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{binning}} \code{\link{vpcstats}}
#' @export
# Function to calculate rpvcDV and rpvcDVobs for Change from baseline (only on normal scale):
refcorrectCFB <- function(o, ...) UseMethod("refcorrectCFB")

#' @rdname refcorrectCFB
#' @export
#'
#' @importFrom dplyr across all_of filter group_by intersect mutate rename setdiff summarise sym
#'
refcorrectCFB.tidyvpcobj <- function(o,
                                     yref,
                                     xref,
                                     refdata,
                                     ypred = NULL,
                                     obsdata = NULL,
                                     simdata = o$simdata,
                                     PRED_simdata = NULL,
                                     PRED_refdata = NULL,
                                     lb = -1,
                                     IDV_refcorr = FALSE,
                                     xpred = NULL,
                                     log = o$lnDV,
                                     ...) {
  rlang::check_dots_empty()
  if (!is.null(o$vpc.method)) {
    stop("refcorrectCFB() should be used before binning()")
  }
  if (!missing(obsdata)) {
    warning(
      "refcorrectCFB(): the `obsdata` argument is deprecated and unused; ",
      "it will be removed in a future version.",
      call. = FALSE
    )
  }

  CFB <- rlang::enquo(yref)
  PRED <- rlang::enquo(ypred)
  XPRED <- rlang::enquo(xpred)
  has_ypred <- !rlang::quo_is_null(PRED)
  has_xpred <- !rlang::quo_is_null(XPRED)
  nrep <- max(o$sim$repl)

  # The prediction data sets are read for the prediction of the change from
  # baseline unless it comes from ypred, and for the prediction of the
  # independent variable unless it comes from xpred.
  require_pred <- !has_ypred || (IDV_refcorr && !has_xpred)
  .rc_check_unused(
    "refcorrectCFB", has_xpred, IDV_refcorr, require_pred,
    PRED_simdata, PRED_refdata
  )

  .rc_check_input(
    "refcorrectCFB",
    o,
    simdata = simdata,
    refdata = refdata,
    PRED_simdata = PRED_simdata,
    PRED_refdata = PRED_refdata,
    require_pred = require_pred
  )

  if (IDV_refcorr) {
    IDV <- rlang::enquo(xref)
    if (has_ypred) {
      if (has_xpred) {
        merged_data <- .rcc_merge_idv_ypred(
          o, nrep, simdata, refdata, CFB, PRED, IDV, XPRED
        )
      } else {
        merged_data <- .rcc_merge_idv_ypred_sim(
          o, nrep, simdata, refdata, PRED_simdata, PRED_refdata, CFB, PRED, IDV
        )
      }
    } else {
      merged_data <- .rcc_merge_idv(
        o, nrep, simdata, refdata, PRED_simdata, PRED_refdata, CFB, IDV
      )
    }
  } else {
    if (has_ypred) {
      merged_data <- .rcc_merge_ypred(
        o, nrep, simdata, refdata, CFB, PRED
      )
    } else {
      merged_data <- .rcc_merge(
        o, nrep, simdata, refdata, PRED_simdata, PRED_refdata, CFB
      )
    }
  }

  .rc_warn_nonpositive(
    "refcorrectCFB", merged_data,
    c("sim_DV", "ref_DV", "sim_PRED", "ref_PRED"), lb
  )

  merged_data <- .rcc_correct(merged_data, lb)
  if (IDV_refcorr) merged_data <- .rc_idv_columns(merged_data)

  o <- .rc_scale_and_store(
    o, merged_data, IDV_refcorr,
    function(m) .rcc_rpvc(m, lb),
    idv.name = if (IDV_refcorr) rlang::as_label(IDV), fun = "refcorrectCFB"
  )

  update(o, cor = TRUE, cortype = "Reference", cor.log = log)
}

# ---- refcorrectCFB(): the pieces specific to it ------------------------------

# Merges simdata and refdata using ypred column directly from each
.rcc_merge_ypred <- function(o, nrep, simdata, refdata, CFB, PRED) {
  obsCFB <- rep(o$obs$y, nrep)

  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsCFB,
      sim_DV = o$sim$y,
      sim_PRED = !!PRED,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  sim2 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_PRED = !!PRED,
      ref_DV = !!CFB
    ) %>%
    dplyr::select(NREF, ref_PRED, ref_DV)

  .rc_merge("refcorrectCFB", sim1, sim2, names = "refdata")
}

# Merges simdata and refdata with IDV_refcorr using ypred and xpred columns
.rcc_merge_idv_ypred <- function(o, nrep, simdata, refdata, CFB, PRED, IDV, XPRED) {
  obsCFB <- rep(o$obs$y, nrep)
  obsIDV <- rep(o$obs$x, nrep)

  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsCFB,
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
      ref_IDV = !!IDV,
      ref_DV = !!CFB,
      ref_PRED = !!PRED,
      ref_IDV_PRED = !!XPRED
    ) %>%
    dplyr::select(NREF, ref_IDV, ref_DV, ref_PRED, ref_IDV_PRED)

  .rc_merge("refcorrectCFB", sim1, sim2, names = "refdata") %>%
    .rc_ridv_ipred()
}

# Merges simdata and refdata with IDV_refcorr using ypred and PRED data sets for IDV
.rcc_merge_idv_ypred_sim <- function(o, nrep, simdata, refdata, PRED_simdata,
                                     PRED_refdata, CFB, PRED, IDV) {
  obsCFB <- rep(o$obs$y, nrep)
  obsIDV <- rep(o$obs$x, nrep)

  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsCFB,
      sim_DV = o$sim$y,
      obs_IDV = obsIDV,
      sim_IDV = !!IDV,
      sim_PRED = !!PRED,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  sim2 <- PRED_simdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      IDV_PRED = !!IDV
    ) %>%
    dplyr::select(NREF, IDV_PRED)

  sim3 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_IDV = !!IDV,
      ref_DV = !!CFB,
      ref_PRED = !!PRED
    ) %>%
    dplyr::select(NREF, ref_IDV, ref_DV, ref_PRED)

  sim4 <- PRED_refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_IDV_PRED = !!IDV
    ) %>%
    dplyr::select(NREF, ref_IDV_PRED)

  .rc_merge(
    "refcorrectCFB", sim1, sim2, sim3, sim4,
    names = c("PRED_simdata", "refdata", "PRED_refdata")
  ) %>%
    .rc_ridv_ipred()
}

# Merges the observed and simulated data with the reference data and the
# predictions, without correcting the independent variable.
.rcc_merge <- function(o, nrep, simdata, refdata, PRED_simdata, PRED_refdata,
                       CFB) {
  # Read observed CFB
  obsCFB <- rep(o$obs$y, nrep)

  # Read simulated CFB:
  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsCFB,
      sim_DV = o$sim$y,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  # Read PRED of CFB:
  sim2 <- PRED_simdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      sim_PRED = !!CFB
    ) %>%
    dplyr::select(NREF, sim_PRED)

  # Read simulated CFBref:
  sim3 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_DV = !!CFB
    ) %>%
    dplyr::select(NREF, ref_DV)

  # Read PRED of ref_CFB:
  sim4 <- PRED_refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_PRED = !!CFB
    ) %>%
    dplyr::select(NREF, ref_PRED)

  .rc_merge(
    "refcorrectCFB", sim1, sim2, sim3, sim4,
    names = c("PRED_simdata", "refdata", "PRED_refdata")
  )
}

# The same with the correction of the independent variable (IDV_refcorr).
.rcc_merge_idv <- function(o, nrep, simdata, refdata, PRED_simdata,
                           PRED_refdata, CFB, IDV) {
  # Read observed CFB
  obsCFB <- rep(o$obs$y, nrep)
  obsIDV <- rep(o$obs$x, nrep)

  # Read simulated CFB:
  sim1 <- simdata %>%
    dplyr::mutate(
      obs_DV = obsCFB,
      sim_DV = o$sim$y,
      obs_IDV = obsIDV,
      sim_IDV = !!IDV,
      NREF = REP * 1E8 + REF,
      .row = dplyr::row_number(),
      .repl = o$sim$repl
    )

  # Read PRED of CFB & IDV:
  sim2 <- PRED_simdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      sim_PRED = !!CFB,
      IDV_PRED = !!IDV
    ) %>%
    dplyr::select(NREF, sim_PRED, IDV_PRED)

  # Read simulated CFBref:
  sim3 <- refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_IDV = !!IDV,
      ref_DV = !!CFB
    ) %>%
    dplyr::select(NREF, ref_IDV, ref_DV)

  # Read PRED of ref_CFB and IDV:
  sim4 <- PRED_refdata %>%
    dplyr::mutate(
      NREF = REP * 1E8 + REF,
      ref_PRED = !!CFB,
      ref_IDV_PRED = !!IDV
    ) %>%
    dplyr::select(NREF, ref_PRED, ref_IDV_PRED)

  .rc_merge(
    "refcorrectCFB", sim1, sim2, sim3, sim4,
    names = c("PRED_simdata", "refdata", "PRED_refdata")
  ) %>%
    .rc_ridv_ipred()
}

# Prediction corrected CFB and OCFB (pc step of the correction).
.rcc_correct <- function(merged_data, lb) {
  merged_data %>%
    dplyr::mutate(
      lnDVref = log(ref_DV - lb),
      rpcDV = lb + (sim_DV - lb) * ((ref_PRED - lb) / (sim_PRED - lb)),
      lnrpcDV = log(rpcDV - lb),
      rpcDVobs = lb + (obs_DV - lb) * ((ref_PRED - lb) / (sim_PRED - lb)),
      lnrpcDVobs = log(rpcDVobs - lb)
    )
}

# Variability corrected CFB and OCFB (rpvc step of the correction).
.rcc_rpvc <- function(merged_data, lb) {
  merged_data %>%
    dplyr::mutate(
      SDr = ifelse(SDlnrpcDV == SDlnDVref, 1, (SDlnDVref / SDlnrpcDV))
    ) %>%
    dplyr::mutate(
      rpvcDV = lb +
        exp(log(ref_PRED - lb) + (lnrpcDV - log(ref_PRED - lb)) * SDr),
      rpvcDVobs = lb +
        exp(log(ref_PRED - lb) + (lnrpcDVobs - log(ref_PRED - lb)) * SDr)
    )
}

#' No ref correction for Visual Predictive Check (VPC) for the change from baseline.
#'
#' Optional function to use indicating no ref correction for the change from baseline.
#'
#' @title norefcorrectCFB
#' @param o tidyvpcobj
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @examples
#' require(magrittr)
#'
#' # Reference correct the change from baseline, then switch the correction off
#' vpc <- observed(rc_obs, x = TIME, yobs = CFB) %>%
#'   simulated(rc_sim, ysim = CFB) %>%
#'   refcorrectCFB(
#'     lb = -100, yref = CFB, xref = TIME, refdata = rc_ref,
#'     PRED_simdata = rc_sim_pred, PRED_refdata = rc_ref_pred
#'   ) %>%
#'   norefcorrectCFB() %>%
#'   binning(bin = TIME) %>%
#'   vpcstats()
#' @export
norefcorrectCFB <- function(o, ...) UseMethod("norefcorrectCFB")

#' @rdname norefcorrectCFB
#' @export
norefcorrectCFB.tidyvpcobj <- function(o, ...) {
  rlang::check_dots_empty()
  update(o, cor = FALSE)
}
