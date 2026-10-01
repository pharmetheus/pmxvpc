#' reference corrected Visual Predictive Check (rcVPC) for the change from baseline
#' @details This function creates a reference corrected Visual Predictive Check (rcVPC) for the change from baseline.
#' It works on the normal scale only: the correction uses the lower bound
#' \code{lb} and the \code{log} argument has no effect on the calculation
#' (it is only stored in the object as \code{cor.log}).
#'
#' \strong{The REP and REF columns.} Each simulated record is paired with the
#' record of the simulated reference data (\code{refdata}) that has the same
#' \code{REP} and \code{REF} values, so \code{simdata}, \code{refdata},
#' \code{PRED_simdata} and \code{PRED_refdata} must all contain these two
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
#' @param obsdata Deprecated and unused. A warning is given if it is supplied.
#' @param simdata simulated data, with the columns \code{REP} and \code{REF}
#'   (see Details); by default the simulated data stored in \code{o}
#' @param PRED_refdata change from baseline prediction for the simulated reference data
#' @param PRED_simdata  change from baseline prediction for the simulated data
#' @param log has no effect: \code{refcorrectCFB()} works on the normal scale
#'   only. The value (by default taken from \code{o}) is stored as \code{cor.log}.
#' @param IDV_refcorr flag if the Independent variable should be reference corrected as well
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @return Updates \code{tidyvpcobj} with required information to performing Reference correction which include \code{cor} logical indicating whether
#'   corrected VPC is to be performed.
#' @examples
#' # Needs rcVPC reference data; a runnable example comes with the bundled dataset (plan step 29)
#' \dontrun{
#' require(magrittr)
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#' PCFB_sdata <- PCFB_sim_data[MDV == 0]
#' ref_data <- ref_data[MDV == 0]
#' PCFB_rdata <- PCFB_ref_data[MDV == 0]
#'
#' rcVPC <- observed(odata, x = CP, yobs = CDV) %>%
#'   simulated(sdata, ysim = CDV) %>%
#'   refcorrectCFB(
#'     lb = -1,
#'     xref = CP,
#'     yref = CDV,
#'     PRED_simdata = PCFB_sdata,
#'     refdata = ref_data,
#'     PRED_refdata = PCFB_rdata
#'   ) %>%
#'   binning(bin = "centers", centers = c(-Inf, 0.01, 25, 50, 75, 100, 150, Inf)) %>%
#'   vpcstats(qpred = c(0.1, 0.5, 0.9))
#' }
#'
#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{binning}} \code{\link{vpcstats}}
#' @export
# Function to calculate rpvcDV and rpvcDVobs for Change from baseline (only on normal scale):
refcorrectCFB <- function(o, ...) UseMethod("refcorrectCFB")

#' @rdname refcorrectCFB
#' @export
#'
#' @importFrom dplyr across all_of filter group_by intersect mutate rename setdiff summarise sym
#' @importFrom tidyr drop_na
#'
refcorrectCFB.tidyvpcobj <- function(o,
                                     yref,
                                     xref,
                                     refdata,
                                     obsdata = NULL,
                                     simdata = o$simdata,
                                     PRED_simdata = NULL,
                                     PRED_refdata = NULL,
                                     lb = -1,
                                     IDV_refcorr = FALSE,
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
  nrep <- max(o$sim$repl)

  .rc_check_input(
    "refcorrectCFB",
    o,
    simdata = simdata,
    refdata = refdata,
    PRED_simdata = PRED_simdata,
    PRED_refdata = PRED_refdata,
    require_pred = TRUE
  )

  if (IDV_refcorr) {
    IDV <- rlang::enquo(xref)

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

    merged_data <- .rc_merge(
      "refcorrectCFB", sim1, sim2, sim3, sim4,
      names = c("PRED_simdata", "refdata", "PRED_refdata")
    ) %>%
      dplyr::mutate(
        RIDV_IPRED = ifelse(
          ref_IDV_PRED < 1E-6 | IDV_PRED < 1E-6,
          1,
          ref_IDV_PRED / IDV_PRED
        )
      ) %>%
      filter(obs_IDV != 0)

    .rc_warn_nonpositive(
      "refcorrectCFB", merged_data,
      c("sim_DV", "ref_DV", "sim_PRED", "ref_PRED"), lb
    )

    ## Calculate prediction corrected CFB and OCFB:
    merged_data <- merged_data %>%
      dplyr::mutate(
        lnDVref = log(ref_DV - lb),
        rpcDV = lb + (sim_DV - lb) * ((ref_PRED - lb) / (sim_PRED - lb)),
        lnrpcDV = log(rpcDV - lb),
        rpcDVobs = lb + (obs_DV - lb) * ((ref_PRED - lb) / (sim_PRED - lb)),
        lnrpcDVobs = log(rpcDVobs - lb),
        lnIDVref = log_protected(ref_IDV),
        rpcIDV = sim_IDV * RIDV_IPRED,
        lnrpcIDV = log_protected(rpcIDV),
        rpcIDVobs = obs_IDV * RIDV_IPRED,
        lnrpcIDVobs = log_protected(rpcIDVobs)
      )
    ## Calculate SD of CFB, CFBref:

    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, "lnrpcDV", by = "REF"),
      by = "REF"
    ) %>%
      rename("SDlnrpcDV" = "SD")
    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, "lnDVref", by = "REF"),
      by = "REF"
    ) %>%
      rename("SDlnDVref" = "SD")
    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, "lnrpcIDV", by = "REF"),
      by = "REF"
    ) %>%
      rename("SDlnrpcIDV" = "SD")
    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, "lnIDVref", by = "REF"),
      by = "REF"
    ) %>%
      rename("SDlnIDVref" = "SD")

    ## Calculate rpvc for DV, ODV, CFB, OCFB:
    # The centre of the IDV correction is the logarithm of the reference IDV
    # prediction, protected against a prediction of 0 as lnIDVref is.
    merged_data <- merged_data %>%
      dplyr::mutate(
        SDr = ifelse(SDlnrpcDV == SDlnDVref, 1, (SDlnDVref / SDlnrpcDV)),
        lnIDV_centre = log_protected(ref_IDV_PRED)
      ) %>%
      dplyr::mutate(
        rpvcDV = lb +
          exp(log(ref_PRED - lb) + (lnrpcDV - log(ref_PRED - lb)) * SDr),
        rpvcDVobs = lb +
          exp(log(ref_PRED - lb) + (lnrpcDVobs - log(ref_PRED - lb)) * SDr),
        rpvcIDV = exp(
          lnIDV_centre +
            (lnrpcIDV - lnIDV_centre) * (SDlnIDVref / SDlnrpcIDV)
        ),
        rpvcIDVobs = exp(
          lnIDV_centre +
            (lnrpcIDVobs - lnIDV_centre) * (SDlnIDVref / SDlnrpcIDV)
        )
      )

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

    merged_data <- .rc_merge(
      "refcorrectCFB", sim1, sim2, sim3, sim4,
      names = c("PRED_simdata", "refdata", "PRED_refdata")
    )

    .rc_warn_nonpositive(
      "refcorrectCFB", merged_data,
      c("sim_DV", "ref_DV", "sim_PRED", "ref_PRED"), lb
    )

    ## Calculate prediction corrected CFB and OCFB:
    merged_data <- merged_data %>%
      dplyr::mutate(
        lnDVref = log(ref_DV - lb),
        rpcDV = lb + (sim_DV - lb) * ((ref_PRED - lb) / (sim_PRED - lb)),
        lnrpcDV = log(rpcDV - lb),
        rpcDVobs = lb + (obs_DV - lb) * ((ref_PRED - lb) / (sim_PRED - lb)),
        lnrpcDVobs = log(rpcDVobs - lb)
      )

    ## Calculate SD of CFB, CFBref:

    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, "lnrpcDV", by = "REF"),
      by = "REF"
    ) %>%
      rename("SDlnrpcDV" = "SD")
    merged_data <- dplyr::left_join(
      merged_data,
      sdX(merged_data, "lnDVref", by = "REF"),
      by = "REF"
    ) %>%
      rename("SDlnDVref" = "SD")

    ## Calculate rpvc for DV, ODV, CFB, OCFB:
    merged_data <- merged_data %>%
      dplyr::mutate(
        SDr = ifelse(SDlnrpcDV == SDlnDVref, 1, (SDlnDVref / SDlnrpcDV))
      ) %>%
      dplyr::mutate(
        rpvcDV = lb +
          exp(log(ref_PRED - lb) + (lnrpcDV - log(ref_PRED - lb)) * SDr),
        rpvcDVobs = lb +
          exp(log(ref_PRED - lb) + (lnrpcDVobs - log(ref_PRED - lb)) * SDr)
      )

    # x of the observed and the simulated data is left as it is: each
    # simulated row keeps the observed x of its row.
    o$obs$ypc <- merged_data$rpvcDVobs[merged_data$.repl == 1]
    o$sim$ypc <- merged_data$rpvcDV
  }

  update(o, cor = TRUE, cortype = "Reference", cor.log = log)
}

#' No ref correction for Visual Predictive Check (VPC) for the change from baseline.
#'
#' Optional function to use indicating no ref correction for the change from baseline.
#'
#' @title norefcorrectCFB
#' @param o tidyvpcobj
#' @param ... Not used; must be empty. An unknown or misspelt named argument is an error.
#' @export
norefcorrectCFB <- function(o, ...) UseMethod("norefcorrectCFB")

#' @rdname norefcorrectCFB
#' @export
norefcorrectCFB.tidyvpcobj <- function(o, ...) {
  rlang::check_dots_empty()
  update(o, cor = FALSE)
}
