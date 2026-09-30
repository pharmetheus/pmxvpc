#' Perform binless Visual Predictive Check (VPC)
#'
#' Use this function in substitute of traditional binning methods to derive VPC. For continuous
#' VPC, this is obtained using additive quantile regression (\code{quantreg::rqss()}) and loess for pcVPC. While for categorical,
#' VPC, this is obtained using a generalized additive model(\code{gam(family = "binomial")}).
#'
#' @title binless
#' @param o tidyvpc object
#' @param optimize logical indicating whether smoothing parameters should be optimized using AIC.
#' @param optimization.interval numeric vector of length 2 specifying the min/max range of smoothing parameter for optimization. Only applicable if \code{optimize = TRUE}.
#' @param loess.ypc logical indicating loess precition corrected. Must first use \code{predcorrect()} if \code{loess.ypc = TRUE}. Only applicable to continuous VPC.
#' @param lambda numeric vector of length 3 specifying lambda values for each quantile. If stratified, specify a
#' \code{data.frame} with a column for each strata and row specifying lambda value for quantile.
#' See below examples. Only applicable to continuous VPC with \code{optimize = FALSE}.
#' @param span numeric between 0,1 specifying smoothing parameter for loess prediction corrected. Only applicable for continuous VPC with \code{loess.ypc = TRUE} and \code{optimize = FALSE}.
#' @param sp list of smoothing parameters applied to \code{mgcv::gam()}. Elements of list must be in the same order as unique values of DV. If one or more stratification variables present,
#' the order of sp should be specified as unique combination of strata + DV, in ascending order. See below examples. Only applicable for categorical VPC with \code{optimize = FALSE}.
#' @param ... other arguments
#' @return For continuous VPC, updates \code{tidyvpcobj} with additive quantile regression fits for observed and simulated data for quantiles specified in \code{qpred} argument.
#'   If \code{optimize = TRUE} argument is specified, the resulting \code{tidyvpcobj} will contain optimized lambda values according to AIC.  For prediction
#'   corrected VPC (pcVPC), specifying \code{loess.ypc = TRUE} will return optimized span value for LOESS smoothing. For categorical VPC,
#'   updates \code{tidyvpcobj} with fits obtained by \code{gam(family="binomial")} for observed and simulated data for each category of DV (in each stratum if \code{stratify} defined).
#'   If \code{optimize = TRUE} argument is specified, the resulting \code{tidyvpcobj} wil contain optimized \code{sp} values according to AIC.

#' @seealso \code{\link{observed}} \code{\link{simulated}} \code{\link{censoring}} \code{\link{predcorrect}} \code{\link{stratify}} \code{\link{binning}} \code{\link{vpcstats}}
#' @examples
#' \donttest{
#'
#' require(magrittr)
#' require(data.table)
#'
#' obs_data <- obs_data[MDV == 0]
#' sim_data <- sim_data[MDV == 0]
#'
#'
#' vpc <- observed(obs_data, y = DV, x = TIME) %>%
#'   simulated(sim_data, y = DV) %>%
#'   binless() %>%
#'   vpcstats()
#'
#' obs_data$PRED <- sim_data[REP == 1, PRED]
#' }
#'
#' # Binless example with LOESS prediction correction. Currently fails with
#' # "object 'obs' not found" (known bug B5), so it is not run.
#' \dontrun{
#' vpc <- observed(obs_data, y = DV, x = TIME) %>%
#'   simulated(sim_data, y = DV) %>%
#'   predcorrect(pred = PRED) %>%
#'   binless(optimize = TRUE, loess.ypc = TRUE) %>%
#'   vpcstats()
#' }
#'
#' \donttest{
#' # Binless example with user specified lambda values stratified on
#' # "GENDER" with 2 levels ("M", "F"), 10%, 50%, 90% quantiles.
#'
#' lambda_strat <- data.table(
#'   GENDER_M = c(3, 5, 2),
#'   GENDER_F = c(1, 3, 4)
#' )
#'
#' vpc <- observed(obs_data, y = DV, x = TIME) %>%
#'   simulated(sim_data, y = DV) %>%
#'   stratify(~GENDER) %>%
#'   binless(optimize = FALSE, lambda = lambda_strat) %>%
#'   vpcstats(qpred = c(0.1, 0.5, 0.9))
#'
#' # Binless example for categorical DV with optimized smoothing
#' vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat) %>%
#'   simulated(sim_cat_data, ysim = DV) %>%
#'   stratify(~Country_ID_code) %>%
#'   binless() %>%
#'   vpcstats(vpc.type = "cat", quantile.type = 6)
#'
#' # Binless example for categorical DV with user specified sp values
#' user_sp <- list(
#'   Country1_prob0 = 100,
#'   Country1_prob1 = 3,
#'   Country1_prob2 = 4,
#'   Country2_prob0 = 90,
#'   Country2_prob1 = 3,
#'   Country2_prob2 = 4,
#'   Country3_prob0 = 55,
#'   Country3_prob1 = 3,
#'   Country3_prob2 = 200
#' )
#'
#' vpc <- observed(obs_cat_data, x = agemonths, yobs = zlencat) %>%
#'   simulated(sim_cat_data, ysim = DV) %>%
#'   stratify(~Country_ID_code) %>%
#'   binless(optimize = FALSE, sp = user_sp) %>%
#'   vpcstats(vpc.type = "categorical", conf.level = 0.9, quantile.type = 6)
#' }
#'
#' @export
binless <- function(o, ...) UseMethod("binless")

#' @rdname binless
#' @export
binless.tidyvpcobj <- function(o,
                               optimize = TRUE,
                               optimization.interval = c(0, 7),
                               loess.ypc = FALSE,
                               lambda = NULL,
                               span = NULL,
                               sp = NULL,
                               ...) {
  if (class(o) != "tidyvpcobj") {
    stop(
      "No tidyvpcobj found, observed(...) %>% simulated(...) must be called prior to binless()"
    )
  }

  if (!optimize) {
    if (is.null(lambda) && is.null(sp)) {
      stop("Set optimize = TRUE if no lambda or sp arguments specified")
    }
    # if(!is.null(sp) && length(sp) != length(unique(o$obs$y))){
    #   stop("Argument `sp` must be a vector of length equal to the number of unique values of DV. \n
    #        Note, `sp` argument is only applicable for categorical vpc.")
    # }
  }

  if (!is.null(sp)) {
    if (optimize) {
      optimize <- FALSE
    }
    sp <- lapply(sp, function(x) x <- c(sp = x))
  }

  if (loess.ypc && is.null(o$cor)) {
    stop(
      "Use predcorrect() before binless() in order to use LOESS prediction corrected"
    )
  }

  if (!is.null(span) && !loess.ypc) {
    stop(
      "Set loess.ypc = TRUE and optimize = FALSE if setting span smoothing parameter for LOESS prediction corrected"
    )
  }

  # if binless categorical, check that sp length = number of unique categories of y

  method <- list(
    method = "binless",
    optimize = optimize,
    optimization.interval = optimization.interval,
    loess.ypc = loess.ypc,
    lambda = lambda,
    span = span,
    sp = sp
  )

  update(o, vpc.method = method)
}
