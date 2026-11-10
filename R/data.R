#' Example observed data from vpc package.
#'
#' An observed dataset from a hypothetical PK model. Altered to include NTIME, GROUP, GENDER.
#'
#' @format A data.table with 600 rows and 7 variables:
#' \describe{
#'   \item{ID}{Subect identifier}
#'   \item{TIME}{Time}
#'   \item{DV}{Concentration of drug}
#'   \item{AMT}{Amount of dosage initially administered at DV = 0, TIME = 0}
#'   \item{DOSE}{Dosage amount}
#'   \item{MDV}{Dummy indiciating missing dependent variable value}
#'   \item{NTIME}{Nominal Time}
#'   \item{GENDER}{Character variable indicating subject's gender ("M", "F")}
#'   \item{STUDY}{Character variable indicating study type ("Study A", "Study B")}
#' }
#' @source \code{\link[vpc]{simple_data}}
"obs_data"

#' Example simulated data from vpc package.
#'
#' A simulated dataset from a hypothetical PK model with 100 replicates.
#'
#' @format A data.table with 60000 rows and 10 variables:
#' \describe{
#'   \item{ID}{Subect identifier}
#'   \item{REP}{Replicate num for simulation}
#'   \item{TIME}{Time}
#'   \item{DV}{Concentration of drug}
#'   \item{IPRED}{Individual prediction variable}
#'   \item{PRED}{Population prediction variable}
#'   \item{AMT}{Amount of dosage initially administered at DV = 0, TIME = 0}
#'   \item{DOSE}{Dosage amount}
#'   \item{MDV}{Dummy indiciating missing dependent variable value}
#'   \item{NTIME}{Nominal Time}
#' }
#' @source \code{\link[vpc]{simple_data}}
"sim_data"

#' Example observed data from with categorical DV.
#'
#' An observed dataset with 3 levels of categorical DV.
#'
#' @format A data frame with 4014 rows and 4 variables:
#' \describe{
#'   \item{PID_code}{Subect identifier}
#'   \item{agemonths}{Time}
#'   \item{zlencat}{Categorical DV with the 3 levels}
#'   \item{Country_ID_code}{Country code for stratification}
#' }
#' @source Certara University
"obs_cat_data"

#' Example simulated data with categorical DV.
#'
#' A simulated dataset with the 3 levels of categorical DV across 100 replicates.
#'
#' @format A data frame with 401400 rows and 4 variables:
#' \describe{
#'   \item{PID_code}{Subect identifier}
#'   \item{IVAR}{Time}
#'   \item{DV}{Categorical DV with 3 levels}
#'   \item{Replicate}{Replicate num for simulation}
#' }
#' @source Certara University
"sim_cat_data"

#' Example observed data for reference-corrected VPCs.
#'
#' A synthetic study of 36 subjects given 100, 200 or 400 mg and sampled at
#' seven times. Simulated from a one-compartment model with first-order
#' absorption (concentration) and an Emax model (change from baseline). Used
#' in the examples of \code{\link{refcorrect}} and \code{\link{refcorrectCFB}}
#' and built by \code{data-raw/rc-example-data.R}. The data are not from any
#' real study.
#'
#' @format A data.frame with 252 rows and 6 variables:
#' \describe{
#'   \item{REF}{Identifier of the observation within a study: the row number}
#'   \item{ID}{Subject identifier}
#'   \item{TIME}{Time after the dose (h)}
#'   \item{DOSE}{Dose (mg)}
#'   \item{DV}{Concentration (mg/L)}
#'   \item{CFB}{Change from baseline of the response (per cent)}
#' }
"rc_obs"

#' Example simulated data for reference-corrected VPCs.
#'
#' 25 replicates of the study design of \code{\link{rc_obs}}, simulated with
#' the model that the design is simulated from.
#'
#' @format A data.frame with 6300 rows and 9 variables:
#' \describe{
#'   \item{REP}{Replicate number}
#'   \item{REF}{Identifier of the observation within a replicate, as in
#'   \code{\link{rc_obs}}}
#'   \item{ID}{Subject identifier}
#'   \item{TIME}{Time after the dose (h)}
#'   \item{DOSE}{Dose (mg)}
#'   \item{DV}{Simulated concentration (mg/L)}
#'   \item{PRED}{Population prediction of the concentration (mg/L)}
#'   \item{CFB}{Simulated change from baseline of the response (per cent)}
#'   \item{PRED_CFB}{Population prediction of the change from baseline (per cent)}
#' }
"rc_sim"

#' Example simulated reference data for reference-corrected VPCs.
#'
#' The same 25 replicates and subjects as \code{\link{rc_sim}}, with every
#' subject given the reference dose of 200 mg. Rows with the same \code{REP} and
#' \code{REF} in \code{rc_sim} and \code{rc_ref} describe the same observation.
#'
#' @format A data.frame with 6300 rows and 9 variables, as
#'   \code{\link{rc_sim}}; \code{DOSE} is 200 throughout.
"rc_ref"

#' Example population predictions of the change from baseline.
#'
#' The population prediction of the change from baseline for each record of
#' \code{\link{rc_sim}} (\code{rc_sim_pred}) and of \code{\link{rc_ref}}
#' (\code{rc_ref_pred}), the \code{PRED_simdata} and \code{PRED_refdata} of
#' \code{\link{refcorrectCFB}}.
#'
#' @format A data.frame with 6300 rows and 6 variables:
#' \describe{
#'   \item{REP}{Replicate number}
#'   \item{REF}{Identifier of the observation within a replicate}
#'   \item{ID}{Subject identifier}
#'   \item{TIME}{Time after the dose (h)}
#'   \item{DV}{Population prediction of the concentration (mg/L); the
#'   prediction of the independent variable when the concentration is
#'   \code{xref} and \code{IDV_refcorr = TRUE}}
#'   \item{CFB}{Population prediction of the change from baseline (per cent)}
#' }
#' @rdname rc_pred
"rc_sim_pred"

#' @rdname rc_pred
"rc_ref_pred"
