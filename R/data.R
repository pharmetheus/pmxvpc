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

#' Example observed data for an exposure-response rcVPC.
#'
#' A synthetic sequential PK/PD study of 80 subjects given 100, 200, 400 or
#' 800 mg once weekly for 6 or 16 weeks. The change from baseline is an Emax
#' function of an effect-compartment concentration, so the effect builds up over
#' several weeks. Used in the exposure-response example of the rcVPC vignette
#' and built by \code{data-raw/er-example-data.R}. The data are not from any
#' real study.
#'
#' @format A data.frame with 400 rows and 6 variables:
#' \describe{
#'   \item{REF}{Identifier of the observation within a study: the row number}
#'   \item{ID}{Subject identifier}
#'   \item{TIME}{Time after the first dose (h)}
#'   \item{DOSE}{Dose (mg)}
#'   \item{CTROUGH}{Steady-state trough concentration of the subject, from the
#'   individual PK parameters (mg/L)}
#'   \item{CFB}{Change from baseline of the response (per cent)}
#' }
"er_obs"

#' Example simulated data for an exposure-response rcVPC.
#'
#' 25 replicates of the study design of \code{\link{er_obs}}. As in a
#' sequential PK/PD analysis, the individual PK parameters are the same in every
#' replicate; the PD random effects and the residual errors are new.
#'
#' @format A data.frame with 10000 rows and 8 variables: \code{REP} (replicate
#'   number), the columns of \code{\link{er_obs}} with the simulated
#'   \code{CFB}, and \code{PRED_CFB}, the prediction of the change from
#'   baseline with the individual PK parameters and the typical PD parameters
#'   (per cent).
"er_sim"

#' Example reference data for an exposure-response rcVPC.
#'
#' The same 25 replicates and subjects as \code{\link{er_sim}}, with every
#' observation moved to the end of a 16-week treatment (the trough before the
#' 17th weekly dose) at the dose of the subject. Rows with the same \code{REP}
#' and \code{REF} in \code{er_sim} and \code{er_ref} describe the same
#' observation.
#'
#' @format A data.frame with 10000 rows and 8 variables, as
#'   \code{\link{er_sim}}; \code{TIME} is 2688 h throughout.
"er_ref"
