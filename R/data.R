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

#' Example observed data with dosing intervals adapted to measured troughs.
#'
#' A synthetic study for the propensity-score-matched VPC (pmVPC), after Case 1
#' of Hughes, Bergstrand and Keizer (2026). 80 subjects get intravenous bolus
#' doses of 4000 units of a drug with one-compartment kinetics, every 12 hours
#' at the start. Troughs are measured at 23.5 hours and then every 48 hours.
#' After each of the first five troughs, the dosing interval (4, 6, 8, 12, 24
#' or 48 hours) is adapted so that the trough comes closer to a target of 12.5
#' units/L. Built by \code{data-raw/pm-example-data.R}, with the NONMEM control
#' streams in \code{inst/extdata/pmVPC}. The data are not from any real study.
#'
#' @format A data.frame with 480 rows and 5 variables:
#' \describe{
#'   \item{ID}{Subject identifier}
#'   \item{TIME}{Time after the first dose (h)}
#'   \item{TAU}{Dosing interval before the trough (h)}
#'   \item{DV}{Measured trough concentration (units/L)}
#'   \item{PRED}{Population prediction of the concentration (units/L)}
#' }
"pm_obs"

#' Example estimated ETAs for the pmVPC.
#'
#' The individual estimates of the random effects of clearance (\code{ETA1})
#' and volume (\code{ETA2}) for the subjects of \code{\link{pm_obs}}, from a
#' NONMEM estimation step with \code{MAXEVAL=0} at the parameters the data were
#' simulated from. The variances of the two random effects are 0.25 and 0.09,
#' without covariance. The input of \code{\link{matchETAs}}.
#'
#' @format A data.frame with 80 rows and 3 variables: \code{ID}, \code{ETA1}
#'   and \code{ETA2}.
"pm_etas"

#' Example simulated data for the pmVPC.
#'
#' 100 replicates of the design of \code{\link{pm_obs}}, with the dosing
#' intervals of the observed subjects, simulated in NONMEM with random effects
#' drawn at random for every subject (\code{pm_sim}), or with the random effects
#' that \code{\link{matchETAs}} handed to each subject (\code{pm_sim_matched}).
#'
#' @format A data.frame with 48000 rows and 5 variables:
#' \describe{
#'   \item{REP}{Replicate number}
#'   \item{ID}{Subject identifier, as in \code{\link{pm_obs}}}
#'   \item{TIME}{Time after the first dose (h)}
#'   \item{DV}{Simulated trough concentration (units/L)}
#'   \item{PRED}{Population prediction of the concentration (units/L)}
#' }
"pm_sim"

#' @rdname pm_sim
"pm_sim_matched"

#' Example observed data for a dropout VPC.
#'
#' A synthetic sequential PK/PD study with dropout: 80 subjects given 100,
#' 200, 400 or 800 mg once weekly for 6 or 16 weeks, as in
#' \code{\link{er_obs}}. After every visit but the last, a subject leaves the
#' study with a probability that rises when the response at that visit is
#' poor (a change from baseline close to zero). The planned records after
#' dropout are kept, with \code{MISS = 1} and a missing \code{CFB}. Used in
#' the examples of \code{\link{dropout}} and built by
#' \code{data-raw/dropout-example-data.R}. The data are not from any real
#' study.
#'
#' @format A data.frame with 400 rows and 8 variables:
#' \describe{
#'   \item{REF}{Identifier of the observation within a study: the row number}
#'   \item{ID}{Subject identifier}
#'   \item{TIME}{Time after the first dose (h)}
#'   \item{DOSE}{Dose (mg)}
#'   \item{CTROUGH}{Steady-state trough concentration of the subject, from the
#'   individual PK parameters (mg/L)}
#'   \item{CFB}{Change from baseline of the response (per cent); missing after
#'   dropout}
#'   \item{PRED_CFB}{Prediction of the change from baseline with the
#'   individual PK parameters and the typical PD parameters (per cent)}
#'   \item{MISS}{1 for a planned record after the dropout of the subject, 0
#'   otherwise}
#' }
"dropout_obs"

#' Example simulated data for a dropout VPC.
#'
#' 50 replicates of the study design of \code{\link{dropout_obs}}, with all
#' planned records. The individual PK parameters are the same in every
#' replicate; the PD random effects, the residual errors and the dropout are
#' new. The dropout of a replicate follows the rule of
#' \code{\link{dropout_obs}}, applied to the simulated values. A record after
#' the simulated dropout has \code{MISS = 1} and keeps its simulated
#' \code{CFB}.
#'
#' @format A data.frame with 20000 rows and 9 variables: \code{REP}
#'   (replicate number) and the columns of \code{\link{dropout_obs}}, with the
#'   simulated \code{CFB} and \code{MISS}.
"dropout_sim"

#' Example reference data for a reference-corrected dropout VPC.
#'
#' The same 50 replicates and subjects as \code{\link{dropout_sim}}, with
#' every observation moved to the end of a 16-week treatment (the trough
#' before the 17th weekly dose) at the dose of the subject. Rows with the same
#' \code{REP} and \code{REF} in \code{dropout_sim} and \code{dropout_ref}
#' describe the same observation. The reference data have no dropout flag:
#' the flags of a dropout VPC come from the simulation of the study design.
#'
#' @format A data.frame with 20000 rows and 8 variables, as
#'   \code{\link{dropout_sim}} without \code{MISS}; \code{TIME} is 2688 h
#'   throughout.
"dropout_ref"

#' Example simulated data with unpaired rows for a dropout VPC.
#'
#' 50 replicates of the subjects of \code{\link{dropout_obs}}, with rows of
#' their own, for \code{simulated(paired = FALSE)}. Every record is simulated
#' at a time up to 24 hours before or after the planned time, and the records
#' after the simulated dropout of a subject are absent, so the replicates have
#' different numbers of rows. The dropout follows the rule of
#' \code{\link{dropout_obs}}. The replicates are not those of
#' \code{\link{dropout_sim}}.
#'
#' @format A data.frame with 15775 rows and 8 variables:
#' \describe{
#'   \item{REP}{Replicate number, 1 to 50.}
#'   \item{ID}{Subject identifier, as in \code{dropout_obs}.}
#'   \item{TIME}{Planned time of the record (h), as in \code{dropout_obs}.}
#'   \item{TSIM}{Time of the simulated record (h).}
#'   \item{DOSE}{Dose (mg).}
#'   \item{CTROUGH}{Steady-state trough concentration of the subject.}
#'   \item{CFB}{Simulated change from baseline (per cent).}
#'   \item{PRED_CFB}{Population prediction of the change from baseline at
#'   \code{TSIM}.}
#' }
"dropout_sim_unpaired"
