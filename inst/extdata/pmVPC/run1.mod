$PROBLEM pmVPC example: individual ETAs at the final parameters (MAXEVAL=0)
; One-compartment model with intravenous bolus doses. The dosing intervals of
; the data were adapted to measured troughs. The data are synthetic.

$INPUT ID TIME AMT II ADDL EVID MDV DV CMT
$DATA pm_obs_nm.csv IGNORE=@

$SUBROUTINES ADVAN1 TRANS2

$PK
CL = THETA(1) * EXP(ETA(1))
V  = THETA(2) * EXP(ETA(2))
S1 = V

$ERROR
IPRED = F
Y = IPRED * (1 + EPS(1))

$THETA 8.66 FIX ; CL (L/h)
$THETA 100 FIX  ; V (L)

$OMEGA 0.25 ; IIV CL
$OMEGA 0.09 ; IIV V
$SIGMA 0.04 ; proportional error

$ESTIMATION METHOD=1 INTER MAXEVAL=0 POSTHOC

; The ETAs of each subject, the input of matchETAs().
$TABLE ID ETA1 ETA2 FIRSTONLY NOAPPEND NOPRINT ONEHEADER FILE=etatab1
; The population predictions, for the prediction-corrected VPC.
$TABLE ID TIME MDV PRED NOAPPEND NOPRINT ONEHEADER FILE=predtab1
