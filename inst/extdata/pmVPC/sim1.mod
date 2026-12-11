$PROBLEM pmVPC example: ordinary simulation of the observed design
; ETAs are drawn at random for every subject in each of the 100 replicates.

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
REP = IREP

$THETA 8.66 FIX ; CL (L/h)
$THETA 100 FIX  ; V (L)

$OMEGA 0.25 ; IIV CL
$OMEGA 0.09 ; IIV V
$SIGMA 0.04 ; proportional error

$SIMULATION (20261211) ONLYSIMULATION SUBPROBLEMS=100

$TABLE REP ID TIME MDV DV NOAPPEND NOPRINT ONEHEADER FILE=simtab1
