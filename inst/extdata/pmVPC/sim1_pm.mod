$PROBLEM pmVPC example: simulation with the matched ETAs
; The data set holds the observed design once per replicate, with the ETAs
; that matchETAs() handed to each subject in that replicate (ET1, ET2). The
; individual parameters read those ETAs instead of drawing new ones, so the
; data set is simulated once. ID is unique over the replicates; OID is the ID
; of the observed subject.

$INPUT ID TIME AMT II ADDL EVID MDV DV CMT ET1 ET2 REP OID
$DATA pm_sim_nm.csv IGNORE=@

$SUBROUTINES ADVAN1 TRANS2

$PK
CL = THETA(1) * EXP(ET1 + ETA(1))
V  = THETA(2) * EXP(ET2)
S1 = V

$ERROR
IPRED = F
Y = IPRED * (1 + EPS(1))

$THETA 8.66 FIX ; CL (L/h)
$THETA 100 FIX  ; V (L)

; No ETA is drawn: the ETAs come from the data set. NONMEM needs one $OMEGA.
$OMEGA 0 FIX
$SIGMA 0.04 ; proportional error

$SIMULATION (20261212) ONLYSIMULATION SUBPROBLEMS=1

$TABLE REP OID TIME MDV DV NOAPPEND NOPRINT ONEHEADER FILE=simtab1_pm
