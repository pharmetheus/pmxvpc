$PROB PK-PD Reference Simulation Emax model, AMT=600, ADDL=15
;; 1. Based on: NA
;; 2. Description: Sim Base Mod NSUB=1
;; 3. Label: PK-PD model
;; 4. Structural model:
;;    PK: 1-compartment, +1-order abs PD: Turn-over mod
;; 5. Covariate model:
;;    WT on CL and V2, STUDY on EBWT
;; 6. Inter-individual variability:
;;    CL, V2, KA, EBWT, TVHKOUT, EMAX, EC50      
;; 7. Inter-occasion variability:
;;    NA
;; 8. Residual variability:
;;    Prop RUV
;; 9. Estimation:
;;    FOCE-I

$INPUT REF STUDY ID TIME TYPE DOSE AMT ADDL II MDV DV

$DATA refdata2.csv IGNORE=@

$SUBROUTINE ADVAN13 TOL=9
$MODEL      COMP=(1_DEPO,DEFDOSE) ; PK: Absorption compartment
            COMP=(2_CENTR)        ; PK: Central compartment
            COMP=(3_WT)           ; PD: Body weight compartment

$PK
IF(ICALL.EQ.4.AND.NEWIND.LE.1) WTE = 100 ; Placeholder
WT  = WTE                                ; PK weight covariate = simulated "true" weight

; PK model
TVCL  = THETA(1)*(WT/70)**0.75  ; Population typical CL/F
CL    = TVCL*EXP(ETA(1))        ; Individual CL/F
TVV2  = THETA(2)*(WT/70)        ; Population typical V/F
V2    = TVV2*EXP(ETA(2))        ; Individual V/F
TVKA  = THETA(3)                ; Population typical Ka
KA    = TVKA*EXP(ETA(3))        ; Individual Ka

K12   = KA
K20   = CL/V2

; PD model

IF(STUDY.LT.2) THEN
TVEBWT	= THETA(4)	        ; Population baseline body weight (kg) in study 1
ELSE
TVEBWT	= THETA(8)	        ; Population baseline body weight (kg) in study 2
ENDIF

EBWT	= TVEBWT*EXP(ETA(4))	; Individual baseline body weight (kg)

TVHKOUT	= THETA(5)*24		; Population body weight turnover half life (day)
HKOUT	= TVHKOUT*EXP(ETA(5))	; Individual body weight turnover half life (day)
KOUT	= LOG(2)/HKOUT

KIN	= KOUT*EBWT

A_0(3)	= EBWT

TVEMAX	= THETA(6)
EMAX	= TVEMAX*EXP(ETA(6))

TVEC50	= THETA(7)
EC50	= TVEC50*EXP(ETA(7))

$DES
; PK model
DADT(1)	= - K12*A(1)
DADT(2)	= K12*A(1) - K20*A(2)

CPx     = A(2)/V2   ; Plasma concentration

; PD model

DRUGE	= 1 + EMAX*CPx/(EC50 + CPx)
DADT(3) = KIN*DRUGE - KOUT*A(3)

$ERROR
CP    = A(2)/V2     ; Plasma concentration
WTE   = A(3)	    ; Body weight (kg)
CSS   = DOSE/(168*CL)
REP   = IREP
IF(TYPE.EQ.1) THEN
IPRED = CP
W     = SQRT(SIGMA(1,1)*(IPRED**2))
Y     = IPRED*(1+ERR(1))
ENDIF
IF(TYPE.EQ.2) THEN
IPRED = WTE
W     = SQRT(SIGMA(2,2)*(IPRED**2))
Y     = IPRED*(1+ERR(2))
ENDIF
IRES  = DV-IPRED
IWRES = IRES/W


IF(COMACT.EQ.1.AND.TYPE.EQ.2) PREDI = IPRED
IF(TIME.EQ.0.AND.TYPE.EQ.2)   BPREDI = PREDI
PCDV  =(PREDI-BPREDI)/BPREDI

IF(ICALL.EQ.4.AND.NEWIND.LE.1) BDV2 = 999
IF(ICALL.EQ.4.AND.TIME.EQ.0.AND.TYPE.EQ.2) BDV2 = Y
CDV  = DV
IF(ICALL.EQ.4.AND.TYPE.EQ.2) CDV = (Y-BDV2)/BDV2


$THETA  (0,0.02678) ; 1 CL
 (0,9.77766) ; 2 V2
 (0,0.171169) ; 3 KA
 (0,82.3258) ; 4 EBWT_s1
 (0,19.9662) ; 5 TVHKOUT
 (-1,-0.265572) ; 6 EMAX
 (0,56.2919) ; 7 EC50
 (0,108.96) ; 8 EBWT_s2
$OMEGA  0.12907  ;   1 IIV-CL
$OMEGA  0.170446  ;   2 IIV-V2
$OMEGA  0.31049  ;   3 IIV-KA
$OMEGA  0.0127252  ; 4 IIV-EBWT
$OMEGA  0.0768197  ; 5 IIV-TVHKOUT
$OMEGA  0  FIX  ; 6 IIV-EMAX
$OMEGA  0.186229  ; 7 IIV-EC50s
$SIGMA  0.0465229  ;    PERR_PK
$SIGMA  0.000260548  ;    PERR_PD

$SIM (9578) ONLYSIM NSUB=300

$TAB REP REF STUDY ID TIME TYPE DOSE AMT ADDL II MDV DV 
     PRED WTE CP CSS CDV 
     NOAPPEND NOPRINT NOHEADER FORMAT=,F18.8 FILE=vpctab3.csv

$PROB PK-PD model without ETAs

$INPUT REF STUDY ID TIME TYPE DOSE AMT ADDL II MDV DV

$DATA refdata2.csv IGNORE=@ REWIND

$THETA  (0,0.02678) ; 1 CL
 (0,9.77766) ; 2 V2
 (0,0.171169) ; 3 KA
 (0,82.3258) ; 4 EBWT_s1
 (0,19.9662) ; 5 TVHKOUT
 (-1,-0.265572) ; 6 EMAX
 (0,56.2919) ; 7 EC50
 (0,108.96) ; 8 EBWT_s2

$OMEGA 0   FIX      ;1 IIV-CL
$OMEGA 0   FIX      ;2 IIV-V2
$OMEGA 0   FIX      ;3 IIV-KA
$OMEGA 0   FIX      ;4 IIV-EBWT
$OMEGA 0   FIX      ;5 IIV-TVHKOUT
$OMEGA 0   FIX      ;6 IIV-EMAX
$OMEGA 0   FIX      ;7 IIV-EC50

$SIGMA 0   FIX      ;PERR_PK
$SIGMA 0   FIX      ;PERR_PD

$SIM (9578) ONLYSIM NSUB=300

$TAB REP REF STUDY ID TIME TYPE DOSE AMT ADDL II MDV DV 
     PRED WTE CP CSS CDV 
     NOAPPEND NOPRINT NOHEADER FORMAT=,F18.8 FILE=vpctab3a.csv