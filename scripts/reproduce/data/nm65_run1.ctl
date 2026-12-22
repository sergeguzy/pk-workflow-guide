$PROBLEM 1-compartment oral absorption, weight on CL (example 65)
$INPUT ID TIME AMT CMT EVID MDV DV WT SEX AGE
$DATA data.csv IGNORE=@
$SUBROUTINES ADVAN2 TRANS2
$PK
  TVCL = THETA(1) * (WT/70)**THETA(4)
  CL   = TVCL * EXP(ETA(1))
  V    = THETA(2) * EXP(ETA(2))
  KA   = THETA(3) * EXP(ETA(3))
  S2   = V
$ERROR
  IPRED = F
  Y = IPRED + IPRED*EPS(1) + EPS(2)
$THETA
  (0, 1)       ; CL
  (0, 10)      ; V
  (0, 1)       ; KA
  0.75 FIX     ; CL_WT
$OMEGA 0.1     ; IIV_CL
$OMEGA 0.1     ; IIV_V
$OMEGA 0.1     ; IIV_KA
$SIGMA 0.09    ; proportional
$SIGMA 0.01    ; additive
$ESTIMATION METHOD=1 INTER MAXEVAL=9999 PRINT=5
$COVARIANCE
$TABLE ID TIME DV IPRED CWRES NOPRINT ONEHEADER FILE=sdtab1
