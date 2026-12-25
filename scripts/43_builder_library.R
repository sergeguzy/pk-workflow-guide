###############################################################################################
#  QC STEP 43 - Model builder: the built-in models of the library
#
#  Does:      The PK, PD and continuous-time Markov models delivered with the app.
#  Input:     -
#  Output:    The library models
#  Check:     The structure and starting values of the models you use
#
#  Source:    06_shiny_app/model_graph.R (copied word for word; do not edit here)
#
#  Functions: mg_tpl_pk, mg_pm, mg_idr, mg_add_pdyn, mg_split_fo_zo, mg_tpl_pdyn,
#             mg_tpl_mkv, mg_tpl_mkv_expo, mg_mkv_pos
###############################################################################################

#>>> QC piece G18: lines 4722-5014 of model_graph.R

# ---- built-in models (the library starts with them) ------------------------------------------------
# route "iv", "oral" or "ivoral" (IV and oral doses in the same study: IV into A1 (bolus or infusion = inf),
# oral into Aa with the absolute bioavailability F = ilogit(logitF), lag = lag time of the oral dose)
# po_inf (ivoral only): the oral dose is a zero-order input into the depot (oral infusion), duration from the data
mg_tpl_pk <- function(ncmt = 1, route = "iv", elim = "cl", inf = FALSE, lag = FALSE, po_inf = FALSE) {
  m <- mg_empty(); po <- route %in% c("oral", "ivoral")
  if (po) { m <- mg_add_cmt(m, "Aa", "amount") }
  m <- mg_add_cmt(m, "A1"); if (ncmt >= 2) for (j in 2:ncmt) m <- mg_add_cmt(m, paste0("A", j))
  if (po) m <- mg_add_flow(m, "Aa", "A1", "k")
  if (ncmt >= 2) for (j in 2:ncmt) m <- mg_add_flow(m, "A1", paste0("A", j), "dist")
  if (elim %in% c("cl", "both")) m <- mg_add_flow(m, "A1", "elim", "cl"); if (elim %in% c("mm", "both")) m <- mg_add_flow(m, "A1", "elim", "mm")
  if (route == "ivoral") { m <- mg_add_def(m, "Fbio", "ilogit(logitF)")
    m <- mg_add_dose(m, "Aa", lag = if (lag) "Tlag" else "", bio = "Fbio", inf = isTRUE(po_inf)); m <- mg_add_dose(m, "A1", inf = inf)
    m <- mg_set_par(m, "logitF", value = 0) }
  else m <- mg_add_dose(m, if (po) "Aa" else "A1", inf = inf, lag = if (lag) "Tlag" else "")
  m <- mg_add_obs(m, "CObs", "C", "comb"); m
}
# second = "" (one metabolite), "series" (A1 -> M1 -> M2) or "parallel" (A1 -> M1 and A1 -> M2);
# met_dose = the metabolite(s) are also dosed (IV) -> identifiable
mg_pm <- function(met_dose = FALSE, second = "", first_pass = FALSE) {
  two <- nzchar(second); s1 <- if (two) "1" else ""
  m <- mg_tpl_pk(1, "oral"); m$flows$par[m$flows$from == "A1" & m$flows$to == "elim"] <- "Clo"
  m <- mg_add_cmt(m, "M1"); m <- mg_add_flow(m, "A1", "M1", "cl", par = paste0("Clf", s1)); m <- mg_add_flow(m, "M1", "elim", "cl", par = paste0("Clm", s1))
  if (first_pass) m <- mg_add_flow(m, "Aa", "M1", "k", par = "kfp")
  if (two) { m <- mg_add_cmt(m, "M2"); m <- mg_add_flow(m, if (second == "series") "M1" else "A1", "M2", "cl", par = "Clf2")
    m <- mg_add_flow(m, "M2", "elim", "cl", par = "Clm2") }
  if (met_dose) { m <- mg_add_dose(m, "M1"); if (two) m <- mg_add_dose(m, "M2") }
  m$obs$name <- "CpObs"; m <- mg_add_obs(m, paste0("Cm", s1, "Obs"), "CM1", "comb"); if (two) m <- mg_add_obs(m, "Cm2Obs", "CM2", "comb")
  for (n in c("V", "VM1", "VM2")) m <- mg_set_par(m, n, value = c(V = 50, VM1 = 20, VM2 = 30)[[n]]); m
}
mg_idr <- function(type = 1) {
  m <- mg_tpl_pk(1, "iv"); m <- mg_add_cmt(m, "R", "amount", init = "kin / kout")
  prod <- switch(type, "kin * (1 - Imax * C / (IC50 + C))", "kin", "kin * (1 + Emax * C / (EC50 + C))", "kin")
  m <- mg_add_flow(m, "", "R", "expr", expr = prod)
  if (type %in% c(1, 3)) m <- mg_add_flow(m, "R", "elim", "k", par = "kout") else
    m <- mg_add_flow(m, "R", "elim", "expr", expr = if (type == 2) "kout * (1 - Imax * C / (IC50 + C)) * R" else "kout * (1 + Emax * C / (EC50 + C)) * R")
  m$obs$name <- "CpObs"; m <- mg_add_obs(m, "RObs", "R", "add")
  m <- mg_set_par(m, "kin", value = 10); m <- mg_set_par(m, "kout", value = 0.5); m
}
# ---- PD models with their own dynamics (growth, tolerance, feedback), built from amount compartments with an initial
# value + own-rate flows + expressions (so PML, diagram, sliders, fits need nothing special). drv = the driving
# concentration (or expression), sfx = name suffix. Returns the model, or a message when a name is already used.
MG_PD_DYN <- c(
  "Logistic growth (no drug): dE/dt = Kg x E x (1 - E/Ess), E(0) = Ebase" = "logis",
  "Logistic growth + kill: dE/dt = Kg x E x (1 - E/Ess) - Kdel x C/(C + ED50)  (keep Kdel small: E must stay > 0)" = "logis_kill",
  "Logistic growth + kill proportional to E: ... - Kdel x C/(C + ED50) x E" = "logis_killp",
  "Gompertz growth + kill: dE/dt = Kg x E x log(Ess/E) - Kdel x C/(C + ED50) x E" = "gomp_kill",
  "Exponential growth + kill: dE/dt = Kg x E - Kdel x C/(C + ED50) x E" = "exp_kill",
  "Feedback (moderator): dR/dt = Kin x (1 - Imax x C/(IC50 + C)) - Kout x R x Mod/R0, dMod/dt = Ktol x (R - Mod)" = "feedback",
  "Tolerance compartment: E = E0 + Emax x C/(EC50 + C) x (1 - Ct/(T50 + Ct)), dCt/dt = Kt x (C - Ct)" = "tolcmt",
  "Precursor pool: dP/dt = Kin - Kp x (1 + Emax x C/(EC50 + C)) x P, dR/dt = Kp x (...) x P - Kout x R" = "precursor",
  "Myelosuppression (Friberg): Prol -> 3 transits -> Circ, feedback (Circ0/Circ)^Gam, drug Slope x C" = "friberg")
mg_add_pdyn <- function(m, model = "logis_kill", drv = "C", sfx = "") {
  N <- function(x) paste0(x, sfx); C <- drv
  cm <- function(m, n, init) mg_add_cmt(m, N(n), kind = "amount", init = init)
  fl <- function(m, from, to, e) mg_add_flow(m, if (nzchar(from)) N(from) else "", if (to == "elim") "elim" else N(to), "expr", expr = e)
  sp <- function(m, n, v, eta = FALSE, lower = 0, upper = NA) mg_set_par(m, N(n), value = v, eta = eta, lower = lower, upper = upper, omega = 0.1)
  kill <- sprintf("%s * %s / (%s + %s)", N("Kdel"), C, N("ED50"), C)
  E <- N("E")
  new <- switch(model, logis = , logis_kill = , logis_killp = , gomp_kill = , exp_kill = c(E, paste0(E, "Obs")),
                feedback = c(N("R"), N("Mod"), N("Kin"), paste0(N("R"), "Obs")), tolcmt = c(N("Ct"), E, paste0(E, "Obs")),
                precursor = c(N("P"), N("R"), N("Kin"), paste0(N("R"), "Obs")),
                friberg = c(N(c("Prol", "Tr1", "Tr2", "Tr3", "Circ", "Ktr", "Edrug")), paste0(N("Circ"), "Obs")))
  taken <- c(m$cmts$name, m$cmts$conc[nzchar(m$cmts$conc)], m$obs$name, m$defs$name, if (nrow(m$cmts)) mg_params(m)$name)
  dup <- intersect(new, taken)
  if (length(dup)) return(sprintf("%s already used in the model: give a name suffix (e.g. 2 -> %s).", paste(dup, collapse = ", "), paste0(dup[1], "2")))
  if (model %in% c("logis", "logis_kill", "logis_killp", "gomp_kill", "exp_kill")) {
    m <- cm(m, "E", N("Ebase"))
    grow <- switch(model, gomp_kill = sprintf("%s * %s * log(%s / %s)", N("Kg"), E, N("Ess"), E), exp_kill = sprintf("%s * %s", N("Kg"), E),
                   sprintf("%s * %s * (1 - %s / %s)", N("Kg"), E, E, N("Ess")))
    m <- fl(m, "", "E", grow)
    if (model != "logis") m <- fl(m, "E", "elim", if (model == "logis_kill") kill else sprintf("%s * %s", kill, E))
    m <- mg_add_obs(m, paste0(E, "Obs"), E, err = "add", sd = 1)
    m <- sp(m, "Ebase", 10, eta = TRUE); m <- sp(m, "Kg", 0.05, eta = TRUE)
    if (model != "exp_kill") m <- sp(m, "Ess", 100)
    # constant-rate kill (logis_kill): E can be pushed below 0, where the logistic term diverges -> a small start value;
    # the proportional kill (killp, Gompertz, exponential) keeps E > 0
    if (model != "logis") { m <- sp(m, "Kdel", if (model == "logis_kill") 0.1 else 0.05); m <- sp(m, "ED50", 1, eta = TRUE) }
  } else if (model == "feedback") {
    R <- N("R"); M <- N("Mod")
    m <- mg_add_def(m, N("Kin"), sprintf("%s * %s", N("R0"), N("Kout")))                       # baseline at steady state (Mod = R0)
    m <- cm(m, "R", N("R0")); m <- cm(m, "Mod", N("R0"))
    m <- fl(m, "", "R", sprintf("%s * (1 - %s * %s / (%s + %s))", N("Kin"), N("Imax"), C, N("IC50"), C))
    m <- fl(m, "R", "elim", sprintf("%s * %s * %s / %s", N("Kout"), R, M, N("R0")))
    m <- fl(m, "", "Mod", sprintf("%s * (%s - %s)", N("Ktol"), R, M))
    m <- mg_add_obs(m, paste0(R, "Obs"), R, err = "add", sd = 1)
    m <- sp(m, "R0", 100, eta = TRUE); m <- sp(m, "Kout", 0.1, eta = TRUE); m <- sp(m, "Ktol", 0.02)
    m <- mg_add_def(m, N("Imax"), sprintf("ilogit(%s)", N("logitImax")))       # 0 < Imax < 1 for every subject, with or without eta
    m <- sp(m, "logitImax", 0, lower = -Inf); m <- sp(m, "IC50", 1, eta = TRUE)
  } else if (model == "tolcmt") {
    Ct <- N("Ct")
    m <- cm(m, "Ct", "0"); m <- fl(m, "", "Ct", sprintf("%s * (%s - %s)", N("Kt"), C, Ct))
    m <- mg_add_def(m, E, sprintf("%s + %s * %s / (%s + %s) * (1 - %s / (%s + %s))", N("E0"), N("Emax"), C, N("EC50"), C, Ct, N("T50"), Ct))
    m <- mg_add_obs(m, paste0(E, "Obs"), E, err = "add", sd = 1)
    m <- sp(m, "E0", 10, eta = TRUE); m <- sp(m, "Emax", 50); m <- sp(m, "EC50", 1, eta = TRUE); m <- sp(m, "Kt", 0.05); m <- sp(m, "T50", 1)
  } else if (model == "precursor") {
    P <- N("P"); R <- N("R")
    m <- mg_add_def(m, N("Kin"), sprintf("%s * %s", N("R0"), N("Kout")))                       # baseline at steady state
    m <- cm(m, "P", sprintf("%s / %s", N("Kin"), N("Kp"))); m <- cm(m, "R", N("R0"))
    m <- fl(m, "", "P", N("Kin"))
    m <- fl(m, "P", "R", sprintf("%s * (1 + %s * %s / (%s + %s)) * %s", N("Kp"), N("Emax"), C, N("EC50"), C, P))
    m <- fl(m, "R", "elim", sprintf("%s * %s", N("Kout"), R))
    m <- mg_add_obs(m, paste0(R, "Obs"), R, err = "add", sd = 1)
    m <- sp(m, "R0", 100, eta = TRUE); m <- sp(m, "Kout", 0.5, eta = TRUE); m <- sp(m, "Kp", 0.05); m <- sp(m, "Emax", 2); m <- sp(m, "EC50", 1, eta = TRUE)
  } else if (model == "friberg") {
    K <- N("Ktr"); ci <- N("Circ0")
    m <- mg_add_def(m, K, sprintf("4 / %s", N("MTT")))                                          # 4 = number of transit steps + 1 (Friberg)
    m <- mg_add_def(m, N("Edrug"), sprintf("%s * %s", N("Slope"), C))
    for (n in c("Prol", "Tr1", "Tr2", "Tr3", "Circ")) m <- cm(m, n, ci)
    m <- fl(m, "", "Prol", sprintf("%s * %s * (1 - %s) * (%s / %s)^%s", K, N("Prol"), N("Edrug"), ci, N("Circ"), N("Gam")))
    ch <- c("Prol", "Tr1", "Tr2", "Tr3", "Circ")
    for (i in 1:4) m <- fl(m, ch[i], ch[i + 1], sprintf("%s * %s", K, N(ch[i])))
    m <- fl(m, "Circ", "elim", sprintf("%s * %s", K, N("Circ")))
    m <- mg_add_obs(m, paste0(N("Circ"), "Obs"), N("Circ"), err = "add", sd = 0.5)
    m <- sp(m, "Circ0", 5, eta = TRUE); m <- sp(m, "MTT", 100, eta = TRUE); m <- sp(m, "Gam", 0.2); m <- sp(m, "Slope", 0.1, eta = TRUE)
  }
  m
}
# ONE extravascular dose (one route, one dose column) that behaves like a split: the fraction Fr (logit domain, 0 - 1) is
# absorbed first-order (depot Aa, Ka) and the rest 1 - Fr enters the central compartment at a constant rate during D1
# (zero-order input, like an infusion of estimated duration). Not 2 real routes: both inputs read the SAME dose column.
mg_split_fo_zo <- function(ncmt = 1) {
  m <- mg_empty(); m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "A1")
  if (ncmt >= 2) { m <- mg_add_cmt(m, "A2"); m <- mg_add_flow(m, "A1", "A2", "dist") }
  m <- mg_add_flow(m, "Aa", "A1", "k"); m <- mg_add_flow(m, "A1", "elim", "cl")
  m <- mg_add_def(m, "Fr", "ilogit(logitFr)")
  m <- mg_add_dose(m, "Aa", bio = "Fr"); m <- mg_add_dose(m, "A1", bio = "1 - Fr", dur = "D1", col = "Aa")
  m <- mg_add_obs(m, "CObs", "C", "comb"); m <- mg_set_par(m, "logitFr", value = 0); mg_set_par(m, "D1", value = 2) }

mg_tpl_pdyn <- function(model) { m <- mg_tpl_pk(1, "oral"); m$obs$name <- "CpObs"; mg_add_pdyn(m, model) }

MG_TEMPLATES <- list(
  "PK - 1 compartment, IV bolus"                         = function() mg_tpl_pk(1, "iv"),
  "PK - 1 compartment, IV infusion"                      = function() mg_tpl_pk(1, "iv", inf = TRUE),
  "PK - 1 compartment, oral"                             = function() mg_tpl_pk(1, "oral"),
  "PK - 1 compartment, oral with lag time"               = function() mg_tpl_pk(1, "oral", lag = TRUE),
  "PK - 1 compartment, zero-order absorption (estimated duration D1)" = function() { m <- mg_empty(); m <- mg_add_cmt(m, "A1")
      m <- mg_add_flow(m, "A1", "elim", "cl"); m <- mg_add_dose(m, "A1", dur = "D1"); m <- mg_add_obs(m, "CObs", "C", "comb")
      mg_set_par(m, "D1", value = 2, eta = TRUE) },
  "PK - 1 compartment, ONE oral dose split: fraction Fr first-order + rest zero-order (constant rate, duration D1)" = function() mg_split_fo_zo(1),
  "PK - 2 compartments, ONE oral dose split: fraction Fr first-order + rest zero-order (constant rate, duration D1)" = function() mg_split_fo_zo(2),
  "PK - 2 compartments, IV bolus"                        = function() mg_tpl_pk(2, "iv"),
  "PK - 2 compartments, oral"                            = function() mg_tpl_pk(2, "oral"),
  "PK - 2 compartments, oral with lag time"              = function() mg_tpl_pk(2, "oral", lag = TRUE),
  "PK - 2 compartments, IV infusion"                     = function() mg_tpl_pk(2, "iv", inf = TRUE),
  "PK - 3 compartments, IV bolus"                        = function() mg_tpl_pk(3, "iv"),
  "PK - 3 compartments, IV infusion"                     = function() mg_tpl_pk(3, "iv", inf = TRUE),
  "PK - 3 compartments, oral"                            = function() mg_tpl_pk(3, "oral"),
  "PK - 3 compartments, oral with lag time"              = function() mg_tpl_pk(3, "oral", lag = TRUE),
  "PK - 1 compartment, IV bolus + oral (bioavailability F)"                 = function() mg_tpl_pk(1, "ivoral"),
  "PK - 1 compartment, IV infusion + oral (bioavailability F)"              = function() mg_tpl_pk(1, "ivoral", inf = TRUE),
  "PK - 1 compartment, IV bolus + oral with lag time (bioavailability F)"   = function() mg_tpl_pk(1, "ivoral", lag = TRUE),
  "PK - 1 compartment, IV infusion + oral with lag time (bioavailability F)" = function() mg_tpl_pk(1, "ivoral", inf = TRUE, lag = TRUE),
  "PK - 2 compartments, IV bolus + oral (bioavailability F)"                = function() mg_tpl_pk(2, "ivoral"),
  "PK - 2 compartments, IV infusion + oral (bioavailability F)"             = function() mg_tpl_pk(2, "ivoral", inf = TRUE),
  "PK - 2 compartments, IV bolus + oral with lag time (bioavailability F)"  = function() mg_tpl_pk(2, "ivoral", lag = TRUE),
  "PK - 2 compartments, IV infusion + oral with lag time (bioavailability F)" = function() mg_tpl_pk(2, "ivoral", inf = TRUE, lag = TRUE),
  "PK - 3 compartments, IV bolus + oral (bioavailability F)"                = function() mg_tpl_pk(3, "ivoral"),
  "PK - 3 compartments, IV infusion + oral (bioavailability F)"             = function() mg_tpl_pk(3, "ivoral", inf = TRUE),
  "PK - 3 compartments, IV bolus + oral with lag time (bioavailability F)"  = function() mg_tpl_pk(3, "ivoral", lag = TRUE),
  "PK - 3 compartments, IV infusion + oral with lag time (bioavailability F)" = function() mg_tpl_pk(3, "ivoral", inf = TRUE, lag = TRUE),
  "PK - oral, transit statement (Ntr, Ktr estimated)"    = function() { m <- mg_abs_variant(mg_tpl_pk(1, "oral"), "transit"); mg_set_par(m, "Ntr", value = 2) },
  "PK - oral, 1 transit compartment + absorption"        = function() mg_abs_variant(mg_tpl_pk(1, "oral"), "tr1"),
  "PK - oral, 2 transit compartments + absorption"       = function() mg_abs_variant(mg_tpl_pk(1, "oral"), "tr2"),
  "PK - oral, 3 transit compartments + absorption"       = function() mg_abs_variant(mg_tpl_pk(1, "oral"), "tr3"),
  "PK - oral, Weibull absorption (Ntr, Ktr)"             = function() mg_abs_variant(mg_tpl_pk(1, "oral"), "weib1"),
  "PK - oral, double Weibull absorption (same dose, 2 sites)" = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "weib2"), "weib2", list()),
  "PK - oral, triple Weibull absorption (same dose, 3 sites)" = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "weib3"), "weib3", list()),
  # distributed delay of the absorption (Phoenix delayInfCpt): the dose arrives in the central compartment after a
  # delay drawn from a Gamma / inverse Gaussian distribution (mean MDT, shape Ntr + 1); 2 / 3 parallel pathways
  # split the SAME dose (fractions in the logit domain), as in the Phoenix double-absorption example
  "PK - oral, gamma delay absorption (MDT, Ntr)"              = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "gam1"), "gam1", list()),
  "PK - oral, double gamma delay absorption (same dose, 2 pathways)" = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "gam2"), "gam2", list()),
  "PK - oral, triple gamma delay absorption (same dose, 3 pathways)" = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "gam3"), "gam3", list()),
  "PK - oral, inverse Gaussian delay absorption (MDT, Ntr)"   = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "ig1"), "ig1", list()),
  "PK - oral, double inverse Gaussian delay absorption (same dose, 2 pathways)" = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "ig2"), "ig2", list()),
  "PK - oral, triple inverse Gaussian delay absorption (same dose, 3 pathways)" = function() mg_abs_init(mg_abs_variant(mg_tpl_pk(1, "oral"), "ig3"), "ig3", list()),
  "PK - 1 compartment, oral, Michaelis-Menten"           = function() mg_tpl_pk(1, "oral", "mm"),
  "PK - 2 compartments, oral, linear + Michaelis-Menten" = function() mg_tpl_pk(2, "oral", "both"),
  "PK - oral, 3 transit compartments"                    = function() { m <- mg_empty(); for (n in c("Aa", "At1", "At2")) m <- mg_add_cmt(m, n, "amount")
      m <- mg_add_cmt(m, "A1"); m <- mg_add_flow(m, "Aa", "At1", "k", par = "Ktr"); m <- mg_add_flow(m, "At1", "At2", "k", par = "Ktr")
      m <- mg_add_flow(m, "At2", "A1", "k", par = "Ktr"); m <- mg_add_flow(m, "A1", "elim", "cl"); m <- mg_add_dose(m, "Aa")
      m <- mg_add_obs(m, "CObs", "C", "comb"); mg_set_par(m, "Ktr", value = 2, eta = TRUE) },
  "PK - oral split over 2 absorption sites (fractions, lags)" = function() { m <- mg_empty(); m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "AaS2", "amount")
      m <- mg_add_cmt(m, "A1"); m <- mg_add_flow(m, "Aa", "A1", "k", par = "Ka1"); m <- mg_add_flow(m, "AaS2", "A1", "k", par = "Ka2")
      m <- mg_add_flow(m, "A1", "elim", "cl")
      m <- mg_add_def(m, "F1", "ilogit(logitF1)"); m <- mg_add_def(m, "F2", "1 - F1"); m <- mg_add_def(m, "Lag2", "Tlag1 + Tlag2")
      m <- mg_add_dose(m, "Aa", lag = "Tlag1", bio = "F1"); m <- mg_add_dose(m, "AaS2", lag = "Lag2", bio = "F2", col = "Aa")
      m <- mg_add_obs(m, "CObs", "C", "comb"); m <- mg_set_par(m, "Ka2", value = 0.2); mg_set_par(m, "Tlag2", value = 1) },
  "PK - oral Weibull release (dose clock, multiple doses)" = function() { m <- mg_empty(); m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "A1")
      m <- mg_add_def(m, "h", "(Wb / Wa) * (max(tad_Aa, 1e-6) / Wa)^(Wb - 1)")
      m <- mg_add_flow(m, "Aa", "A1", "expr", expr = "h * Aa"); m <- mg_add_flow(m, "A1", "elim", "cl")
      m <- mg_add_dose(m, "Aa", clock = TRUE); m <- mg_add_obs(m, "CObs", "C", "comb"); m <- mg_set_par(m, "Wb", value = 1.5); mg_set_par(m, "Wa", value = 2) },
  "PK + urine - IV infusion, renal clearance to urine"   = function() { m <- mg_empty(); m <- mg_add_cmt(m, "A1"); m <- mg_add_cmt(m, "Aurine", "amount")
      m <- mg_add_flow(m, "A1", "Aurine", "cl", par = "Clr"); m <- mg_add_flow(m, "A1", "elim", "cl", par = "Clnr")
      m <- mg_add_dose(m, "A1", inf = TRUE); m <- mg_add_obs(m, "CpObs", "C", "comb"); mg_add_obs(m, "UrObs", "Aurine", "comb") },
  "Parent + metabolite (oral; metabolite volume NOT identifiable)" = function() mg_pm(),
  "Parent + metabolite (metabolite also dosed: identifiable)"     = function() mg_pm(met_dose = TRUE),
  "Parent + metabolite with first-pass formation"                 = function() mg_pm(first_pass = TRUE),
  "Parent + 2 metabolites in parallel (not dosed)"                = function() mg_pm(second = "parallel"),
  "Parent + 2 metabolites in parallel (metabolites dosed: identifiable)" = function() mg_pm(met_dose = TRUE, second = "parallel"),
  "Parent + 2 metabolites in series (not dosed)"                  = function() mg_pm(second = "series"),
  "Parent + 2 metabolites in series (metabolites dosed: identifiable)"   = function() mg_pm(met_dose = TRUE, second = "series"))

# CONTINUOUS-TIME MARKOV models of the Library (a list of its own: they are not combined with the PD models). Codes in the data
# 0, 1, 2 ... in the order of the states; each subject starts in the state of the first record; Drop = dropout, absorbing (no way
# back). All the transitions are drawn: delete the impossible ones in the Flows tab. A drug or covariate effect: an expression
# with the SAME NAME as the rate replaces it (Expressions tab), e.g. kS0S1 = kS0S1_0 * (1 + Emax * C / (EC50 + C)).
mg_tpl_mkv <- function(n, drop = FALSE, pk = FALSE) { st <- c(paste0("S", seq_len(n) - 1L), if (drop) "Drop")
  m <- mg_new_markov(if (pk) mg_tpl_pk(1, "oral") else mg_empty(), "State", st, start = "obs", absorbing = if (drop) "Drop" else character(0))
  for (p in grep("Drop$", mg_params(m)$name, value = TRUE)) m <- mg_set_par(m, p, value = 0.02, eta = FALSE)      # dropout: slower than the other transitions
  m }
# MARKOV + EXPOSURE (Library, built on demand): n states (+ dropout), an exposure and its effect on the transitions you choose.
#   src   "none"; "conc" = the concentration drv of the PK model; "ce" = an effect compartment, dCe/dt = ke0 x (drv - Ce);
#         "auc" = the cumulative AUC, dAUCcum/dt = drv; "col" = a column of the dataset (dose, Cavg, AUC ...): no PK model
#   form  see MG_MKV_DRUG; trans = c("S0>S1", ...); shared = TRUE: one set of drug parameters for all the chosen transitions
#   x0    a typical exposure: the start of EC50 / IC50 (and of the slopes: + 50 % at x0)
# each chosen rate is replaced by an expression of the SAME NAME: kS0S1 = kS0S1_0 * (1 + Emax * C / (EC50 + C))
MG_MKV_SRC <- c("No exposure effect" = "none", "Concentration of a PK model" = "conc", "Effect compartment (delayed effect): dCe/dt = ke0 x (C - Ce)" = "ce",
                "Cumulative AUC of a PK model" = "auc", "A column of the dataset (dose, Cavg, AUC ...), no PK model" = "col")
mg_tpl_mkv_expo <- function(n = 2, drop = FALSE, src = "conc", pk = NULL, drv = "C", col = "EXPO", form = "emax", trans = "S0>S1", shared = TRUE, x0 = 1) {
  if (!src %in% MG_MKV_SRC) stop("unknown exposure ", src, call. = FALSE)
  if (!is.finite(x0) || x0 <= 0) stop("the typical exposure must be a number above 0", call. = FALSE)
  st <- c(paste0("S", seq_len(n) - 1L), if (drop) "Drop"); usepk <- src %in% c("conc", "ce", "auc")
  m <- if (usepk) (if (is.null(pk)) mg_tpl_pk(1, "oral") else pk) else mg_empty()
  if (usepk && !drv %in% c(m$cmts$conc[nzchar(m$cmts$conc)], m$defs$name)) stop("the PK model has no ", drv, call. = FALSE)
  m <- mg_new_markov(m, "State", st, start = "obs", absorbing = if (drop) "Drop" else character(0))
  for (p in grep("^k.*Drop$", mg_params(m)$name, value = TRUE)) m <- mg_set_par(m, p, value = 0.02, eta = FALSE)
  if (src == "none") return(m)
  if (!length(trans)) stop("choose at least one transition for the exposure effect", call. = FALSE)
  taken <- function() c(m$cmts$name, m$cmts$conc, m$obs$name, m$defs$name, m$covs$name, mg_params(m)$name)
  if (src == "ce") { if (any(c("Ce", "ke0") %in% taken())) stop("the PK model already has Ce or ke0", call. = FALSE)
    m <- mg_add_cmt(m, "Ce", kind = "amount"); m <- mg_add_flow(m, "", "Ce", "expr", expr = sprintf("ke0 * (%s - Ce)", drv)); m <- mg_set_par(m, "ke0", value = 0.3, lower = 0, eta = FALSE); X <- "Ce" }
  else if (src == "auc") { if ("AUCcum" %in% taken()) stop("the PK model already has AUCcum", call. = FALSE)
    m <- mg_add_cmt(m, "AUCcum", kind = "amount"); m <- mg_add_flow(m, "", "AUCcum", "expr", expr = drv); X <- "AUCcum" }
  else if (src == "col") { col <- trimws(col); if (!grepl("^[A-Za-z_][A-Za-z0-9_]*$", col) || col %in% c(taken(), "t")) stop("the exposure column needs a simple name not used in the model, e.g. AUC", call. = FALSE)
    m <- mg_add_cov(m, col); X <- col }
  else X <- drv
  sfx <- if (shared && length(trans) > 1L || length(trans) == 1L) "" else NULL
  std <- mg_expo_factor(form, X)$pars; clash <- any(std %in% taken())
  for (t1 in trans) { ft <- strsplit(t1, ">", fixed = TRUE)[[1]]; i <- which(m$flows$from == ft[1] & m$flows$to == ft[2])
    if (length(i) != 1L) stop("no transition ", t1, call. = FALSE)
    tag <- paste0(mg_idx(ft[1]), mg_idx(ft[2])); N <- if (is.null(sfx)) function(z) paste0(z, tag) else if (clash) function(z) paste0(z, "_mk") else identity
    k <- mg_flow_pars(m)[[i]][1]; FA <- mg_expo_factor(form, X, N)
    m <- mg_replace_par(m, k, sprintf("%s%s * %s", k, if (grepl("[0-9]$", k)) "_0" else "0", FA$fac))
    m <- mg_expo_start(m, FA$pars, x0, slope = if (form == "loglin") signif(0.5 / log(1 + x0), 2) else signif((if (form == "expo") 0.4 else 0.5) / x0, 2)) }
  m }
# where the boxes of these models are drawn: the states in a line (2) or a triangle (3), Drop below, the PK above -> no arrow
# behind a box (then drag them as you like)
mg_mkv_pos <- function(m) { X <- mg_mkv_of(m, mg_mkv(m)$obs[1]); live <- setdiff(X$states, X$absorbing); pk <- setdiff(m$cmts$name, X$states)
  if (length(live) > 3L || length(X$absorbing) > 1L) return(NULL)
  two <- length(live) == 2L
  m0 <- m; m0$cmts <- m$cmts[m$cmts$name %in% pk, , drop = FALSE]; m0$flows <- m$flows[!m$flows$from %in% X$states & !m$flows$to %in% X$states, , drop = FALSE]      # the PK part alone, then the states below it
  L <- if (length(pk)) mg_layout(m0) else mg_df(name = character(0), x = numeric(0), y = numeric(0)); y0 <- if (length(pk)) max(280, max(L$y[L$name %in% pk]) + 225) else 55
  rbind(L[L$name %in% pk, , drop = FALSE],
        mg_df(name = c(live, X$absorbing), x = c(if (two) c(30, 390) else c(30, 470, 250), if (length(X$absorbing)) (if (two) 210 else 250)),
              y = y0 + c(if (two) c(0, 0) else c(0, 0, 200), if (length(X$absorbing)) (if (two) 200 else 400)))) }
MG_MKV_TEMPLATES <- list(
  "Markov - 2 states"                             = function() mg_tpl_mkv(2),
  "Markov - 2 states + dropout"                   = function() mg_tpl_mkv(2, drop = TRUE),
  "Markov - 3 states"                             = function() mg_tpl_mkv(3),
  "Markov - 3 states + dropout"                   = function() mg_tpl_mkv(3, drop = TRUE),
  "Markov + PK (1 compartment, oral) - 2 states"           = function() mg_tpl_mkv(2, pk = TRUE),
  "Markov + PK (1 compartment, oral) - 2 states + dropout" = function() mg_tpl_mkv(2, drop = TRUE, pk = TRUE),
  "Markov + PK (1 compartment, oral) - 3 states"           = function() mg_tpl_mkv(3, pk = TRUE),
  "Markov + PK (1 compartment, oral) - 3 states + dropout" = function() mg_tpl_mkv(3, drop = TRUE, pk = TRUE))

# PK/PD is no longer stored as fixed combinations: the Library combines ANY PK model with ANY PD model (mb_add_pd).
# These were built-ins up to .builtin_models_v4: kept only to remove their UNCHANGED copies from the library folder.
MG_OLD_COMBOS <- list(
  # renamed in v6 (the name said "2 dose points": it is ONE dose split, not 2 routes)
  "PK - 1 compartment, first-order + zero-order absorption (2 dose points, fraction)" = function() { m <- mg_empty()
      m <- mg_add_cmt(m, "Aa", "amount"); m <- mg_add_cmt(m, "A1"); m <- mg_add_flow(m, "Aa", "A1", "k"); m <- mg_add_flow(m, "A1", "elim", "cl")
      m <- mg_add_def(m, "Fr", "ilogit(logitFr)")
      m <- mg_add_dose(m, "Aa", bio = "Fr"); m <- mg_add_dose(m, "A1", bio = "1 - Fr", dur = "D1", col = "Aa")
      m <- mg_add_obs(m, "CObs", "C", "comb"); mg_set_par(m, "D1", value = 2) },
  "PK/PD - effect compartment + Emax"                   = function() { m <- mg_tpl_pk(1, "iv"); m <- mg_add_cmt(m, "Ce", "amount")
      m <- mg_add_flow(m, "", "Ce", "expr", expr = "ke0 * (C - Ce)"); m$obs$name <- "CpObs"
      m <- mg_add_obs(m, "EObs", "E0 + Emax * Ce / (EC50 + Ce)", "add"); m <- mg_set_par(m, "ke0", value = 0.3); mg_set_par(m, "Emax", value = 50) },
  "PK/PD - indirect response I (inhibition of kin)"      = function() mg_idr(1),
  "PK/PD - indirect response II (inhibition of kout)"    = function() mg_idr(2),
  "PK/PD - indirect response III (stimulation of kin)"   = function() mg_idr(3),
  "PK/PD - indirect response IV (stimulation of kout)"   = function() mg_idr(4),
  "PK/PD - logistic growth (no drug effect), E(0) = Ebase"                 = function() mg_tpl_pdyn("logis"),
  "PK/PD - logistic growth + inhibition by exposure (kill Kdel x C/(C + ED50))" = function() mg_tpl_pdyn("logis_kill"),
  "PK/PD - logistic growth + kill proportional to E"                       = function() mg_tpl_pdyn("logis_killp"),
  "PK/PD - Gompertz growth + kill"                                         = function() mg_tpl_pdyn("gomp_kill"),
  "PK/PD - exponential growth + kill"                                      = function() mg_tpl_pdyn("exp_kill"),
  "PK/PD - feedback (moderator) indirect response: tolerance and rebound"   = function() mg_tpl_pdyn("feedback"),
  "PK/PD - tolerance compartment (effect fades with exposure)"             = function() mg_tpl_pdyn("tolcmt"),
  "PK/PD - precursor pool (stimulated release: tolerance and rebound)"     = function() mg_tpl_pdyn("precursor"),
  "PK/PD - myelosuppression (Friberg: transits + feedback)"                = function() mg_tpl_pdyn("friberg"))
#<<< QC piece G18
