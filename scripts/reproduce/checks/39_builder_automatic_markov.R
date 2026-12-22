# CHECK 39 - Model builder: automatic route, continuous-time Markov (QC step script 39_builder_automatic_markov.R)
# Data: data/sim_markov_2state_rsnlme.csv (simulated 2-state process, testing_shiny example 11) and
#       data/sim_markov_dropout_rsnlme.csv (simulated 3 states with a dropout state nobody leaves, example 11b).
# Proves: the automatic Markov route (no drug effect, no strata, Naive-Pooled) finds the states, the absorbing (dropout)
#         state and the start state of each dataset, and its fit of the transition proportions gives the same rates as an
#         OWN maximum-likelihood fit written here (independent truth): every pair of consecutive records of a subject is a
#         transition i -> j over the interval dt with probability [expm(Q dt)]_ij (2 states: closed form
#         P01 = k01/(k01 + k10) (1 - exp(-(k01 + k10) dt))). The model handed to NLME uses these rates.
#         NO NLME fit is run (stub: the route stops at the fit). The 4-state example (51) and the drug-effect examples
#         (52, 53) take 50 - 65 s in R and are left out (the time limit of a check is 30 s).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("39_builder_automatic_markov", "automatic Markov route up to the NLME fit: rates = own maximum likelihood")
pkwf_root <- function() qc_tmp("pkwf_home")          # never the user's own PK_workflow folder
for (f in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "07_parameter_settings.R",
            "05_initial_estimates.R", "30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R",
            "33_builder_pml_code.R", "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
CAP <- new.env()                                      # the NLME fit is NOT run: the stub keeps the model and stops the route
fm2_fit <- function(proj, stem, l, mstr, desc, data_file, ea, host, ...) { CAP[[stem]] <- list(pml = l, map = mstr, data = data_file, ea = ea); stop("QC check: no NLME fit") }
run_route <- function(A, data, tag) { rd <- qc_tmp(tag); df <- file.path(rd, "data.csv"); invisible(file.copy(qc_data_path(data), df, overwrite = TRUE))
  A <- c(A, list(rd = rd, data_file = df, idcol = "ID", tcol = "TIME", estargs = "sort=FALSE method=FOCE-ELS", host = list(cores = 1, mode = "None"),
                 ask_final = FALSE, ask_help = FALSE, seq = FALSE, a_str = 0.05))
  sf <- file.path(rd, "auto_spec.rds"); saveRDS(A, sf); for (k in ls(CAP)) rm(list = k, envir = CAP); log <- utils::capture.output(mg_auto_run(sf)); list(rd = rd, log = log, cap = as.list(CAP)) }
spec <- list(what = "markov", m = mg_empty(), map = list(id = "ID", time = "TIME"),
             mkv = list(col = "STATE", name = "STATE", drv_kind = "none", drv = "", drug = "emax", drug_tr = character(0), drug_test = TRUE, prune = TRUE,
                        strata = character(0), eta = FALSE))
# own maximum likelihood of the rates from the pairs of consecutive records
expm_ <- function(A) { s <- max(0, ceiling(log2(max(1, sum(abs(A)))))) + 1; B <- A / 2^s; E <- diag(nrow(A)); T <- E
  for (k in 1:30) { T <- T %*% B / k; E <- E + T }; for (i in seq_len(s)) E <- E %*% E; E }
pairs_of <- function(d) { d <- d[order(d$ID, d$TIME), ]; n <- nrow(d); same <- d$ID[-1] == d$ID[-n]
  data.frame(from = d$STATE[-n][same], to = d$STATE[-1][same], dt = (d$TIME[-1] - d$TIME[-n])[same]) }
own_ml <- function(P, K, rates, start) {             # rates: list of c(i, j) (0-based states)
  nll <- function(u) { Q <- matrix(0, K, K); for (r in seq_along(rates)) Q[rates[[r]][1] + 1, rates[[r]][2] + 1] <- exp(u[r]); diag(Q) <- -rowSums(Q)
    s <- 0; for (dt in unique(P$dt)) { E <- expm_(Q * dt); w <- P$dt == dt; s <- s - sum(log(pmax(E[cbind(P$from[w] + 1, P$to[w] + 1)], 1e-300))) }; s }
  o <- stats::optim(log(start), nll, control = list(reltol = 1e-12, maxit = 4000)); o <- stats::optim(o$par, nll, method = "BFGS", control = list(reltol = 1e-14)); exp(o$par) }
est <- function(rd) { x <- utils::read.csv(file.path(rd, "TRANSITION_FIT", "transition_fit_estimates.csv")); stats::setNames(x$Estimate, x$Parameter) }

# 1. two states (example 11)
R2 <- run_route(spec, "sim_markov_2state_rsnlme.csv", "two")
qc_truth("2 states: states S0 = 0, S1 = 1; everybody starts in S1; stops at the NLME stub", as.numeric(c(any(grepl("S0 = 0, S1 = 1. Start: everybody in S1", R2$log, fixed = TRUE)),
         grepl("^STOPPED", readLines(file.path(R2$rd, "auto_status.txt"))[2]), length(R2$cap) == 1)), c(1, 1, 1), 0)
e2 <- est(R2$rd); qc_expect("2 states: fitted rates", as.list(e2))
P2 <- pairs_of(qc_data("sim_markov_2state_rsnlme.csv"))
ll2 <- function(k) { s <- k[1] + k[2]; p01 <- k[1] / s * (1 - exp(-s * P2$dt)); p10 <- k[2] / s * (1 - exp(-s * P2$dt))
  sum(log(ifelse(P2$from == 0, ifelse(P2$to == 1, p01, 1 - p01), ifelse(P2$to == 0, p10, 1 - p10)))) }
o2 <- stats::optim(log(c(1, 0.5)), function(u) -ll2(exp(u)), control = list(reltol = 1e-14, maxit = 4000))
qc_truth("hand: 2 states, closed-form maximum likelihood k01, k10 = the route's fit (3 digits)", e2[c("tvkS0S1", "tvkS1S0")], exp(o2$par), 2e-3,
         note = sprintf("own: %s", paste(signif(exp(o2$par), 4), collapse = ", ")))
qc_expect_text("2 states: model handed to NLME", R2$cap[[1]]$pml)
fx <- function(l, p) as.numeric(sub(sprintf("^.*fixef\\(%s = c\\([^,]*,\\s*([-0-9.eE]+).*$", p), "\\1", grep(sprintf("fixef\\(%s =", p), l, value = TRUE)))
qc_truth("its initial rates = the fitted rates (4 digits)", c(fx(R2$cap[[1]]$pml, "tvkS0S1"), fx(R2$cap[[1]]$pml, "tvkS1S0")), signif(e2[c("tvkS0S1", "tvkS1S0")], 4), 1e-9)

# 2. three states with dropout (example 11b)
RD <- run_route(spec, "sim_markov_dropout_rsnlme.csv", "dropout")
qc_truth("dropout: S2 absorbing (nobody leaves it), everybody starts in S0", as.numeric(c(any(grepl("absorbing (nobody leaves it in the data, e.g. dropout): S2", RD$log, fixed = TRUE)),
         any(grepl("Start: everybody in S0", RD$log, fixed = TRUE)))), c(1, 1), 0)
eD <- est(RD$rd); qc_expect("dropout: fitted rates", as.list(eD))
qc_truth("hand: rates estimated = 0->1, 0->2, 1->0, 1->2 (none out of the absorbing state)", as.numeric(setequal(names(eD), c("tvkS0S1", "tvkS0S2", "tvkS1S0", "tvkS1S2"))), 1, 0)
PD <- pairs_of(qc_data("sim_markov_dropout_rsnlme.csv")); PD <- PD[PD$from != 2, ]
oD <- own_ml(PD, 3, list(c(0, 1), c(0, 2), c(1, 0), c(1, 2)), c(0.2, 0.03, 0.07, 0.006))
qc_truth("hand: 3 states, maximum likelihood with expm(Q dt) = the route's fit (3 digits)", eD[c("tvkS0S1", "tvkS0S2", "tvkS1S0", "tvkS1S2")], oD, 5e-3,
         note = sprintf("own: %s", paste(signif(oD, 4), collapse = ", ")))
qc_expect_text("dropout: model handed to NLME", RD$cap[[1]]$pml)
qc_end()