# CHECK 47 - Model builder: the search of the starting values (QC step script 47_builder_starting_value_search.R)
# Data: small datasets made here (seeded) and the simulated example data_nonmem/sim_1cmt_oral_pk_cat_count_tte_rsnlme.csv.
# Proves: without drug effect the search gives the answers known by hand - time to event: events / follow-up; count: total count /
#         total time; score: the logits of the observed proportions; two-state Markov process: the exact rates from the observed
#         transition proportions; the -2LL of the event model equals its closed form; the matrix exponential equals the exact one;
#         on the simulated example the true shapes (Emax) win and the values are close to the truth; a PK model put under the responses of another (route Everything in one run). No NLME fit.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("47_builder_starting_value_search", "the search of the starting values against answers known by hand")
pkwf_root <- function() qc_tmp("pkwf_home")
for (f in c("00_shared_questions_and_files.R", "05_initial_estimates.R", "06_structural_model.R", "07_parameter_settings.R", "30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R", "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R",
            "36_builder_quick_nca_and_pd_models.R", "39_builder_automatic_markov.R", "42_builder_diagram.R", "43_builder_library.R", "47_builder_starting_value_search.R")) qc_step(f)
val <- function(S, n) unname(S$fits[[S$tab$Shape[S$tab$Present]]]$par[n])

# ---- no dose, no drug effect: 40 subjects, visits at 0, 1 ... 6
set.seed(11); n <- 40; tt <- 0:6; d <- expand.grid(TIME = tt, ID = seq_len(n))[, 2:1]
d$SC <- sample(0:2, nrow(d), TRUE, c(0.5, 0.3, 0.2)); d$NEV <- ifelse(d$TIME > 0, stats::rpois(nrow(d), 1.3), NA)
te <- round(stats::rexp(n, 0.12), 3); d$EV <- NA; w <- match(seq_len(n), d$ID); X <- data.frame(ID = seq_len(n), TIME = pmin(te, 6), SC = NA, NEV = NA, EV = as.numeric(te < 6)); d <- rbind(d, X); d <- d[order(d$ID, d$TIME), ]
none <- function(kind) switch(kind, tte = mg_add_tte(mg_empty(), "EV", "0", drug = "none", time = "none"), count = mg_add_count(mg_empty(), "NEV", "0", drug = "none", time = "none"), cat = mg_add_cat(mg_empty(), "SC", "0", 0:2, "none"))
go <- function(m, o) { S <- mg_scout(m, d, c(id = "ID", time = "TIME", stats::setNames(o, o)), shapes = FALSE, pk_fit = FALSE); S$res[[o]] }
A <- go(none("tte"), "EV"); D <- sum(X$EV); T <- sum(X$TIME)
qc_truth("hand: constant hazard = events / total follow-up", val(A, "h0"), D / T, 1e-3)
qc_truth("hand: -2LL of the constant hazard = -2 (D log(D / T) - D)", A$tab[["-2LL"]], -2 * (D * log(D / T) - D), 1e-4)
A <- go(none("count"), "NEV"); qc_truth("hand: Poisson rate = total count / total time", val(A, "h0"), sum(d$NEV, na.rm = TRUE) / (6 * n), 1e-3)
A <- go(none("cat"), "SC"); s <- d$SC[!is.na(d$SC)]; p2 <- mean(s >= 2); p1 <- mean(s >= 1)
qc_truth("hand: score, logit of the proportion of the highest level", val(A, "a"), log(p2 / (1 - p2)), 0.01); qc_truth("hand: score, shift = the difference of the two observed logits", val(A, "d"), log(p1 / (1 - p1)) - log(p2 / (1 - p2)), 0.01)

# ---- two-state Markov process, equal intervals: the rates have an exact solution
set.seed(5); k01 <- 0.3; k10 <- 0.5; K <- k01 + k10; pp <- function(from) if (from == 0) k01 / K * (1 - exp(-K)) else 1 - k10 / K * (1 - exp(-K)); Y <- NULL
for (i in 1:150) { y <- 0; for (t in 0:8) { if (t > 0) y <- as.numeric(stats::runif(1) < pp(y)); Y <- rbind(Y, data.frame(ID = i, TIME = t, ST = y)) } }
m <- mg_new_markov(mg_empty(), "ST", c("S0", "S1"), 0:1, start = "obs"); d <- Y; S <- go(m, "ST"); f <- Y$ST[-nrow(Y)]; g <- Y$ST[-1]; k <- Y$ID[-1] == Y$ID[-nrow(Y)]; a <- mean(g[k & f == 0] == 1); b <- mean(g[k & f == 1] == 0)
qc_truth("hand: Markov k01 = p01 / (p01 + p10) x -log(1 - p01 - p10)", val(S, "kS0S1"), -log(1 - a - b) * a / (a + b), 0.002); qc_truth("hand: Markov k10", val(S, "kS1S0"), -log(1 - a - b) * b / (a + b), 0.002)
Q <- array(c(-0.3, 0.5, 0.3, -0.5) * 7, c(1, 2, 2)); E <- mg_scout_expm(Q); r <- exp(-0.8 * 7); qc_truth("hand: matrix exponential of a two-state process", as.vector(E[1, , ]), c((0.5 + 0.3 * r) / 0.8, (0.5 - 0.5 * r) / 0.8, (0.3 - 0.3 * r) / 0.8, (0.3 + 0.5 * r) / 0.8), 1e-8)

# ---- the simulated example (truth: event h0 0.001, Emax 3, EC50 2; score a -3, b 4, ec50 1, d 2): the shape and the values
d <- qc_data("sim_1cmt_oral_pk_cat_count_tte_rsnlme.csv"); m <- mg_tpl_pk(1, "oral"); for (z in list(c("V", 20), c("Cl", 2), c("Ka", 1))) m <- mg_set_par(m, z[1], value = as.numeric(z[2])); pko <- m$obs$name[1]; dc <- m$doses$cmt[1]
m <- mg_add_cat(m, "CAT", "C", 0:2, "emax_inc"); m <- mg_add_tte(m, "EVENT", "C", drug = "none", time = "none")
S <- mg_scout(m, d, c(id = "ID", time = "TIME", ADDL = "ADDL", II = "II", stats::setNames(c("AMT", "CONC"), c(dc, pko)), CAT = "CAT", EVENT = "EVENT"), shapes = TRUE, pk_fit = FALSE)
qc_truth("the event: the drug effect is found (Emax, constant hazard), its present shape had none", as.numeric(S$res$EVENT$best == "constant hazard, Emax"), 1, 0); qc_truth("the score: Emax up is kept", as.numeric(S$res$CAT$best == "Emax up"), 1, 0)
v <- S$res$CAT$fits[["Emax up"]]$par; qc_truth("the score: a, b, ec50, d close to the truth (-3, 4, 1, 2)", unname(v[c("a", "b", "ec50", "d")]), c(-3, 4, 1, 2), 0.35); qc_truth("the event: h0 close to 0.001", unname(S$res$EVENT$fits[["constant hazard, Emax"]]$par[1]), 0.001, 0.3)
M <- mg_scout_use(S, list(EVENT = "constant hazard, Emax")); qc_truth("the shapes put together: a valid model with the same responses", as.numeric(c(!length(mg_check(M)$errors), identical(M$obs$name, m$obs$name))), c(1, 1), 0)
# ---- the PK model found put under the responses (mg_graft): the same PK gives the same model; another PK keeps the responses
srt <- function(x) sort(trimws(mg_pml(x))); G <- mg_graft(mg_scout_core(m, pko), m, pko); qc_truth("hand: the PK of a model put back under its responses = the same model", as.numeric(is.list(G) && identical(srt(G), srt(m))), 1, 0)
P <- mg_abs_variant(mg_tpl_pk(2, "oral"), "tr2"); P$obs$name <- pko; G <- mg_graft(P, m, pko); pn <- function(x) mg_params(x)$name; rp <- setdiff(pn(m), pn(mg_scout_core(m, pko)))
qc_truth("hand: another PK: its parameters + those of the responses, the same responses, a valid model", as.numeric(c(setequal(pn(G), c(pn(P), rp)), identical(G$obs$name, m$obs$name), !length(mg_check(G)$errors))), c(1, 1, 1), 0)
P$defs <- rbind(P$defs, mg_df(name = "h0", expr = "1")); qc_truth("hand: the same name in the PK and in the responses is refused", as.numeric(is.character(mg_graft(P, m, pko))), 1, 0)
# ---- everything in one run: the PK stage has only concentrations, so FOCE-ELS; a count, a score ... or a BQL response keeps Laplacian
ea <- "sort=TRUE method=Laplacian numIterations=1000"; b <- mg_tpl_pk(1, "oral"); M2 <- mg_set_oopt(b, b$obs$name[1], bql = "flag")
qc_truth("hand: estimation method of the PK stage", as.numeric(c(grepl("FOCE-ELS", mg_pk_estargs(ea, b)), grepl("Laplacian", mg_pk_estargs(ea, m)), grepl("Laplacian", mg_pk_estargs(ea, M2)), identical(mg_pk_estargs("method=QRPEM", b), "method=QRPEM"))), c(1, 1, 1, 1), 0)
qc_end()
