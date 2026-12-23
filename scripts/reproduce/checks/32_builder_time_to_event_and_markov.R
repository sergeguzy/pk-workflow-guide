# CHECK 32 - Model builder: time-to-event and continuous-time Markov responses (QC step script 32_builder_time_to_event_and_markov.R)
# Data: simulated datasets data/sim_1cmt_oral_tte_emax_rsnlme.csv (first event), sim_1cmt_oral_rtte_emax_rsnlme.csv (repeated events),
#       sim_markov_2state_rsnlme.csv, sim_markov_dropout_rsnlme.csv, sim_markov_4state_rsnlme.csv, sim_markov_pk_drug_rsnlme.csv,
#       sim_ctmc_q3w_rsnlme.csv (Markov states); the expected models of testing_shiny (data/builder_expected_<case>__<model>.mdl and
#       _SIMULATION.pml).
# Proves: the time-to-event models (event() / LL(), constant, Weibull, own time factor; h0 = crude event rate of the data) and the
#         Markov models (states from the data, initial rates = matrix logarithm of the observed transitions, drug effects, random
#         effects, rates replaced by an expression, a process drawn first) give exactly the PML of the fit and of the simulation of
#         the expected models of testing_shiny (cases 03, 04, 11, 11b, 11c, 12, 36, 37, 38, 51 - 56: independent truths);
#         the crude event rate and the 2-state initial rates are recomputed by hand (closed form of the matrix logarithm),
#         a first visit after time 0 adds nothing to the likelihood (the LL() line is executed by hand),
#         the Markov VPC summary and the dropout extension on a small hand example.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("32_builder_time_to_event_and_markov", "time-to-event and Markov responses -> the PML (fit and simulation) of the expected models")
# script 32 is one piece of model_graph.R: the whole file (scripts 30 - 43, functions only) is read
for (f in c("30_builder_model_description.R", "31_builder_categorical_irt_count.R", "32_builder_time_to_event_and_markov.R", "33_builder_pml_code.R",
            "34_builder_covariates_bootstrap_scenarios.R", "35_builder_automatic_pk.R", "36_builder_quick_nca_and_pd_models.R",
            "37_builder_automatic_categorical.R", "38_builder_automatic_count.R", "39_builder_automatic_markov.R", "40_builder_automatic_time_to_event.R",
            "41_builder_automatic_pkpd.R", "42_builder_diagram.R", "43_builder_library.R")) qc_step(f)
`%||%` <- function(a, b) if (is.null(a)) b else a
lines_of <- function(x) sub("\\s+$", "", unlist(strsplit(paste(x, collapse = "\n"), "\n", fixed = TRUE)))
same_file <- function(item, txt, case, file) { qc_expect_text(item, txt)
  e <- lines_of(readLines(qc_data_path(sprintf("builder_expected_%s__%s", case, file)), warn = FALSE))
  qc_truth(paste(item, "= testing_shiny", file), as.numeric(identical(e, lines_of(txt))), 1, 0, note = sprintf("%s/%s, %d lines", case, file, length(e))) }
same_mkv <- function(item, m, case, stem) { same_file(item, mg_pml(m), case, paste0(stem, ".mdl"))
  same_file(paste(item, "(simulation)"), mg_pml(m, sim = TRUE), case, paste0(stem, "_SIMULATION.pml")) }
setv <- function(m, v) { for (p in names(v)) m <- mg_set_par(m, p, value = v[[p]]); m }
val <- function(m, p) { pv <- mg_params(m); pv$value[pv$name == p] }
med <- function(x) { x <- x[is.finite(x) & x > 0]; stats::median(x) }
pk1 <- function() mg_tpl_pk(1, "oral")
pkprop <- function() { m <- mg_tpl_pk(1, "oral"); m$obs <- m$obs[0, ]; mg_add_obs(m, "CObs", "C", "prop") }
h0_of <- function(d, col) { fe <- lapply(split(seq_len(nrow(d)), d$ID), function(w) mg_tte_first(d$TIME[w], d[[col]][w]))
  fe <- do.call(rbind, fe[!vapply(fe, is.null, TRUE)]); list(h0 = sum(fe[, "ev"]) / sum(fe[, "t"]), tmax = max(fe[, "t"])) }
# crude event rate by hand: per subject, first record with an event (code not 0) or censored at its last record
h0_hand <- function(d) { ev <- 0; fu <- 0
  for (s in split(d, d$ID)) { s <- s[!is.na(s$EVENT), ]; if (!nrow(s)) next; s <- s[order(s$TIME), ]
    k <- which(s$EVENT != 0)[1]; if (is.na(k)) fu <- fu + s$TIME[nrow(s)] else { ev <- ev + 1; fu <- fu + s$TIME[k] } }
  ev / fu }

# 1. first event (case 03): event() and LL(), h0 = crude rate
d <- qc_data("sim_1cmt_oral_tte_emax_rsnlme.csv"); H <- h0_of(d, "EVENT")
tte_m <- function(form, time = "none", texpr = "", H) mg_add_tte(pk1(), "EVENT", "C", form, "emax", time, texpr, "", h0 = H$h0, tmax = H$tmax)
m3 <- tte_m("event", H = H)
same_file("03 first event, event()", mg_pml(m3), "03_tte_first_event", "A_event.mdl")
same_file("03 first event, LL()", mg_pml(tte_m("LL", H = H)), "03_tte_first_event", "B_LL.mdl")
qc_truth("hand: h0 = events / follow-up (3 significant digits)", val(m3, "h0"), signif(h0_hand(d), 3), 1e-12, note = sprintf("crude rate %.5g", h0_hand(d)))
qc_truth("hand: first event at 5 of (0 0 1 0) at t (1 3 5 7); censored at 7 if none", c(mg_tte_first(c(1, 3, 5, 7), c(0, 0, 1, 0)), mg_tte_first(c(1, 3, 7), c(0, 0, 0))), c(5, 1, 7, 0), 0)
# 2. repeated events, own time factor (case 04)
d4 <- qc_data("sim_1cmt_oral_rtte_emax_rsnlme.csv"); H4 <- h0_of(d4, "EVENT")
same_file("04 repeated events, exp(-kt * t)", mg_pml(tte_m("event", "expr", "exp(-kt * t)", H4)), "04_repeated_tte", "A_rtte_event.mdl")

# 3. Markov models from the data (cases 11, 11b, 11c, 12, 37, 38, 36)
mkv <- function(m, d, codes, start, absorbing = character(0)) {
  st <- paste0("S", mg_levtag(codes)); for (s in st) if (!s %in% m$cmts$name) m <- mg_add_cmt(m, s, kind = "amount")
  for (a in setdiff(st, absorbing)) for (b in st) if (a != b) m <- mg_add_flow(m, a, b, "k")
  m0 <- m; m <- mg_add_markov(m, "STATE", st, codes, start)
  pv <- mg_params(m); rp <- unlist(mg_flow_pars(m)[which(m$flows$from %in% st & m$flows$to %in% st)])
  for (p in intersect(rp, pv$name[pv$eta])) if (!p %in% m0$pars$name) m <- mg_set_par(m, p, eta = FALSE)
  I <- mg_mkv_init(m, "STATE", data.frame(id = d$ID, time = d$TIME, y = d$STATE))
  for (p in names(I$values)) m <- mg_set_par(m, p, value = I$values[[p]], lower = 0)
  mg_set_opt(m, "kind", if (length(setdiff(m$cmts$name, st))) "both" else "mkv") }
first_state <- function(d) { s <- d[is.finite(d$STATE), ]; f1 <- s$STATE[!duplicated(s$ID)]; if (length(unique(f1)) > 1L) "obs" else format(f1[1], trim = TRUE) }
d11 <- qc_data("sim_markov_2state_rsnlme.csv"); m2 <- mkv(mg_empty(), d11, c("0", "1"), first_state(d11))
same_mkv("11 Markov 2 states", m2, "11_markov_2states", "A_fit")
I2 <- mg_mkv_init(m2, "STATE", data.frame(id = d11$ID, time = d11$TIME, y = d11$STATE))
qc_expect("11 initial rates and transition counts", list(rates = I2$values, counts = as.vector(I2$counts), dt = I2$dt))
# hand: 2 states, typical interval h: P = [1-p, p; q, 1-q] -> generator rates k01 = -p log(1-p-q) / (h (p+q)), k10 = -q log(1-p-q) / (h (p+q))
o <- d11[is.finite(d11$STATE), ]; o <- o[order(o$ID, o$TIME), ]; nx <- c(o$ID[-1] == o$ID[-nrow(o)], FALSE)
a <- o$STATE[nx]; b <- o$STATE[which(nx) + 1]; dt <- o$TIME[which(nx) + 1] - o$TIME[nx]; h <- median(dt); ty <- abs(dt - h) <= 0.25 * h
p <- mean(b[ty & a == 0] == 1); q <- mean(b[ty & a == 1] == 0); L <- -log(1 - p - q) / (h * (p + q))
qc_truth("hand: 2-state initial rates (closed-form matrix logarithm)", c(val(m2, "kS0S1"), val(m2, "kS1S0")), signif(c(p * L, q * L), 3), 1e-12,
         note = sprintf("p = %.4f, q = %.4f, interval %g", p, q, h))
qc_truth("hand: transition counts 0->0, 1->0, 0->1, 1->1", as.vector(I2$counts), as.vector(table(factor(a, 0:1), factor(b, 0:1))), 0)
d11b <- qc_data("sim_markov_dropout_rsnlme.csv"); m3s <- mkv(mg_empty(), d11b, c("0", "1", "2"), first_state(d11b), absorbing = "S2")
same_mkv("11b Markov + dropout (absorbing)", m3s, "11b_markov_dropout", "A_fit")
d11c <- qc_data("sim_markov_4state_rsnlme.csv"); m4 <- mkv(mg_empty(), d11c, c("0", "1", "2", "3"), first_state(d11c))
same_mkv("11c Markov 4 states, 12 transitions", m4, "11c_markov_4states", "A_fit")
d12 <- qc_data("sim_markov_pk_drug_rsnlme.csv"); mp <- mkv(pk1(), d12, c("0", "1", "2"), first_state(d12), absorbing = "S2")
mp <- mg_mkv_drug(mp, "S0", "S1", "C", "emax", init = med(d12$CONC)); mp <- mg_set_par(mp, "kS0S1", eta = TRUE)
same_mkv("12 Markov + PK, drug effect, random effect", mp, "12_markov_pk_drug_eta", "A_fit")
mr <- mkv(pk1(), d12, c("0", "1", "2"), first_state(d12), absorbing = "S2"); mr <- mg_set_par(mr, "kS0S1", eta = TRUE)
mr <- mg_replace_par(mr, "kS0S1", "kS0S1_0 * (1 + EmaxS0S1 * C / (EC50S0S1 + C))")
mr <- mg_set_par(mr, "EmaxS0S1", value = 1, lower = 0); mr <- mg_set_par(mr, "EC50S0S1", value = signif(med(d12$CONC), 2), lower = 0)
same_mkv("37 Markov rate replaced by an expression", mr, "37_markov_replace_rate", "A_fit")
m38 <- mg_new_markov(mg_set_opt(mg_empty(), "kind", "mkv"), "STATE", c("Well", "Ill", "Drop"), absorbing = "Drop", start = first_state(d11b))
I38 <- mg_mkv_init(m38, "STATE", data.frame(id = d11b$ID, time = d11b$TIME, y = d11b$STATE))
for (p in names(I38$values)) m38 <- mg_set_par(m38, p, value = I38$values[[p]], lower = 0)
same_mkv("38 Markov process drawn first (Well, Ill, Drop)", m38, "38_markov_drawn_first", "A_fit")
qc_expect("38 Markov check (errors, warnings)", lapply(mg_mkv_check(m38), function(x) paste(c("", x), collapse = " | ")))
d36 <- qc_data("sim_ctmc_q3w_rsnlme.csv")
m36 <- pk1(); for (s in c("S0", "S1", "S2")) m36 <- mg_add_cmt(m36, s, kind = "amount")
for (f in list(c("S0", "S1"), c("S1", "S0"), c("S1", "S2"), c("S2", "S1"))) m36 <- mg_add_flow(m36, f[1], f[2], "k")
m36 <- mg_add_markov(m36, "STATE", c("S0", "S1", "S2"), c("0", "1", "2"), first_state(d36))
I36 <- mg_mkv_init(m36, "STATE", data.frame(id = d36$ID, time = d36$TIME, y = d36$STATE))
for (p in names(I36$values)) m36 <- mg_set_par(m36, p, value = I36$values[[p]], lower = 0)
m36 <- mg_mkv_drug(m36, "S0", "S1", "C", "lin"); m36 <- mg_mkv_drug(m36, "S1", "S2", "C", "lin"); m36 <- mg_mkv_drug(m36, "S2", "S1", "C", "expo")
m36 <- mg_set_par(m36, "kS0S1", eta = TRUE); m36 <- mg_set_par(m36, "kS1S2", eta = TRUE); m36 <- mg_set_opt(m36, "kind", "both")
same_mkv("36 PK-driven Markov severity (Q3W)", m36, "36_ctmc_pk_severity_q3w", "A_ctmc_q3w")
qc_expect("36 initial rates from the data", I36$values)

# 4. the Markov models of the automatic route (cases 51 - 53)
mkv_keep <- function(m, keep) { k <- paste(m$flows$from, m$flows$to); st <- mg_mkv_states(m)
  m$flows <- m$flows[!(m$flows$from %in% st & m$flows$to %in% st) | k %in% keep, , drop = FALSE]; m }
m51 <- mg_set_opt(mg_new_markov(mg_empty(), "STATE", paste0("S", 0:3), 0:3, start = "obs"), "kind", "mkv")
m51 <- mkv_keep(m51, c("S0 S1", "S1 S0", "S1 S2", "S2 S1", "S2 S3", "S3 S2", "S0 S2"))
m51 <- setv(m51, c(kS0S1 = 0.2, kS1S0 = 0.3, kS1S2 = 0.15, kS2S1 = 0.25, kS2S3 = 0.1, kS3S2 = 0.2, kS0S2 = 0.03))
same_mkv("51 Markov 4 states, 7 transitions", m51, "51_auto_markov_4states", "A_expected")
m52 <- mg_new_markov(setv(pkprop(), c(V = 20, Cl = 2, Ka = 1)), "STATE", paste0("S", 0:2), 0:2, absorbing = "S2")
m52 <- mg_set_opt(mg_mkv_drug(m52, "S0", "S1", drv = "C", form = "emax", init = 3), "kind", "both")
m52 <- setv(m52, c(kS0S1 = 0.03, EmaxS0S1 = 5, EC50S0S1 = 3, kS1S0 = 0.15, kS0S2 = 0.004, kS1S2 = 0.002)); m52 <- mg_set_par(m52, "kS0S1", eta = TRUE, omega = 0.25)
same_mkv("52 Markov + PK, Emax on 0->1", m52, "52_auto_markov_pk_drug", "A_expected")
m53 <- mg_empty(); m53$covs <- mg_df(name = "DOSE", type = "cont", center = "", levels = "", ref = "")
m53 <- mg_new_markov(m53, "STATE", paste0("S", 0:2), 0:2, absorbing = "S2")
m53 <- mg_set_opt(mg_mkv_drug(m53, "S0", "S1", drv = "DOSE", form = "emax", init = 50), "kind", "mkv")
m53 <- setv(m53, c(kS0S1 = 0.05, EmaxS0S1 = 4, EC50S0S1 = 50, kS1S0 = 0.1, kS0S2 = 0.02, kS1S2 = 0.005)); m53 <- mg_set_par(m53, "kS0S1", eta = TRUE, omega = 0.3)
same_mkv("53 Markov driven by DOSE", m53, "53_auto_markov_dose", "A_expected")

# 4b. FIRST VISIT AFTER TIME 0 (start = the observed state): it only sets the state, the likelihood starts at the second visit.
# The LL() line and its doafter are read from the PML and executed here for one subject: state 1 at time 5, state 0 at time 8.
mf <- mg_new_markov(mg_empty(), "STATE", c("S0", "S1"), 0:1, start = "obs"); mf <- setv(mf, c(kS0S1 = 0.1, kS1S0 = 0.2)); l <- mg_pml(mf); l <- unlist(strsplit(l, "\n"))
ll <- sub("^\\s*LL\\(STATE, (.*),$", "\\1", grep("^\\s*LL\\(STATE", l, value = TRUE)); ll <- str2lang(sub("^\\((.*) \\? (.*) : (.*)\\)$", "ifelse(\\1, \\2, \\3)", ll))
af <- str2expression(strsplit(sub("^.*doafter = \\{(.*)\\}\\).*$", "\\1", grep("doafter", l, value = TRUE)), "; ")[[1]])
move <- function(E, dt) { s <- 0.3; p1 <- E$S1; E$S1 <- 0.1 / s + (p1 - 0.1 / s) * exp(-s * dt); E$S0 <- 1 - E$S1 }      # closed form of the two equations
E <- list2env(list(S0 = 0, S1 = 1, seen_STATE = 0)); tot <- 0
for (v in list(c(5, 1), c(3, 0))) { move(E, v[1]); E$STATE <- v[2]; E$STATENow <- v[2]; tot <- tot + eval(ll, E); for (a in as.list(af)) eval(a, E) }
qc_truth("hand: first visit at time 5: log likelihood = log P(1 -> 0 in 3), nothing for the first visit", tot, log(0.2 / 0.3 * (1 - exp(-0.3 * 3))), 1e-12)
qc_truth("hand: the start is one fixed state only when everybody is seen in it at time 0", as.numeric(c(mg_mkv_start(c(1, 1, 2), c(0, 1, 0), c(1, 0, 1)) == "1",
         mg_mkv_start(c(1, 1, 2), c(5, 6, 0), c(1, 0, 1)) == "obs", mg_mkv_start(c(1, 2), c(0, 0), c(1, 0)) == "obs")), c(1, 1, 1), 0)

# 5. the time-to-event models of the automatic route (cases 54 - 56)
m54 <- mg_empty(); m54$covs <- mg_df(name = "DOSE", type = "cont", center = "", levels = "", ref = "")
m54 <- mg_add_flow(mg_add_cmt(m54, "Tclock", "amount", init = "0"), "", "Tclock", "expr", expr = "1")
m54 <- setv(mg_add_tte(m54, "EVENT", "DOSE", "event", "imax", "weib"), c(h0 = 0.005, gam = 1.5, Imax = 0.7, IC50 = 50))
same_file("54 TTE Weibull, inhibition by DOSE", mg_pml(m54), "54_auto_tte_dose_weibull", "A_expected.mdl")
m55 <- setv(mg_add_tte(pkprop(), "EVENT", "C", "event", "emax", "none", h0 = H$h0, tmax = H$tmax), c(V = 20, Cl = 2, Ka = 1, h0 = 0.001, Emax = 3, EC50 = 2))
same_file("55 TTE + PK, first event", mg_pml(m55), "55_auto_tte_pk_first_event", "A_expected.mdl")
m56 <- mg_add_tte(pkprop(), "EVENT", "C", "event", "emax", "expr", "exp(-kt * t)", h0 = H4$h0, tmax = H4$tmax)
m56 <- mg_set_par(setv(m56, c(V = 20, Cl = 2, Ka = 1, h0 = 0.004, kt = 0.003, Emax = 3, EC50 = 2)), "h0", eta = TRUE, omega = 0.3)
same_file("56 repeated TTE + PK, random effect on h0", mg_pml(m56), "56_auto_rtte_pk", "A_expected.mdl")

# 6. Markov VPC summary and the dropout extension on a hand example
obs <- data.frame(id = c(1, 1, 2, 2), time = c(0, 1, 0, 1), y = c(0, 1, 0, 0))
sim <- data.frame(repl = rep(1:2, each = 4), id = rep(c(1, 1, 2, 2), 2), time = rep(c(0, 1), 4), y = c(0, 1, 0, 1, 0, 0, 0, 0))
V <- mg_mkv_vpc_sum(obs, sim, c(0, 1)); p1 <- V$prop[V$prop$state == 1, ]
qc_truth("hand: VPC proportion in state 1 at t = 1: observed 0.5, simulated median 0.5 (1 and 0)", c(p1$obs[p1$t == 1], p1$md[p1$t == 1]), c(0.5, 0.5), 1e-12)
qc_truth("hand: observed transitions 0->0 = 1, 0->1 = 1", c(V$tobs["0", "0"], V$tobs["0", "1"]), c(1, 1), 0)
de <- mg_mkv_extend(data.frame(ID = c(1, 1, 2, 2, 2), TIME = c(0, 1, 0, 1, 2), STATE = c(0, 2, 0, 0, 0)), "ID", "TIME", "STATE", 2)
qc_truth("hand: subject 1 dropped out at t = 1 -> a visit at t = 2 in state 2 is added", c(nrow(de), de$TIME[de$ID == 1], de$STATE[de$ID == 1]), c(6, 0, 1, 2, 0, 2, 2), 0)
qc_end()