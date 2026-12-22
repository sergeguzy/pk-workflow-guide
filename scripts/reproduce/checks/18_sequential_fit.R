# CHECK 18 - Sequential fit of a model with several responses (QC step script 18_sequential_fit.R)
# Data: data/pkpd_effect_cmt_sim/ = the SIMULATED PK/PD example 34 of testing_shiny (1-compartment PK with an effect
#       compartment and an Emax model; responses CObs and EObs; its expected model files from the Model builder);
#       a post hoc table (V, Cl per subject) made up here, with one subject whose Cl changes at time 4 and one subject
#       missing. No fit is run (fm_seq_run fits each stage with the engine and is not called).
# Proves: the PML is cut into stages as stated: PK stage = only the statements CObs needs (V, Cl, CMultStdev, nV, nCl),
#         PD stage = V and Cl become fcovariate() columns, only the PD parameters and etas are kept - both compared with
#         lists written by hand from the model; the .mmdl is read and written back without change of content (round
#         trip); the post hoc values are put on every record carried forward in time (checked by hand record by record),
#         a subject without post hoc values is left out; the mapping and the estimation settings of the PD stage.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("18_sequential_fit", "stages cut from the PML of a simulated PK/PD model, .mmdl round trip, post hoc columns by hand")
for (s in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R")) qc_step(s)
qc_step("18_sequential_fit.R")
P <- qc_data_path("pkpd_effect_cmt_sim")
S <- fm_mmdl_read(file.path(P, "pkpd_effect_cmt_emax.mmdl"))
qc_truth(".mmdl sections in file order", as.numeric(identical(vapply(S, `[[`, "", "key"), c("Description", "DATA", "MAP", "MODEL", "ESTARGS"))), 1, 0)
L <- fm_mmdl_get(S, "MODEL")
code <- function(l) sub("#.*$", "", l)                 # statements without comments
O <- fm_seq_obs(L)
qc_truth("responses: CObs and EObs, both continuous (observe)", as.numeric(identical(paste(O$name, O$kind), c("CObs observe", "EObs observe"))), 1, 0)
# stage 1: PK alone
G1 <- fm_seq_stage(L, "CObs", note = "stage 1: CObs")
qc_expect_text("model of stage 1 (PK)", G1$lines)
qc_truth("hand: PK stage keeps stparm V, Cl, CMultStdev and etas nV, nCl only",
         as.numeric(c(identical(sort(G1$stparms), sort(c("V", "Cl", "CMultStdev"))), any(G1$lines == "\tranef(diag(nV, nCl) = c(0.1, 0.1))"))), c(1, 1), 0)
qc_truth("hand: PK stage drops E, Ce, ke0, E0, Emax, EC50, EEps, EObs",
         as.numeric(!any(grepl("E0|Emax|EC50|ke0|EEps|EObs|deriv\\(Ce", code(G1$lines)))), 1, 0)
qc_truth("hand: PK stage keeps the dose point and the PK equations",
         as.numeric(all(c("\tC = A1 / V", "\tderiv(A1 = - Cl * C)", "\tdosepoint(A1)") %in% G1$lines)), 1, 0)
# stage 2: PD with V, Cl fixed per subject
G2 <- fm_seq_stage(L, "EObs", ipp = c("V", "Cl"))
qc_expect_text("model of stage 2 (PD, V and Cl fixed per subject)", G2$lines)
qc_truth("hand: PD stage: V, Cl as fcovariate; stparm ke0, E0, Emax, EC50; etas nke0, nE0, nEC50",
         as.numeric(c(sum(grepl("^\tfcovariate\\((V|Cl)\\) ", G2$lines)) == 2, identical(sort(G2$stparms), sort(c("ke0", "E0", "Emax", "EC50"))),
                      any(G2$lines == "\tranef(diag(nke0, nE0, nEC50) = c(0.1, 0.1, 0.1))"), identical(G2$ipp, c("V", "Cl")))), c(1, 1, 1, 1), 0)
qc_truth("hand: PD stage drops CObs, CEps, CMultStdev, tvV, tvCl", as.numeric(!any(grepl("CObs|CEps|CMultStdev|tvV|tvCl\\b", code(G2$lines)))), 1, 0)
qc_truth("both stages at once = the model itself (nothing dropped)", length(fm_seq_stage(L, c("CObs", "EObs"))$dropped), 0, 0)
qc_truth("label of the order", as.numeric(identical(fm_seq_label(list("CObs", c("EObs", "AE"))), "CObs  ->  EObs + AE")), 1, 0)
# .mmdl round trip
f2 <- file.path(qc_tmp("mmdl"), "round_trip.mmdl"); fm_mmdl_write(S, f2)
S2 <- fm_mmdl_read(f2)
nb <- function(S) lapply(S, function(s) { x <- s$lines; x[nzchar(trimws(x))] })
qc_truth("round trip: every section has the same non-empty lines", as.numeric(identical(nb(S), nb(S2))), 1, 0)
qc_expect_text("written .mmdl", readLines(f2))
# post hoc columns
d <- utils::read.csv(file.path(P, "pkpd_effect_cmt_data.csv"), check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("", "NA", "."))
ids <- sort(unique(d$ID)); miss_id <- ids[length(ids)]
ph <- data.frame(ID = ids[-length(ids)], time = 0, V = round(20 * exp(stats::rnorm(length(ids) - 1, 0, 0.25)), 4), Cl = round(2 * exp(stats::rnorm(length(ids) - 1, 0, 0.25)), 4))
ph <- rbind(ph, data.frame(ID = ids[1], time = 4, V = ph$V[1], Cl = 3.3333))           # subject 1: Cl changes at time 4
D <- fm_seq_data(d, "ID", "TIME", c("V", "Cl"), list(V = list(stage = 1L, ph = ph), Cl = list(stage = 1L, ph = ph)))
qc_truth("subject without post hoc values left out", c(D$missing == as.character(miss_id), sum(D$d$ID == miss_id)), c(1, 0), 0)
qc_truth("Cl recognised as changing in time; V not", as.numeric(identical(D$vary, "Cl")), 1, 0)
hand <- t(vapply(seq_len(nrow(D$d)), function(i) { r <- ph[ph$ID == D$d$ID[i] & ph$time <= D$d$TIME[i], ]; if (!nrow(r)) r <- ph[ph$ID == D$d$ID[i], ][1, ]
  r <- r[which.max(r$time), ]; c(r$V, r$Cl) }, c(0, 0)))
qc_truth("hand: V and Cl of every record = post hoc row of the subject at that time or before", c(D$d$V, D$d$Cl), c(hand[, 1], hand[, 2]), 0)
qc_expect("dataset of stage 2 (first 12 rows)", utils::head(D$d, 12))
# the whole PD stage as the automatic route builds it: model, mapping, dataset, settings
SQ <- list(ph = ph, pars = c("V", "Cl"), pk_obs = "CObs", idcol = "ID", tcol = "TIME", fit = "fit_pk")
A <- fm_seq_apply(SQ, L, fm_mmdl_get(S, "MAP"), file.path(P, "pkpd_effect_cmt_data.csv"), "sort=FALSE method=FOCE-ELS", qc_tmp("route"), "pd")
qc_expect_text("mapping of the PD stage", A$map)
qc_truth("hand: mapping = id, time, A1, EObs + V=V, Cl=Cl (CObs not mapped)", as.numeric(identical(sort(A$map), sort(c("id=ID", "time=TIME", "A1=A1", "EObs=EObs", "V=V", "Cl=Cl")))), 1, 0)
qc_truth("PD stage keeps etas -> method unchanged; dataset written with the ipp columns",
         as.numeric(c(identical(A$estargs, "sort=FALSE method=FOCE-ELS"), all(c("V", "Cl") %in% names(utils::read.csv(A$data_file))))), c(1, 1), 0)
qc_end()