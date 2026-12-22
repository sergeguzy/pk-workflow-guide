# CHECK 19 - Translation NONMEM <-> RsNLME (QC step script 19_nonmem_translation.R)
# Data: the files of testing_shiny cases 65 and 67 (simulated tutorial data in NONMEM format; nothing real):
#   data/nm65_run1.ctl (1-compartment oral ADVAN2 TRANS2, WT on CL, proportional + additive error), data/nm65_data.csv (its
#   NONMEM dataset), data/nm65_run2_not_in_rsnlme.ctl ($MIX, $PRIOR, BAYES, verbatim Fortran) and the EXPECTED files kept
#   in those cases: nm65_A_run1.mdl, nm65_A_run1_rsnlme.csv, nm65_A_run1_back.ctl, nm65_A_run1_nonmem.csv,
#   nm65_A_run2_translation_report.txt, nm67_A_final_run1.mmdl (final model of case 67), nm67_A_run1_back_final.ctl.
# Proves: (1) NONMEM -> PML, the NONMEM dataset -> RsNLME dataset, PML -> NONMEM control stream and the RsNLME dataset ->
#         NONMEM dataset give exactly the expected files of case 65 (only the date in the header comment differs);
#         (2) the error codes E-RSNLME-01/02/03/04/09 of run2 are the expected ones; (3) the two step 3 routes
#         (nm_import_route at the start, nm_export_route at the end), run with scripted answers, write these files; the end
#         route on the final model of case 67 writes the control stream of case 67 (final estimates); (4) the final estimates
#         of a fit (theta.csv / omega.csv) are put into the PML as in case 67.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("19_nonmem_translation", "NONMEM <-> RsNLME translation of the control stream and dataset of examples 65 and 67")
qc_step("19_nonmem_translation.R")

nodate <- function(x) gsub("20[0-9]{2}-[0-9]{2}-[0-9]{2}", "DATE", x)     # the header comment holds the day of the translation
same_txt <- function(a, b) { a <- sub("\\s+$", "", nodate(a)); b <- sub("\\s+$", "", nodate(b)); if (identical(a, b)) 0 else 1 }
rd <- function(f) readLines(qc_data_path(f), warn = FALSE)
csv <- function(f) utils::read.csv(f, na.strings = c(".", "", "NA"), check.names = FALSE, stringsAsFactors = FALSE)
same_df <- function(a, b) { a <- as.data.frame(a); b <- as.data.frame(b); rownames(a) <- rownames(b) <- NULL
  if (!identical(names(a), names(b)) || nrow(a) != nrow(b)) return(1)
  d <- vapply(names(a), function(k) { x <- suppressWarnings(as.numeric(a[[k]])); y <- suppressWarnings(as.numeric(b[[k]]))
    if (!identical(is.na(x), is.na(y))) return(1); w <- !is.na(x); if (!any(w)) 0 else max(abs(x[w] - y[w]) / pmax(abs(y[w]), 1e-12)) }, 0); max(d) }

# ---- 1. NONMEM -> RsNLME (the start of step 3), as nm_import_route does it
cl <- rd("nm65_run1.ctl")
t2 <- tr_nm2pml(cl, "run1")
dnm <- tr_read_nm(qc_data_path("nm65_data.csv"), t2$input)
dc <- tr_nm_dose_cmts(dnm, t2$input)
t2 <- tr_nm2pml(cl, "run1", dose_cmts = dc)
qc_expect_text("run1 PML (nm2pml)", nodate(t2$pml))
qc_expect_text("run1 translation report", c(t2$report, "", t2$est$estargs))
qc_expect("run1 dosing map, dose compartments", list(dose_cmts = dc, map_cmt = t2$dose_map$cmt, map_term = t2$dose_map$term, obs = t2$obs_map$name))
qc_truth("case 65: PML = A_run1.mdl (date aside)", same_txt(t2$pml, rd("nm65_A_run1.mdl")), 0, 0)
qc_truth("case 65: report = I-01 only, as A_run1 report", same_txt(t2$report, rd("nm65_A_run1_translation_report.txt")[1:2]), 0, 0)
qc_truth("case 65: estimation FOCE-ELS, Sandwich", as.numeric(t2$est$method == "FOCE-ELS" && t2$est$stdErr == "Sandwich"), 1, 0)
bd <- tr_data_nm2rs(dnm, t2)
qc_expect("run1 RsNLME dataset", bd$data)
qc_truth("case 65: RsNLME dataset = A_run1_rsnlme.csv", same_df(bd$data, csv(qc_data_path("nm65_A_run1_rsnlme.csv"))), 0, 0)
# hand check: the doses go to Aa (CMT 1, EVID 1), the observations to CObs; numbers of rows of each kind
nd0 <- dnm; qc_truth("hand: doses (EVID 1) = non-missing Aa", sum(!is.na(bd$data$Aa)), sum(nd0$EVID == 1), 0)
qc_truth("hand: observations (EVID 0, MDV 0) = non-missing CObs", sum(!is.na(bd$data$CObs)), sum(nd0$EVID == 0 & nd0$MDV == 0), 0)

# ---- 2. features with no RsNLME equivalent: the E codes
t22 <- tr_nm2pml(rd("nm65_run2_not_in_rsnlme.ctl"), "run2")
qc_expect_text("run2 translation report (E codes)", t22$report)
qc_truth("case 65: run2 report = A_run2_translation_report.txt", same_txt(t22$report, rd("nm65_A_run2_translation_report.txt")), 0, 0)
qc_truth("case 65: E codes 01 02 03 04 09", as.numeric(identical(sort(grep("^E-", t22$messages$code, value = TRUE)), paste0("E-RSNLME-0", c(1, 2, 3, 4, 9)))), 1, 0)

# ---- 3. RsNLME -> NONMEM (the end of step 3) with the initial values
t3 <- tr_pml2nm(t2$pml, est = tr_parse_estargs(t2$est$estargs), data_file = "A_run1_nonmem.csv")
qc_expect_text("run1 back to NONMEM (pml2nm)", nodate(t3$ctl))
qc_truth("case 65: control stream = A_run1_back.ctl (date aside)", same_txt(t3$ctl, rd("nm65_A_run1_back.ctl")), 0, 0)
mp <- c(id = "ID", time = "TIME", Aa = "Aa", CObs = "CObs", WT = "WT", MDV = "MDV")
nd <- tr_data_rs2nm(bd$data, t3, mp)
qc_expect("run1 NONMEM dataset (rs2nm)", nd$data)
qc_truth("case 65: NONMEM dataset = A_run1_nonmem.csv", same_df(nd$data, csv(qc_data_path("nm65_A_run1_nonmem.csv"))), 0, 0)

# ---- 4. the final estimates of a fit into the PML (tr_pml_set_final), then to NONMEM: the control stream of case 67
fd <- qc_tmp("fit"); fin <- rd("nm67_A_final_run1.mmdl")
num_of <- function(p) as.numeric(sub(".*c\\(\\s*[^,]*,\\s*([0-9.eE+-]+).*", "\\1", grep(paste0("fixef\\(", p, "(\\(freeze\\))? ="), fin, value = TRUE)))
th <- data.frame(Parameter = c("tvCL", "tvV", "tvKA", "tvCL_WT", "tvCMultStdev", "CEps"),
                 Estimate = c(num_of("tvCL"), num_of("tvV"), num_of("tvKA"), num_of("tvCL_WT"), num_of("tvCMultStdev"),
                              as.numeric(sub(".*CEps = ([0-9.]+).*", "\\1", grep("error\\(CEps", fin, value = TRUE)))))
om_d <- as.numeric(strsplit(sub(".*= c\\(([^)]*)\\).*", "\\1", grep("ranef\\(", fin, value = TRUE)), ",")[[1]])
om <- data.frame(Scenario = "", Label = c("Omega", "nCL", "nV", "nKA"), nCL = c("", om_d[1], "", ""), nV = c("", 0, om_d[2], ""), nKA = c("", 0, 0, om_d[3]))
utils::write.csv(th, file.path(fd, "theta.csv"), row.names = FALSE); utils::write.csv(om, file.path(fd, "omega.csv"), row.names = FALSE)
pf <- tr_pml_set_final(rd("nm65_A_run1.mdl"), fd)
qc_expect_text("run1 PML with the final estimates", nodate(pf))
t3f <- tr_pml2nm(pf, est = tr_parse_estargs(tr_mmdl_section(fin, "ESTARGS")), data_file = "drawn_run1_nonmem.csv")
qc_truth("case 67: final estimates -> control stream = A_run1_back.ctl of 67", same_txt(t3f$ctl, rd("nm67_A_run1_back_final.ctl")), 0, 0)

# ---- 5. the two step 3 routes, with scripted answers to their questions (files written in a temporary folder)
ans <- NULL; asked <- character(0)
ask_yn <- function(question, default = TRUE) { asked <<- c(asked, question); a <- ans[[1]]; ans <<- ans[-1]; if (is.null(a)) default else a }
ask_file <- function(question, ...) { asked <<- c(asked, question); a <- ans[[1]]; ans <<- ans[-1]; a }
hr <- function(title) invisible(NULL)
w <- qc_tmp("routes"); invisible(file.copy(qc_data_path("nm65_run1.ctl"), file.path(w, "run1.ctl"), overwrite = TRUE))
invisible(file.copy(qc_data_path("nm65_data.csv"), file.path(w, "data.csv"), overwrite = TRUE))
ans <- list(TRUE, file.path(w, "run1.ctl"), TRUE, TRUE)    # a control stream? yes; which; translate the dataset? yes; use $DATA? yes
r1 <- NULL; invisible(capture.output(r1 <- nm_import_route()))
od <- file.path(w, "run1_RsNLME")
qc_truth("import route: run1.mdl = A_run1.mdl", same_txt(readLines(file.path(od, "run1.mdl")), rd("nm65_A_run1.mdl")), 0, 0)
qc_truth("import route: run1_rsnlme.csv = A_run1_rsnlme.csv", same_df(csv(file.path(od, "run1_rsnlme.csv")), csv(qc_data_path("nm65_A_run1_rsnlme.csv"))), 0, 0)
qc_expect_text("import route: report file", readLines(file.path(od, "run1_translation_report.txt")))
qc_expect("import route: estimation settings returned", r1$est)
mp_rds <- readRDS(file.path(od, "run1_rsnlme_mapping.rds"))
qc_expect("import route: mapping written", list(id = mp_rds$id_col, time = mp_rds$time_col, mdv = mp_rds$mdv_col, resp = mp_rds$responses[[1]]$name, dose = mp_rds$dosing[[1]]$dosepoint))
# end route on the final model of case 67 (no fit folder next to it: the model already holds the final estimates)
invisible(file.copy(qc_data_path("nm67_A_final_run1.mmdl"), file.path(od, "drawn_run1.mmdl"), overwrite = TRUE))
ans <- list(TRUE, TRUE, TRUE)                              # translate the model? yes; this .mmdl? yes; the dataset? yes
r2 <- NULL; invisible(capture.output(r2 <- nm_export_route(file.path(od, "drawn_run1.mmdl"))))
qc_truth("export route: drawn_run1.ctl = A_run1_back.ctl of 67", same_txt(readLines(file.path(od, "NONMEM", "drawn_run1.ctl")), rd("nm67_A_run1_back_final.ctl")), 0, 0)
qc_truth("export route: NONMEM dataset = A_run1_nonmem.csv", same_df(csv(file.path(od, "NONMEM", "drawn_run1_nonmem.csv")), csv(qc_data_path("nm65_A_run1_nonmem.csv"))), 0, 0)
qc_expect_text("questions asked by the routes", asked)
qc_end()