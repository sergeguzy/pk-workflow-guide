# CHECK 27 - Submission package (QC step script 27_submission_package.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ = stored fits of a SIMULATED study: the base model (2 compartments, linear + MM) and
#       the final covariate model (fitmodel_scm_f04_ClWT_01), each with the engine's own copy of the data it read
#       (data1.txt), and the dataset rsnlme_dataset.csv. Copied to a temporary project; the package is written to a
#       temporary folder. No fit is run (the package copies and describes the runs).
# Proves: the package is built in the eCTD layout (m5/datasets/<stem>/analysis/legacy/...); the SAS XPORT dataset read
#         back independently with haven equals the source csv value by value; the model files in the package keep the
#         model code of the runs line for line (checked by hand) with only ## DATA / ## MAP / ## Author rewritten; the
#         records each packaged model reads (doses, observations, covariates through its ## MAP) equal the records the
#         run read -> check-report.csv says pass for both models; the MD5 of the source dataset written in the
#         data definition equals tools::md5sum computed here; names follow the XPORT rules (by hand).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("27_submission_package", "submission package of 2 stored fits: XPORT round trip, model code and records checked by hand")
qc_step("26_report.R")
qc_step("27_submission_package.R")
# helpers by hand
qc_truth("hand: stem of rsnlme_dataset.csv = 'rsnlmeda'; '2024 data.csv' -> 'a2024dat'",
         as.numeric(c(psub_stem("x/rsnlme_dataset.csv") == "rsnlmeda", psub_stem("2024 data.csv") == "a2024dat")), c(1, 1), 0)
qc_truth("hand: XPORT names: upper case, 8 characters, start with a letter, unique",
         as.numeric(identical(unname(psub_xpt_names(c("id", "Body weight", "1st", "ID"))), c("ID", "BODYWEIG", "V1ST", "ID2"))), 1, 0)
qc_truth("hand: map pairs of a ## MAP block over 2 lines, labels in brackets removed",
         as.numeric(identical(psub_map_pairs(c("##MAP  id=ID time=TIME", "   SEX=SEX(male=0, female=1) CObs = DV", "##MODEL")), c(id = "ID", time = "TIME", SEX = "SEX", CObs = "DV"))), 1, 0)
qc_expect("column information of a mixed column", psub_col_info(c("1", ".", "", "3.5", NA), "x"))
# project: base + final fit, dataset
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
root <- qc_tmp("project"); md <- file.path(root, "models"); dir.create(md)
runs <- c("fitmodel_rsnlme_dataset_2cmt_lin_mm_01", "fitmodel_scm_f04_ClWT_01")
for (k in seq_along(runs)) { dir.create(file.path(md, runs[k])); file.copy(list.files(file.path(P, runs[k]), full.names = TRUE), file.path(md, runs[k]))
  Sys.setFileTime(file.path(md, runs[k], "Overall.csv"), as.POSIXct("2026-12-01 09:00:00", tz = "UTC") + 3600 * k) }
file.copy(file.path(P, "rsnlme_dataset.csv"), md)
fits <- pkr_scan(root); tab <- pkr_table(fits)
tab$Include <- TRUE; tab$Role <- c("Base", "Final")
out <- qc_tmp("package")
res <- suppressMessages(psub_build(fits, tab, meta = list(author = "consultant", drug = "Drug X", study = "SIM-001", sponsor = "the sponsor"), out))
leg <- file.path(out, "m5", "datasets", "rsnlmeda", "analysis", "legacy")
qc_expect_text("files of the package", sort(list.files(out, recursive = TRUE)))
ck <- utils::read.csv(file.path(out, "check-report.csv"), stringsAsFactors = FALSE)
qc_expect("check-report.csv", ck)
qc_truth("check-report: both models pass (same model code, same records, XPORT identical)", as.numeric(c(nrow(ck) == 2, all(ck$pass), all(ck$model_code_identical), all(ck$data_identical))), c(1, 1, 1, 1), 0)
# independent: read the XPORT with haven and compare with the csv
src <- utils::read.csv(file.path(md, "rsnlme_dataset.csv"), stringsAsFactors = FALSE)
x <- as.data.frame(haven::read_xpt(file.path(leg, "datasets", "rsnlmeda.xpt")))
hv <- lapply(src, function(v) if (is.character(v)) { v[is.na(v)] <- ""; trimws(v) } else as.numeric(v))   # text: missing = "" in XPORT
qc_truth("independent: XPORT read with haven = source csv (names = first 8 characters upper case, every value)",
         as.numeric(c(identical(names(x), substr(toupper(names(src)), 1, 8)),
         isTRUE(all.equal(lapply(x, function(v) { attributes(v) <- NULL; v }), unname(hv), check.attributes = FALSE)))), c(1, 1), 0)
# model files: model code unchanged; DATA, MAP, Author rewritten
for (k in seq_along(runs)) { m <- fits[[k]]$name
  pk <- readLines(file.path(leg, "programs", paste0(m, "-mmdl.txt"))); og <- readLines(file.path(md, runs[k], "fitted_model.mmdl"))
  blk <- function(l) { a <- which(l == "##MODEL"); b <- grep("^##", l); e <- b[b > a][1]; z <- trimws(l[(a + 1):(e - 1)]); z[nzchar(z)] }
  qc_truth(sprintf("hand: model code of %s in the package = the run (%d lines)", m, length(blk(og))), as.numeric(identical(blk(pk), blk(og))), 1, 0)
  qc_truth(sprintf("hand: %s: ## DATA rsnlmeda.csv, ## Author consultant, same lines otherwise", m),
           as.numeric(c("## DATA rsnlmeda.csv" %in% pk, "## Author: consultant" %in% pk, length(pk) == length(og))), c(1, 1, 1), 0) }
qc_expect_text("package model file of the final model", readLines(file.path(leg, "programs", "scm_f04_ClWT-mmdl.txt")))
qc_expect_text("driver program", readLines(file.path(leg, "programs", "rsnlmeda-run.r")))
# records read by the final model through its map, from the package dataset vs from the run's data1.txt (hand count)
rec <- psub_records(psub_read_xpt(file.path(leg, "datasets", "rsnlmeda.xpt")), readLines(file.path(leg, "programs", "scm_f04_ClWT-mmdl.txt")))
qc_truth("hand: records read by the final model: doses Aa / A1, observations CObs, covariates MDV, SEX, WT",
         as.numeric(identical(names(rec), c("covariate MDV", "covariate SEX", "covariate WT", "dose A1", "dose Aa", "observation CObs"))), 1, 0, note = paste(names(rec), collapse = ", "))
qc_truth("hand: number of observation records = rows with PK in the csv; doses = rows with A1 / Aa > 0",
         c(nrow(rec[["observation CObs"]]), nrow(rec[["dose A1"]]) + nrow(rec[["dose Aa"]])),
         c(nrow(unique(src[!is.na(src$PK), c("ID", "TIME", "PK")])), sum(!is.na(src$A1) & src$A1 != 0) + sum(!is.na(src$Aa) & src$Aa != 0)), 0)
# MD5 of the source in the data definition
md5 <- unname(tools::md5sum(file.path(md, "rsnlme_dataset.csv")))
h <- paste(readLines(file.path(leg, "datasets", "define.html"), warn = FALSE), collapse = " ")
qc_truth("hand: MD5 of the source dataset (tools::md5sum) is the one written in the data definition", as.numeric(grepl(md5, h, fixed = TRUE)), 1, 0)
qc_truth("psub_md5 = tools::md5sum; no file -> ''", as.numeric(c(psub_md5(file.path(md, "rsnlme_dataset.csv")) == md5, psub_md5(file.path(md, "none.csv")) == "")), c(1, 1), 0)
qc_end()