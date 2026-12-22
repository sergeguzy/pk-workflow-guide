# CHECK 13 - Final model folder (QC step script 13_final_model.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ = the stored fit of the final base model of a SIMULATED study (2 compartments, linear +
#       Michaelis-Menten elimination, 100 subjects) and the dataset; reference_outputs/FINAL_MODEL_*.csv = the tables the
#       ORIGINAL run wrote in its FINAL_MODEL folder. No fit, profile, simulation or VPC is run (answered No).
# Proves: the final questions (parameter table: Yes by default; likelihood profile, simulation: No by default; VPC:
#         answered No here because it needs the engine) are asked in this order; the final folder gets the parameter table
#         identical to the one of the original run (independent), the csv results of the fit copied byte for byte (md5 of
#         copy = md5 of source, computed by tools::md5sum), the GOF / VPC pictures and statistics only (no other files),
#         and README_FINAL.txt naming the fit folder.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("13_final_model", "final questions and final folder of a stored fit (copies checked by md5, table against the original run)")
for (s in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R",
            "07_parameter_settings.R", "08_run_fit.R", "10_results_and_model_comparison.R", "12_vpc.R", "15_likelihood_profile.R",
            "16_nonparametric.R", "17_simulation.R")) qc_step(s)
qc_step("13_final_model.R")
.qa <- character(0); .qasked <- character(0)
.read_line <- function(prompt) { .qasked <<- c(.qasked, prompt); if (length(.qa)) { a <- .qa[1]; .qa <<- .qa[-1]; a } else "" }
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
w <- qc_tmp("final"); fd <- file.path(w, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01"); dir.create(fd, showWarnings = FALSE)
file.copy(list.files(file.path(P, basename(fd)), full.names = TRUE), fd, overwrite = TRUE)
# a GOF folder and a VPC folder with the kinds of files the app writes (pictures, statistics) and one file that must NOT be copied
gd <- file.path(w, "GOF_x"); vd <- file.path(w, "VPC_x"); dir.create(gd); dir.create(vd)
writeLines("png", file.path(gd, "DV_vs_PRED.png")); writeLines("pdf", file.path(gd, "GOF_all.pdf")); writeLines("no", file.path(gd, "notes.txt"))
writeLines("png", file.path(vd, "VPC_CObs.png")); writeLines("a,b", file.path(vd, "vpc_stats_CObs.csv")); writeLines("no", file.path(vd, "sim_table.csv"))
sdat <- utils::read.csv(file.path(P, "rsnlme_dataset.csv"), check.names = FALSE, stringsAsFactors = FALSE)
m <- list(fit_dir = fd, gof_dir = gd, vpc_dir = vd)
out <- file.path(w, "FINAL_MODEL"); dir.create(out)     # the app creates it before (it holds the final .mdl / .mmdl)
.qa <- c("", "", "", "n")              # table: Enter (Yes); profile: Enter (No); simulate: Enter (No); VPC: n
m2 <- fm_final_extras(m, sdat, "ID", "TIME", list(cores = 1L), "linear", out, "final model", final_dir = out)
qc_expect_text("final questions, in order", .qasked)
qc_truth("4 questions; answers left: none", c(length(.qasked), length(.qa)), c(4, 0), 0)
qc_expect_text("files of the final folder", sort(list.files(out, recursive = TRUE)))
pt <- utils::read.csv(file.path(out, "final_parameter_estimates.csv"), check.names = FALSE)
ref <- utils::read.csv(file.path(P, "reference_outputs", "FINAL_MODEL_final_parameter_estimates.csv"), check.names = FALSE)
nz <- function(x) { x <- as.matrix(x); x[is.na(x)] <- -999; x }
qc_truth("parameter table = FINAL_MODEL of the original run", nz(pt[, -1]), nz(ref[, -1]), 1e-12)
cp <- list.files(file.path(out, "fit_results"))
qc_truth("hand: md5 of each copied csv = md5 of the fit's csv (tools::md5sum)",
         as.numeric(unname(tools::md5sum(file.path(out, "fit_results", cp))) == unname(tools::md5sum(file.path(fd, cp)))), rep(1, length(cp)), 0)
qc_truth("csv results copied: the 7 that exist of the 8 listed (no posthoc.csv in this fit)", length(cp), 7, 0)
qc_truth("GOF: png + pdf only; VPC: VPC*.png + vpc_*stats*.csv only",
         as.numeric(c(identical(sort(list.files(file.path(out, "GOF"))), c("DV_vs_PRED.png", "GOF_all.pdf")),
                      identical(sort(list.files(file.path(out, "VPC"))), c("VPC_CObs.png", "vpc_stats_CObs.csv")))), c(1, 1), 0)
rd <- readLines(file.path(out, "README_FINAL.txt"))
qc_expect_text("README_FINAL.txt (without the path line)", rd[-length(rd)])
qc_truth("README names the fit folder", as.numeric(grepl("fitmodel_rsnlme_dataset_2cmt_lin_mm_01$", rd[length(rd)])), 1, 0)
qc_truth("result keeps the parameter-table path", as.numeric(identical(normalizePath(m2$par_file), normalizePath(file.path(out, "final_parameter_estimates.csv")))), 1, 0)
qc_end()