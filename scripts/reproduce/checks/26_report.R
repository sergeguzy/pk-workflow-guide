# CHECK 26 - Report (QC step script 26_report.R)
# Data: data/fits_sim_2cmt_mm_sexwt/ = the stored results of a full step-3 run on a SIMULATED study: 3 structural fits
#       (1 compartment, 2 compartments, 2 compartments linear + Michaelis-Menten), the 24 fits of the covariate search
#       and its scm_log.csv. Copied to a temporary project folder; the fit dates are set in the order the run made them
#       (the report orders the fits by date). No fit is run; no Word / HTML report is rendered (only its tables).
# Proves: every fit folder is found and read (-2LL, AIC, nParm, thetas, omega, shrinkage) - compared with Overall.csv /
#         omega.csv read by hand; the model development table: newest fit of each model included, covariate-search fits
#         left to their own table, reference = the nested earlier run, dOFV / df / p = pchisq by hand, decisions;
#         the final model named by step 3 (README_FINAL.txt) becomes "Final" and the run before it without covariates
#         "Base"; covariate effects named in words (dCldWT -> "WT on Cl"); the audit of the covariate search finds
#         every -2LL of the log in its fit folder and every p-value equal to pchisq, and flags the two candidates whose
#         -2LL did not move (Ka-WT in forward steps 4 and 5, dOFV 0).
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("26_report", "fit scan, model development table and SCM audit of a stored simulated run (LRT by hand)")
qc_step("26_report.R")
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
root <- qc_tmp("project"); md <- file.path(root, "models"); dir.create(md)
lg0 <- utils::read.csv(file.path(P, "scm_log.csv"), stringsAsFactors = FALSE)
order_run <- c("fitmodel_rsnlme_dataset_1cmt_01", "fitmodel_rsnlme_dataset_2cmt_01", "fitmodel_rsnlme_dataset_2cmt_lin_mm_01", lg0$Fit)
t0 <- as.POSIXct("2026-12-01 09:00:00", tz = "UTC")
for (k in seq_along(order_run)) { f <- order_run[k]; dir.create(file.path(md, f))
  file.copy(list.files(file.path(P, f), full.names = TRUE), file.path(md, f))
  Sys.setFileTime(file.path(md, f, "Overall.csv"), t0 + 600 * k) }
file.copy(file.path(P, c("scm_log.csv", "rsnlme_dataset.csv")), md)
fits <- pkr_scan(root)
qc_truth("27 fits found, in the order of the run", as.numeric(c(length(fits) == 27, identical(vapply(fits, function(f) basename(f$dir), ""), order_run))), c(1, 1), 0)
f3 <- fits[[3]]; ov <- utils::read.csv(file.path(md, order_run[3], "Overall.csv"), check.names = FALSE)
qc_truth("hand: -2LL, AIC, BIC, nParm, RetCode of the linear + MM fit = Overall.csv", c(f3$ofv, f3$aic, f3$bic, f3$npar, f3$ret), c(ov[["-2LL"]], ov$AIC, ov$BIC, ov$nParm, ov$RetCode), 1e-12)
qc_truth("hand: omega variances and shrinkage = omega.csv", c(f3$omega$var, f3$omega$shr),
         c(0.131566814421394, 0.212554458723472, 0.158452217256156, 0.0617860723705066, 0.04423223947207, 0.379734530388967), 1e-12)
qc_expect("thetas of the linear + MM fit (Estimate, SE, RSE)", f3$theta)
qc_truth("name, mapping and data of the fit read from its .mmdl", as.numeric(c(f3$name == "rsnlme_dataset_2cmt_lin_mm", f3$P$map[["CObs"]] == "PK", basename(f3$data) == "rsnlme_dataset.csv")), c(1, 1, 1), 0)
f24 <- fits[[which(order_run == "fitmodel_scm_f04_ClWT_01")]]
qc_truth("covariate effects in words: dVdWT -> WT on V, dCldSEX -> SEX on Cl ...",
         as.numeric(identical(unname(pkr_effects(f24)[c("dVdWT", "dVdSEX", "dCldSEX", "dCldWT")]), c("WT on V", "SEX on V", "SEX on Cl", "WT on Cl"))), 1, 0)
qc_truth("effect label with a level: dCldRACE2 -> 'RACE (=2) on Cl'", as.numeric(identical(pkr_eff_label("dCldRACE2", c("RACE", "WT")), "RACE (=2) on Cl")), 1, 0)
# model development table
tab <- pkr_table(fits)
keep <- c("Run", "Include", "Model", "Fit", "Reference", "Change", "NPar", "OFV", "dOFV", "df", "p", "AIC", "BIC", "RetCode", "Decision", "Role")
qc_expect("model development table (without the date)", tab[, keep])
inc <- which(tab$Include)
qc_truth("included = the 3 structural fits (covariate-search fits have their own table)", inc, 1:3, 0)
qc_truth("references: run 2 <- run 1, run 3 <- run 2 (nested)", tab$Reference[2:3], c(1, 2), 0)
qc_truth("hand: dOFV 1 -> 2 and 2 -> 3 from Overall.csv", tab$dOFV[2:3], c(-3625.36582 - -1018.66258, -4136.79732 - -3625.36582), 1e-9)
qc_truth("hand: df = extra parameters (2, 2)", tab$df[2:3], c(2, 2), 0)
qc_truth("hand: p = pchisq(-dOFV, df, upper tail) (run 2: below the smallest double -> 0)", tab$p[2:3], stats::pchisq(-tab$dOFV[2:3], 2, lower.tail = FALSE), 1e-10)
qc_truth("roles: last included = Final (no covariates -> no Base)", as.numeric(identical(tab$Role[1:3], c("", "", "Final"))), 1, 0)
# the final model of step 3 (README_FINAL.txt in a FINAL_MODEL folder) -> Final; Base = the linear + MM fit
i24 <- which(order_run == "fitmodel_scm_f04_ClWT_01")
# step 3 (11_covariate_search.R) writes README_FINAL.txt in FINAL_COVARIATE_MODEL/: the report reads it (fixed 2026-12-21; before, only FINAL_MODEL* was read)
dir.create(file.path(md, "FINAL_COVARIATE_MODEL")); writeLines(c("FINAL MODEL", paste("  from the fit folder :", f24$dir)), file.path(md, "FINAL_COVARIATE_MODEL", "README_FINAL.txt"))
qc_truth("README_FINAL.txt in FINAL_COVARIATE_MODEL/ names the final fit", as.numeric(identical(pkr_step3_final(root), normalizePath(f24$dir, winslash = "/", mustWork = FALSE))), 1, 0)
tab2 <- pkr_mark_step3_final(tab, fits, root)
qc_truth("README_FINAL.txt in FINAL_MODEL*/ -> that fit Final and included; the linear + MM fit -> Base",
         as.numeric(c(tab2$Role[i24] == "Final", tab2$Include[i24], tab2$Role[3] == "Base")), c(1, 1, 1), 0)
qc_expect("model development table with the step-3 final model", tab2[tab2$Include, keep])
# audit of the covariate search
S <- pkr_scm_logs(root)
qc_truth("one scm_log.csv found", length(S), 1, 0)
A <- pkr_scm_audit(S[[1]])
qc_expect("SCM audit: checks", A$checks)
qc_expect("SCM audit: rows with a finding", A$rows)
res <- stats::setNames(A$checks$Result, A$checks$Check)
qc_truth("audit: -2LL of all 24 rows traced to their fit folders; p-values = pchisq; chain unbroken; decisions follow 0.05 / 0.01",
         as.numeric(res[c("Every -2LL in the log is the one in its fit folder", "Every p-value matches its drop in -2LL and its df", "The chain of steps is unbroken",
                          "Every decision follows the stated criterion (forward p < 0.05, backward p > 0.01)")] == "pass"), c(1, 1, 1, 1), 0)
qc_truth("hand: the 2 rows with dOFV = 0 (Ka-WT, forward 4 and 5) are flagged 'look'", as.numeric(c(res[["Every candidate changed the -2LL"]] == "look",
         identical(paste(A$rows$Relation, A$rows$Step)[grepl("did not move", A$rows$Finding)], c("Ka-WT 4", "Ka-WT 5")))), c(1, 1), 0)
qc_truth("hand: kept relations = forward selected minus backward removed", as.numeric(identical(A$kept, lg0$Relation[lg0$Direction == "forward" & lg0$Selected])), 1, 0)
qc_end()