# CHECK 12 - Visual predictive check (QC step script 12_vpc.R)
# Data: (1) a small SIMULATED categorical / count study made here (24 subjects in 2 dose groups, 4 times, response 0 / 1 / 2
#       and a count; 50 simulated replicates drawn with known probabilities) in the form the engine writes
#       (predcheck0_cat.csv rows + predout.csv rows); (2) data/fits_sim_2cmt_mm_sexwt/rsnlme_dataset.csv (simulated PK study)
#       and its stored fitted model, for the strata and the model-type rules. The NLME engine simulation (fm_vpc) needs a
#       fit and is not run; its summary functions are.
# Proves: the categorical VPC (fraction of observations in each level per stratum and time bin, 5 / 50 / 95 % of the
#         replicates) and the count VPC (mean count, fraction of zeros) are computed as stated: one cell is recomputed by
#         hand (quantile of the per-replicate fractions / means); the matching of engine rows to dataset rows works when
#         the engine clock is shifted; the strata candidates, the VPC folder name, the model types (Markov / multi / count)
#         and the declaration of strata as categorical covariates follow their rules.
.d <- Sys.getenv("QC_REPRO_DIR"); if (!nzchar(.d)) .d <- dirname(dirname(normalizePath(sys.frame(1)$ofile, winslash = "/")))
source(file.path(.d, "qc_framework.R"))
qc_begin("12_vpc", "categorical / count VPC statistics on a small simulated set (one cell by hand), strata and model-type rules")
for (s in c("00_shared_questions_and_files.R", "02_column_mapping.R", "03_exploratory_data_analysis.R", "06_structural_model.R", "19_nonmem_translation.R")) qc_step(s)
qc_step("12_vpc.R")
grDevices::pdf(NULL)
# 1. a small simulated study: 24 subjects (DOSE 10 / 50), times 1, 2, 4, 8; P(level) depends on dose and time
ids <- 1:24; tms <- c(1, 2, 4, 8)
sdat <- data.frame(ID = rep(ids, each = 5), TIME = rep(c(0, tms), 24), DOSE = rep(rep(c(10, 50), each = 12), each = 5))
o <- sdat[sdat$TIME > 0, ]
pr <- function(dose, t) { a <- 0.2 + 0.4 * (dose == 50) * t / 8; c(1 - a, a * 0.6, a * 0.4) }
draw <- function(dd) vapply(seq_len(nrow(dd)), function(i) sample(0:2, 1, prob = pr(dd$DOSE[i], dd$TIME[i])), 0L)
R <- 50L
oc <- data.frame(ObsName = "Resp", ID5 = o$ID, IVAR = o$TIME, DV = draw(o))
sim <- data.frame(REPLICATE = rep(seq_len(R), each = nrow(o)), OBSNAME = "Resp", DV = unlist(lapply(seq_len(R), function(r) draw(o))))
vd <- qc_tmp("vpc")
fm_vpc_cat(oc, sim, sdat, "ID", "TIME", "DOSE", vd, label = "QC", nrep = R)
st <- utils::read.csv(file.path(vd, "vpc_categorical_stats_Resp.csv"), stringsAsFactors = FALSE)
qc_expect("categorical VPC statistics", st)
# hand: DOSE = 50, time 8, level 2
k <- o$DOSE == 50 & o$TIME == 8
obs_h <- mean(oc$DV[k] == 2)
fr <- vapply(seq_len(R), function(r) mean(sim$DV[sim$REPLICATE == r][k] == 2), 0)
row <- st[st$stratum == "DOSE = 50" & st$time == 8 & st$code == 2, ]
qc_truth("hand: observed fraction in level 2 (DOSE 50, time 8)", row$observed, obs_h, 1e-12)
qc_truth("hand: 5 / 50 / 95 % of the 50 simulated fractions (quantile type 7)", c(row$sim_p05, row$sim_median, row$sim_p95),
         stats::quantile(fr, c(0.05, 0.5, 0.95), names = FALSE), 1e-12)
qc_truth("fractions of the 3 levels add up to 1 in every cell", tapply(st$observed, paste(st$stratum, st$time), sum), rep(1, 8), 1e-12)
qc_truth("number of observations per cell = 12 subjects", st$n_obs, rep(12, nrow(st)), 0)
# count VPC: Poisson counts, mean 1 + DOSE / 25
cnt <- function(dd) stats::rpois(nrow(dd), 1 + dd$DOSE / 25 * dd$TIME / 8)
oc2 <- data.frame(ObsName = "N", ID5 = o$ID, IVAR = o$TIME, DV = cnt(o))
sim2 <- data.frame(REPLICATE = rep(seq_len(R), each = nrow(o)), OBSNAME = "N", DV = unlist(lapply(seq_len(R), function(r) cnt(o))))
fm_vpc_count(oc2, sim2, sdat, "ID", "TIME", "DOSE", vd, label = "QC", nrep = R)
st2 <- utils::read.csv(file.path(vd, "vpc_count_stats_N.csv"), stringsAsFactors = FALSE)
qc_expect("count VPC statistics", st2)
k <- o$DOSE == 10 & o$TIME == 2
mh <- vapply(seq_len(R), function(r) mean(sim2$DV[sim2$REPLICATE == r][k]), 0)
zh <- vapply(seq_len(R), function(r) mean(sim2$DV[sim2$REPLICATE == r][k] == 0), 0)
r1 <- st2[st2$stratum == "DOSE = 10" & st2$time == 2, ]
qc_truth("hand: observed mean count and fraction of zeros (DOSE 10, time 2)", r1$observed, c(mean(oc2$DV[k]), mean(oc2$DV[k] == 0)), 1e-12)
qc_truth("hand: 5 / 50 / 95 % of the simulated mean counts", unlist(r1[r1$statistic == "mean count", c("sim_p05", "sim_median", "sim_p95")]),
         stats::quantile(mh, c(0.05, 0.5, 0.95), names = FALSE), 1e-12)
qc_truth("hand: 5 / 50 / 95 % of the simulated fractions of zeros", unlist(r1[r1$statistic == "fraction of zeros", c("sim_p05", "sim_median", "sim_p95")]),
         stats::quantile(zh, c(0.05, 0.5, 0.95), names = FALSE), 1e-12)
qc_expect_text("VPC files written", sort(list.files(vd)))

# 2. engine rows -> dataset rows (subject 3: engine clock shifted by +1 because of a record at time -1)
sd2 <- rbind(data.frame(ID = 3, TIME = -1, DOSE = 10), sdat)
iv <- o$TIME; iv[o$ID == 3] <- iv[o$ID == 3] + 1
fr2 <- fm_vpc_rows(o$ID, iv, sd2, "ID", "TIME")
qc_truth("hand: every engine row found, times back on the dataset clock", c(sum(is.na(fr2$mi)), fr2$t), c(0, o$TIME), 0)
qc_truth("hand: subject 3 matched to its own rows", sd2$ID[fr2$mi[o$ID == 3]], rep(3, 4), 0)

# 3. strata candidates and folder name on the simulated PK study
P <- qc_data_path("fits_sim_2cmt_mm_sexwt")
pk <- utils::read.csv(file.path(P, "rsnlme_dataset.csv"), check.names = FALSE, stringsAsFactors = FALSE)
cs <- fm_cats_of(pk, "ID", excl = c("Aa", "A1", "PK"))
qc_expect("VPC strata candidates of the PK study", cs)
qc_truth("strata candidates = DOSE, ROUTE, SEX (2..12 levels, one value per subject; not WT / AGE)",
         as.numeric(identical(sort(cs$name), c("DOSE", "ROUTE", "SEX"))), 1, 0)
qc_truth("VPC folder: VPC_<fit>_by_<strata> next to the fit", as.numeric(identical(basename(fm_vpc_dir(file.path(vd, "fitmodel_x_01"), c("DOSE", "SEX"))), "VPC_fitmodel_x_01_by_DOSE_SEX")), 1, 0)
# 4. model types read from the model text
mk <- function(name, body) { f <- file.path(vd, name); writeLines(c("##MODEL", "test(){", body, "}"), f); f }
f_multi <- mk("m_multi.mmdl", c("\tmulti(Y, ilogit, -A, -B)", "\tstparm(A = tvA)"))
f_ll <- mk("m_llcat.mmdl", "\tLL(Y, log((Y == 0) * p0 + (Y == 1) * p1 + (Y == 2) * p2))")
f_cnt <- mk("m_count.mmdl", c("\tcount(N, lambda)", "\tLL(M, lpois(mu, M))"))
f_pk <- file.path(P, "fitmodel_rsnlme_dataset_2cmt_lin_mm_01", "fitted_model.mmdl")
qc_truth("multi() and LL with (Y == 0), (Y == 1) are categorical; the PK model is not",
         as.numeric(c(fm_is_multi(f_multi), fm_is_multi(f_ll), fm_is_multi(f_pk), fm_is_markov(f_pk))), c(1, 1, 0, 0), 0)
qc_truth("count responses: count(N) and LL(M, lpois)", as.numeric(identical(fm_count_obs(list(fit_dir = vd, mmdl = f_cnt)), c("N", "M"))), 1, 0)
# 5. strata declared as categorical covariates in a copy of the model
file.copy(f_pk, file.path(vd, "pk.mmdl"))
fa <- fm_add_catcovs(file.path(vd, "pk.mmdl"), NULL, "SEX")
mm <- readLines(fa[["mmdl"]])
qc_expect_text("model with the stratum SEX declared", mm)
qc_truth("covariate(SEX()) added and ##MAP ... SEX=SEX", as.numeric(c(any(grepl("^\tcovariate\\(SEX\\(\\)\\)", mm)), grepl("SEX=SEX$", grep("^##MAP", mm, value = TRUE)))), c(1, 1), 0)
cc <- fm_model_catcovs(list(fit_dir = vd, mmdl = fa[["mmdl"]]))
qc_truth("the declared categorical covariate is found again (term SEX, column SEX)", as.numeric(identical(paste(cc$term, cc$column), "SEX SEX")), 1, 0)
invisible(grDevices::dev.off())
qc_end()