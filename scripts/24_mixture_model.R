###############################################################################################
#  QC STEP 24 - Mixture model (sub-populations), EM algorithm in R
#
#  Does:      Fits a PK model with several sub-populations.
#  Input:     Dataset
#  Output:    Estimates, probability of each sub-population for each subject
#  Check:     The simulated example 66 against its true parameters
#
#  Source:    07_mixture/pk_mixture_em.R (copied word for word; do not edit here)
#
#  Functions: .lse, .lse_rows, mix_prepare, .mix_estep, .mix_obj, mix_fit, mix_se,
#             mix_table, mix_report, mix_individual, mix_plots, mix_pml, mix_vpc_sim,
#             mix_vpc_sum, mix_vpc_draw, mix_vpc
###############################################################################################

#>>> QC whole file
###############################################################################
#  pk_mixture_em.R  -  POPULATION MIXTURE model for PK, fitted in pure R (no NLME engine needed)
#
#  What it does: the subjects come from K sub-populations (e.g. poor / extensive metabolisers). Each sub-population
#  has its own typical value of some parameters (e.g. CL); the other typical values, the between-subject variability
#  (omega) and the residual error are shared. This is NONMEM's $MIX (subject-level mixture). RsNLME has no mixture for
#  general models, hence this code.
#
#  Algorithm: Monte-Carlo EM with importance sampling (the family of NONMEM IMP / Phoenix QRPEM; for the mixture:
#  Wang, Schumitzky & D'Argenio 2007).
#    E-step  for each subject i and sub-population k: importance samples of the individual parameters
#            -> L_ik = p(y_i | sub-population k) and the posterior moments of the parameters;
#            tau_ik = p_k L_ik / sum_k p_k L_ik = probability that subject i belongs to sub-population k.
#    M-step  closed form: p_k = mean_i tau_ik; typical values = weighted posterior means; omega = weighted posterior
#            variances; residual error (additive + proportional) = small 2-parameter optimisation.
#  Individual parameters: P_i = exp(mu_k + eta_i), eta_i ~ N(0, diag(omega)).
#  Objective: -2LL = -2 sum_i log sum_k p_k L_ik (importance sampling estimate; final value with more samples).
#  Standard errors: numerical Hessian of the importance-sampling log-likelihood at the estimates.
#
#  Use:  source("07_mixture/pk_mixture_em.R")
#        fit <- mix_fit(data, model = "1cmt_oral", mix = "CL", K = 2)
#        mix_report(fit); mix_plots(fit, "out_folder")
#  data: one row per dose (AMT) or observation (DV), columns ID, TIME, AMT, DV (other names: argument cols).
###############################################################################

# ---- structural models: vectorised over the samples (P = matrix, one row per sample, named columns) ----------
# return a matrix samples x observation times
MIX_MODELS <- list(
  "1cmt_oral" = list(par = c("CL", "V", "KA"), f = function(P, t, doses) {
    CL <- P[, "CL"]; V <- P[, "V"]; KA <- P[, "KA"]; k <- CL / V; out <- matrix(0, nrow(P), length(t))
    for (j in seq_len(nrow(doses))) { dt <- t - doses$TIME[j]; on <- dt > 0; if (!any(on)) next
      a <- doses$AMT[j] * KA / (V * (KA - k)); dk <- abs(KA - k) < 1e-8 * KA
      e1 <- exp(-outer(k, dt[on])); e2 <- exp(-outer(KA, dt[on]))
      add <- a * (e1 - e2)
      if (any(dk)) add[dk, ] <- (doses$AMT[j] / V[dk] * KA[dk]) * outer(rep(1, sum(dk)), dt[on]) * e1[dk, , drop = FALSE]
      out[, on] <- out[, on] + add }
    out }),
  "1cmt_iv" = list(par = c("CL", "V"), f = function(P, t, doses) {
    k <- P[, "CL"] / P[, "V"]; out <- matrix(0, nrow(P), length(t))
    for (j in seq_len(nrow(doses))) { dt <- t - doses$TIME[j]; on <- dt >= 0; if (!any(on)) next
      out[, on] <- out[, on] + (doses$AMT[j] / P[, "V"]) * exp(-outer(k, dt[on])) }
    out }),
  "2cmt_oral" = list(par = c("CL", "V", "Q", "V2", "KA"), f = function(P, t, doses) {
    CL <- P[, "CL"]; V <- P[, "V"]; Q <- P[, "Q"]; V2 <- P[, "V2"]; KA <- P[, "KA"]
    k10 <- CL / V; k12 <- Q / V; k21 <- Q / V2; s <- k10 + k12 + k21; r <- sqrt(pmax(s^2 - 4 * k10 * k21, 0))
    al <- (s + r) / 2; be <- (s - r) / 2; out <- matrix(0, nrow(P), length(t))
    A <- KA / V * (k21 - al) / ((KA - al) * (be - al)); B <- KA / V * (k21 - be) / ((KA - be) * (al - be))
    for (j in seq_len(nrow(doses))) { dt <- t - doses$TIME[j]; on <- dt > 0; if (!any(on)) next
      e <- function(x) exp(-outer(x, dt[on]))
      out[, on] <- out[, on] + doses$AMT[j] * (A * e(al) + B * e(be) - (A + B) * e(KA)) }
    out })
)

# ---- small helpers (base R only) ---------------------------------------------------------------------------
.lse <- function(x) { m <- max(x); if (!is.finite(m)) return(m); m + log(sum(exp(x - m))) }
.lse_rows <- function(X) { m <- apply(X, 1, max); m + log(rowSums(exp(X - m))) }

mix_prepare <- function(data, cols = list(id = "ID", time = "TIME", amt = "AMT", dv = "DV", mdv = "MDV")) {
  g <- function(n) if (!is.null(cols[[n]]) && cols[[n]] %in% names(data)) suppressWarnings(as.numeric(as.character(data[[cols[[n]]]]))) else NULL
  id <- data[[cols$id]]; t <- g("time"); a <- g("amt"); y <- g("dv"); mdv <- g("mdv")
  if (is.null(a)) a <- rep(NA, nrow(data)); if (is.null(mdv)) mdv <- ifelse(is.na(y), 1, 0)
  ids <- unique(id)
  lapply(ids, function(s) { k <- id == s
    dz <- data.frame(TIME = t[k & !is.na(a) & a > 0], AMT = a[k & !is.na(a) & a > 0])
    ob <- k & mdv == 0 & !is.na(y)
    list(id = s, doses = dz, t = t[ob], y = y[ob]) }) }

# ---- one E-step: importance sampling for every subject x sub-population -----------------------------------
# th: list(p, mu (K x d), w (d), sig = c(add, prop)); prop: list per (i,k) of proposal mean m and Cholesky L
.mix_estep <- function(S, th, prop, Z, model, keep = TRUE, df = 5) {
  K <- length(th$p); d <- ncol(th$mu); N <- length(S); fm <- MIX_MODELS[[model]]$f; pn <- colnames(th$mu)
  logL <- matrix(NA_real_, N, K); mom <- vector("list", N)
  for (i in seq_len(N)) { s <- S[[i]]; mom[[i]] <- vector("list", K)
    for (k in seq_len(K)) { pr <- prop[[i]][[k]]; z <- Z[[i]]
      # multivariate t proposal (heavy tails keep the weights bounded): phi = m + L z * sqrt(df / chi2)
      phi <- sweep(z$x %*% t(pr$L), 1, sqrt(df / z$c), `*`); phi <- sweep(phi, 2, pr$m, `+`); colnames(phi) <- pn
      ldq <- -0.5 * (df + d) * log1p(rowSums(((phi - rep(pr$m, each = nrow(phi))) %*% t(solve(pr$L)))^2) / df) - sum(log(diag(pr$L)))
      ldp <- -0.5 * colSums((t(phi) - th$mu[k, ])^2 / th$w) - 0.5 * sum(log(th$w))
      P <- exp(phi); colnames(P) <- pn; f <- fm(P, s$t, s$doses)
      v <- th$sig[1]^2 + (th$sig[2] * f)^2; ll <- -0.5 * rowSums(log(v) + (rep(s$y, each = nrow(f)) - f)^2 / v)
      lw <- ll + ldp - ldq; lw[!is.finite(lw)] <- -Inf
      # constants left out above: -n/2 log(2 pi) (data), -d/2 log(2 pi) (prior), the normalising constant of the t density
      logL[i, k] <- .lse(lw) - log(length(lw)) - 0.5 * length(s$y) * log(2 * pi) - 0.5 * d * log(2 * pi) -
                    (lgamma((df + d) / 2) - lgamma(df / 2) - 0.5 * d * log(df * pi))
      W <- exp(lw - .lse(lw)); m1 <- colSums(phi * W); C <- crossprod(phi * sqrt(W)) - tcrossprod(m1)
      mom[[i]][[k]] <- list(m = m1, m2 = colSums(phi^2 * W), C = C, ess = 1 / sum(W^2),
                            W = if (keep) W else NULL, f = if (keep) f else NULL, phi = if (keep) phi else NULL) } }
  list(logL = logL, mom = mom) }

.mix_obj <- function(logL, p) { X <- sweep(logL, 2, log(p), `+`); -2 * sum(.lse_rows(X)) }

# ---- the fit ---------------------------------------------------------------------------------------------
# mix: the parameters whose typical value differs between the sub-populations; K: number of sub-populations
# init: list(tv = c(CL=, V=, KA=), omega = c(...), sig = c(add, prop), p = ..., mu_mix = matrix K x length(mix) on the natural scale)
# error: "comb", "prop" or "add"
mix_fit <- function(data, model = "1cmt_oral", mix = "CL", K = 2, init = NULL, error = "comb", cols = NULL,
                    n_is = 300, n_final = 3000, max_iter = 300, tol = 1e-4, seed = 1, verbose = TRUE) {
  S <- if (is.list(data) && !is.data.frame(data)) data else if (is.null(cols)) mix_prepare(data) else mix_prepare(data, cols)
  pn <- MIX_MODELS[[model]]$par; d <- length(pn); N <- length(S)
  if (!all(mix %in% pn)) stop("mix must be among ", paste(pn, collapse = ", "))
  set.seed(seed)
  mkZ <- function(M) lapply(seq_len(N), function(i) list(x = matrix(stats::rnorm(M * d), M, d), c = stats::rchisq(M, 5)))
  Z <- mkZ(n_is)
  # starting values: from init, else a naive guess from the data (K = 1 fit first when K > 1)
  if (is.null(init$tv)) init$tv <- stats::setNames(rep(1, d), pn)
  th <- list(p = if (!is.null(init$p)) init$p else rep(1 / K, K),
             mu = matrix(log(init$tv[pn]), K, d, byrow = TRUE, dimnames = list(NULL, pn)),
             w = if (!is.null(init$omega)) init$omega[pn] else stats::setNames(rep(0.2, d), pn),
             sig = if (!is.null(init$sig)) init$sig else c(0.1, 0.2))
  if (error == "prop") th$sig[1] <- 0; if (error == "add") th$sig[2] <- 0
  if (K > 1 && is.null(init$mu_mix)) {      # automatic: fit K = 1 (or init$fit1, a fit with one population), then spread the mixed parameters over the posterior quantiles
    f1 <- init$fit1
    if (is.null(f1)) { if (verbose) cat("Starting values for K =", K, ": a fit with one population first\n")
      f1 <- mix_fit(S, model, mix = mix, K = 1, init = init[setdiff(names(init), "fit1")], error = error, n_is = n_is, n_final = n_is, max_iter = 60, tol = 1e-3, seed = seed, verbose = FALSE) }
    th$mu[] <- rep(f1$theta$mu[1, ], each = K); th$w <- f1$theta$w; th$sig <- f1$theta$sig
    eb <- do.call(rbind, lapply(f1$estep$mom, function(m) m[[1]]$m))
    for (j in mix) th$mu[, j] <- stats::quantile(eb[, j], (seq_len(K) - 0.5) / K)
    th$w[mix] <- th$w[mix] / 2
  } else if (K > 1) th$mu[, mix] <- log(init$mu_mix)
  # proposals: start at the typical values with the omega variance (widened)
  prop <- lapply(seq_len(N), function(i) lapply(seq_len(K), function(k) list(m = th$mu[k, ], L = diag(sqrt(th$w * 2), d))))
  hist <- data.frame(); last <- NULL
  for (it in seq_len(max_iter)) {
    E <- .mix_estep(S, th, prop, Z, model)
    ofv <- .mix_obj(E$logL, th$p)
    X <- sweep(E$logL, 2, log(th$p), `+`); tau <- exp(X - .lse_rows(X))
    # ---- M-step
    old <- unlist(th[c("p", "mu", "w", "sig")])
    th$p <- colMeans(tau)
    Em <- function(k, what) do.call(rbind, lapply(E$mom, function(m) m[[k]][[what]]))
    for (j in pn) {
      if (j %in% mix) for (k in seq_len(K)) th$mu[k, j] <- sum(tau[, k] * Em(k, "m")[, j]) / sum(tau[, k])
      else th$mu[, j] <- sum(vapply(seq_len(K), function(k) sum(tau[, k] * Em(k, "m")[, j]), 0)) / N }
    th$w <- stats::setNames(vapply(pn, function(j) sum(vapply(seq_len(K), function(k)
      sum(tau[, k] * (Em(k, "m2")[, j] - 2 * th$mu[k, j] * Em(k, "m")[, j] + th$mu[k, j]^2)), 0)) / N, 0), pn)
    th$w <- pmax(th$w, 1e-6)
    # residual error: weighted expected log-likelihood over the importance samples. One long vector of
    # (weight, observation, prediction) over all subjects, sub-populations and the samples that carry weight
    # (W > 1e-5: the others change nothing) -> the objective is vectorised
    RW <- RY <- RF <- vector("list", N * K); q <- 0L
    for (i in seq_len(N)) for (k in seq_len(K)) { if (tau[i, k] < 1e-8) next; m <- E$mom[[i]][[k]]; keep <- m$W > 1e-5; if (!any(keep)) next
      q <- q + 1L; f <- m$f[keep, , drop = FALSE]
      RW[[q]] <- rep(tau[i, k] * m$W[keep], times = ncol(f)); RY[[q]] <- rep(S[[i]]$y, each = nrow(f)); RF[[q]] <- as.vector(f) }
    RW <- unlist(RW); RY <- unlist(RY); RF <- unlist(RF)
    nsig <- function(ls) { a <- if (error == "prop") 0 else exp(ls[1]); b <- if (error == "add") 0 else exp(ls[length(ls)])
      v <- a^2 + (b * RF)^2; sum(RW * (log(v) + (RY - RF)^2 / v)) }
    ls0 <- switch(error, comb = log(pmax(th$sig, 1e-4)), prop = log(th$sig[2]), add = log(th$sig[1]))
    o <- stats::optim(ls0, nsig, method = if (length(ls0) > 1) "Nelder-Mead" else "BFGS", control = list(reltol = 1e-10))
    th$sig <- switch(error, comb = exp(o$par), prop = c(0, exp(o$par)), add = c(exp(o$par), 0))
    # proposals of the next iteration: the posterior mean and covariance (adaptive importance sampling)
    # widened x1.5 (heavier sampling of the tails), never narrower than 2 % of omega (10 % when the samples of
    # the subject collapsed: effective sample size < 20, e.g. a bimodal posterior) -> no collapse, no drift
    for (i in seq_len(N)) for (k in seq_len(K)) { m <- E$mom[[i]][[k]]
      C <- 1.5 * m$C; fl <- (if (m$ess < 20) 0.10 else 0.02) * th$w
      C <- C + diag(pmax(fl - diag(C), 0) + 1e-8, d)
      L <- tryCatch(t(chol(C)), error = function(e) diag(sqrt(pmax(diag(C), 1e-6)), d))
      prop[[i]][[k]] <- list(m = m$m, L = L) }
    new <- unlist(th[c("p", "mu", "w", "sig")]); rel <- max(abs(new - old) / pmax(abs(old), 1e-2))
    hist <- rbind(hist, data.frame(iter = it, ofv = ofv, change = rel, t(new)))
    if (verbose && (it <= 3 || it %% 5 == 0 || rel < tol)) { cat(sprintf("iter %3d  -2LL %10.3f  max rel. change %.2e  p = %s\n", it, ofv, rel, paste(round(th$p, 3), collapse = " / "))); utils::flush.console() }
    if (it > 10 && rel < tol) break
  }
  # sub-populations ordered by size (1 = the largest), as the labels are arbitrary
  if (K > 1) { o <- order(th$p, decreasing = TRUE); th$p <- th$p[o]; th$mu <- th$mu[o, , drop = FALSE]; prop <- lapply(prop, function(x) x[o]) }
  # final: -2LL with more samples (proposals = the last posteriors), tau, individual estimates
  Zf <- mkZ(n_final); Ef <- .mix_estep(S, th, prop, Zf, model)
  ofv <- .mix_obj(Ef$logL, th$p); X <- sweep(Ef$logL, 2, log(th$p), `+`); tau <- exp(X - .lse_rows(X))
  fit <- list(theta = th, ofv = ofv, tau = tau, ids = vapply(S, function(s) as.character(s$id), ""), subjects = S, model = model,
              mix = mix, K = K, error = error, estep = Ef, prop = prop, history = hist, iterations = it, converged = rel < tol,
              n_par = (K - 1) + length(mix) * K + (d - length(mix)) + d + (error == "comb") + 1)
  fit$se <- tryCatch(mix_se(fit), error = function(e) { if (verbose) cat("standard errors not computed:", conditionMessage(e), "\n"); NULL })
  if (verbose) cat(sprintf("done: %d iterations, final -2LL %.3f (%d importance samples per subject and sub-population)\n", it, ofv, n_final))
  fit }

# ---- standard errors: numerical Hessian of the importance-sampling log-likelihood (samples and proposals fixed) ----
mix_se <- function(fit) {
  th <- fit$theta; K <- fit$K; pn <- colnames(th$mu); mix <- fit$mix; E <- fit$estep; S <- fit$subjects; N <- length(S); d <- length(pn); df <- 5
  pack <- function(th) c(if (K > 1) log(th$p[-1] / th$p[1]), as.vector(th$mu[, mix]), th$mu[1, setdiff(pn, mix)], log(th$w),
                         if (fit$error != "prop") log(th$sig[1]), if (fit$error != "add") log(th$sig[2]))
  unpack <- function(x) { t2 <- th; i <- 0; nx <- function(n) { v <- x[i + seq_len(n)]; i <<- i + n; v }
    if (K > 1) { e <- c(0, nx(K - 1)); t2$p <- exp(e) / sum(exp(e)) }
    t2$mu[, mix] <- matrix(nx(K * length(mix)), K); fx <- setdiff(pn, mix); if (length(fx)) t2$mu[, fx] <- matrix(nx(length(fx)), K, length(fx), byrow = TRUE)
    t2$w[] <- exp(nx(d)); if (fit$error != "prop") t2$sig[1] <- exp(nx(1)); if (fit$error != "add") t2$sig[2] <- exp(nx(1)); t2 }
  # the samples, the proposal density and the predictions do not depend on the parameters: only the prior and the error
  # only the samples that carry weight at the estimates (they keep it nearby); the others would add ~0 to every sum
  cache <- lapply(seq_len(N), function(i) lapply(seq_len(K), function(k) { m <- E$mom[[i]][[k]]; pr <- fit$prop[[i]][[k]]
    ldq <- -0.5 * (df + d) * log1p(rowSums(((m$phi - rep(pr$m, each = nrow(m$phi))) %*% t(solve(pr$L)))^2) / df) - sum(log(diag(pr$L)))
    keep <- m$W > 1e-8 * max(m$W)
    list(phi = m$phi[keep, , drop = FALSE], f = m$f[keep, , drop = FALSE], ldq = ldq[keep] + log(sum(keep)) - log(length(keep))) }))
  ll <- function(x) { t2 <- unpack(x); tot <- 0
    for (i in seq_len(N)) { lk <- numeric(K)
      for (k in seq_len(K)) { cc <- cache[[i]][[k]]
        ldp <- -0.5 * colSums((t(cc$phi) - t2$mu[k, ])^2 / t2$w) - 0.5 * sum(log(t2$w))
        v <- t2$sig[1]^2 + (t2$sig[2] * cc$f)^2; l <- -0.5 * rowSums(log(v) + (rep(S[[i]]$y, each = nrow(cc$f)) - cc$f)^2 / v)
        lk[k] <- log(t2$p[k]) + .lse(l + ldp - cc$ldq) }
      tot <- tot + .lse(lk) }
    tot }
  x0 <- pack(th); H <- if (requireNamespace("numDeriv", quietly = TRUE)) numDeriv::hessian(ll, x0) else {
    h <- 1e-3; n <- length(x0); H <- matrix(0, n, n)
    for (a in 1:n) for (b in a:n) { ea <- eb <- rep(0, n); ea[a] <- h; eb[b] <- h
      H[a, b] <- H[b, a] <- (ll(x0 + ea + eb) - ll(x0 + ea - eb) - ll(x0 - ea + eb) + ll(x0 - ea - eb)) / (4 * h^2) }; H }
  V <- solve(-H)
  # natural scale by the delta method (numerical Jacobian of the reported quantities)
  rep_fun <- function(x) { t2 <- unpack(x); c(t2$p, exp(as.vector(t2$mu[, mix])), exp(t2$mu[1, setdiff(pn, mix)]), t2$w,
                                              if (fit$error != "prop") t2$sig[1], if (fit$error != "add") t2$sig[2]) }
  J <- if (requireNamespace("numDeriv", quietly = TRUE)) numDeriv::jacobian(rep_fun, x0) else
    sapply(seq_along(x0), function(a) { e <- rep(0, length(x0)); e[a] <- 1e-6; (rep_fun(x0 + e) - rep_fun(x0 - e)) / 2e-6 })
  sqrt(pmax(diag(J %*% V %*% t(J)), 0)) }

# ---- report ------------------------------------------------------------------------------------------------
mix_table <- function(fit, truth = NULL) {
  th <- fit$theta; K <- fit$K; pn <- colnames(th$mu); mix <- fit$mix
  nm <- c(paste0("p", seq_len(K)), if (K > 1) as.vector(outer(seq_len(K), mix, function(k, j) paste0(j, " (pop ", k, ")"))) else mix, setdiff(pn, mix),
          paste0("omega^2 ", pn), if (fit$error != "prop") "additive SD", if (fit$error != "add") "proportional SD")
  est <- c(th$p, exp(as.vector(th$mu[, mix])), exp(th$mu[1, setdiff(pn, mix)]), th$w, if (fit$error != "prop") th$sig[1], if (fit$error != "add") th$sig[2])
  tb <- data.frame(parameter = nm, estimate = signif(est, 4), stringsAsFactors = FALSE)
  if (!is.null(fit$se)) { tb$SE <- signif(fit$se, 3); tb$RSE_pct <- signif(100 * fit$se / abs(est), 3) }
  if (!is.null(truth)) tb$true <- truth[seq_len(nrow(tb))]
  tb }
mix_report <- function(fit, truth = NULL) {
  cat(sprintf("\nPopulation mixture: model %s, K = %d sub-populations, mixed parameter(s): %s\n", fit$model, fit$K, paste(fit$mix, collapse = ", ")))
  cat(sprintf("-2LL %.3f   parameters %d   AIC %.2f   BIC %.2f   (%d iterations%s)\n", fit$ofv, fit$n_par, fit$ofv + 2 * fit$n_par,
              fit$ofv + log(length(fit$subjects)) * fit$n_par, fit$iterations, if (fit$converged) "" else ", NOT converged"))
  print(mix_table(fit, truth), row.names = FALSE)
  if (fit$K > 1) { cl <- max.col(fit$tau); cat("\nSubjects assigned to each sub-population (highest probability):", paste(tabulate(cl, fit$K), collapse = " / "),
    "\nSubjects with an uncertain assignment (highest probability < 0.9):", sum(apply(fit$tau, 1, max) < 0.9), "\n") }
  invisible(fit) }

# individual results: probabilities, assigned sub-population, individual parameters (posterior mean, mixture-averaged)
mix_individual <- function(fit) {
  pn <- colnames(fit$theta$mu); K <- fit$K
  ip <- t(vapply(seq_along(fit$subjects), function(i) { m <- vapply(seq_len(K), function(k) fit$estep$mom[[i]][[k]]$m, numeric(length(pn)))
    exp(as.vector(m %*% fit$tau[i, ])) }, numeric(length(pn)))); colnames(ip) <- pn
  data.frame(ID = fit$ids, setNames(as.data.frame(signif(fit$tau, 4)), paste0("prob_pop", seq_len(K))), pop = max.col(fit$tau), signif(ip, 4)) }

mix_plots <- function(fit, out_dir, true_pop = NULL) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); ind <- mix_individual(fit); fm <- MIX_MODELS[[fit$model]]$f
  grDevices::png(file.path(out_dir, "mixture_probabilities.png"), 1400, 900, res = 150); op <- graphics::par(mfrow = c(1, 2))
  graphics::hist(ind[[paste0("prob_pop", fit$K)]], breaks = 20, main = paste("Probability of sub-population", fit$K), xlab = "posterior probability", col = "grey80")
  j <- fit$mix[1]; col <- if (!is.null(true_pop)) c("steelblue", "firebrick", "darkgreen")[true_pop] else c("steelblue", "firebrick", "darkgreen")[ind$pop]
  graphics::plot(ind[[j]], ind[[paste0("prob_pop", fit$K)]], log = "x", pch = 19, col = col, xlab = paste("individual", j), ylab = paste("probability of sub-population", fit$K),
                 main = if (!is.null(true_pop)) "colour = true sub-population" else "colour = assigned sub-population")
  graphics::par(op); grDevices::dev.off()
  # observed vs individual prediction (posterior mean over the sub-populations and the samples)
  ob <- do.call(rbind, lapply(seq_along(fit$subjects), function(i) { s <- fit$subjects[[i]]
    ip <- Reduce(`+`, lapply(seq_len(fit$K), function(k) fit$tau[i, k] * colSums(fit$estep$mom[[i]][[k]]$f * fit$estep$mom[[i]][[k]]$W)))
    data.frame(ID = s$id, TIME = s$t, DV = s$y, IPRED = ip, pop = ind$pop[i]) }))
  grDevices::png(file.path(out_dir, "mixture_gof.png"), 1400, 700, res = 150); op <- graphics::par(mfrow = c(1, 2))
  graphics::plot(ob$IPRED, ob$DV, pch = 19, cex = 0.5, col = c("steelblue", "firebrick", "darkgreen")[ob$pop], xlab = "IPRED", ylab = "DV", main = "Observed vs individual prediction"); graphics::abline(0, 1)
  graphics::plot(ob$TIME, (ob$DV - ob$IPRED) / pmax(ob$IPRED, 1e-6), pch = 19, cex = 0.5, col = c("steelblue", "firebrick", "darkgreen")[ob$pop], xlab = "time", ylab = "(DV - IPRED) / IPRED", main = "Relative individual residuals"); graphics::abline(h = 0)
  graphics::par(op); grDevices::dev.off()
  utils::write.csv(ind, file.path(out_dir, "mixture_individual.csv"), row.names = FALSE)
  utils::write.csv(ob, file.path(out_dir, "mixture_predictions.csv"), row.names = FALSE)
  invisible(ind) }

# ---- VPC: simulated by the RsNLME engine (a VPC is pure simulation, no mixture estimation needed) ----------------
# The sub-population of a virtual subject is drawn INSIDE the model: an extra random effect nPop ~ N(0, 1) and
# thresholds qnorm(p1), qnorm(p1 + p2): P(nPop > qnorm(p1)) = 1 - p1. Every replicate draws it again (as the etas).
# Mixed parameter: tvX * exp(dX2 * (nPop > q1) + dX3 * (nPop > q2)), dXk = log(X_k / X_(k-1)).
MIX_PML_NAMES <- c(CL = "Cl", V = "V", KA = "Ka", Q = "Cl2", V2 = "V2")
mix_pml <- function(th, model, mix, error) {
  pn <- colnames(th$mu); K <- length(th$p); nm <- MIX_PML_NAMES[pn]; f <- function(x) format(signif(x, 7), scientific = FALSE, drop0trailing = TRUE)
  q <- if (K > 1) stats::qnorm(cumsum(th$p)[-K]) else numeric(0)
  st <- vapply(pn, function(j) { tv <- paste0("tv", nm[[j]])
    sh <- if (j %in% mix && K > 1) paste0(" * exp(", paste(sprintf("d%s%d * (nPop > %s)", nm[[j]], 2:K, f(q)), collapse = " + "), ")") else ""
    sprintf("  stparm(%s = %s%s * exp(n%s))", nm[[j]], tv, sh, nm[[j]]) }, "")
  fx <- unlist(lapply(pn, function(j) c(sprintf("  fixef(tv%s = c(, %s, ))", nm[[j]], f(exp(th$mu[1, j]))),
    if (j %in% mix && K > 1) sprintf("  fixef(d%s%d = c(, %s, ))", nm[[j]], 2:K, f(diff(th$mu[, j]))))))
  struct <- switch(model,
    "1cmt_oral" = c("  dosepoint(Aa)", "  C = A1 / V", "  cfMicro(A1, Cl / V, first = (Aa = Ka))"),
    "1cmt_iv"   = c("  dosepoint(A1)", "  C = A1 / V", "  cfMicro(A1, Cl / V)"),
    "2cmt_oral" = c("  dosepoint(Aa)", "  C = A1 / V", "  cfMicro(A1, Cl / V, Cl2 / V, Cl2 / V2, first = (Aa = Ka))"))
  a <- th$sig[1]; b <- th$sig[2]
  err <- switch(error,
    comb = c(sprintf("  error(CEps = %s)", f(max(a, 1e-6))), "  observe(CObs = C + CEps * sqrt(1 + C^2 * (CMultStdev / sigma())^2))",
             sprintf("  fixef(CMultStdev = c(, %s, ))", f(b))),
    prop = c(sprintf("  error(CEps = %s)", f(b)), "  observe(CObs = C * (1 + CEps))"),
    add  = c(sprintf("  error(CEps = %s)", f(a)), "  observe(CObs = C + CEps)"))
  rn <- paste0("n", nm); w <- th$w[pn]; if (K > 1) { rn <- c(rn, "nPop"); w <- c(w, 1) }
  c("mixture_vpc() {", struct, err[!grepl("^  fixef", err)], st, fx, err[grepl("^  fixef", err)],
    sprintf("  ranef(diag(%s) = c(%s))", paste(rn, collapse = ", "), paste(f(w), collapse = ", ")), "}") }

# simulate the design of the data nrep times with the RsNLME engine; returns data.frame(repl, id, time, obs, sim)
mix_vpc_sim <- function(th, model, mix, error, S, wd, nrep = 200, seed = 1234) {
  dir.create(wd, showWarnings = FALSE, recursive = TRUE)
  D <- do.call(rbind, lapply(S, function(s) rbind(
    if (nrow(s$doses)) data.frame(ID = s$id, TIME = s$doses$TIME, AMT = s$doses$AMT, DV = NA),
    if (length(s$t)) data.frame(ID = s$id, TIME = s$t, AMT = NA, DV = s$y))))
  D <- D[order(D$ID, D$TIME, is.na(D$AMT)), ]; utils::write.csv(D, file.path(wd, "design.csv"), row.names = FALSE, quote = FALSE, na = ".")
  dp <- if (model == "1cmt_iv") "A1" else "Aa"
  L <- c("##DATA design.csv", "", sprintf("##MAP id=ID time=TIME %s=AMT CObs=DV", dp), "", "##MODEL", mix_pml(th, model, mix, error), "",
         "##TABLES", 'simtbl(file="vpc_sim.csv", obs(CObs), CObs)', "",
         "##ESTARGS", "sort=FALSE method=FOCE-ELS numIterations=0 stdErr=None", "",
         "##SIMARGS", sprintf("numReplicates=%d seed=%d sort=FALSE", as.integer(nrep), as.integer(seed)), "")
  mf <- file.path(wd, "mixture_vpc.mmdl"); writeLines(L, mf); hj <- file.path(wd, "host.json")
  writeLines(c("{", '  "profile_name": "local",', '  "hostname": "localhost",', sprintf('  "os": "%s",', if (.Platform$OS.type == "windows") "Windows" else "Linux"),
               '  "parallel_mode": "None",', '  "cores_number": "1"', "}"), hj)
  owd <- setwd(wd); on.exit(setwd(owd), add = TRUE)
  utils::capture.output(suppressMessages(try(Certara.RsNLME::run_metamodel(mf, nlme_hostPath = normalizePath(hj, winslash = "/")), silent = TRUE)))
  setwd(owd)
  f <- list.files(wd, "^vpc_sim\\.csv$", recursive = TRUE, full.names = TRUE)[1]
  if (is.na(f) || file.size(f) < 100) { ef <- list.files(wd, "^err[0-9]*\\.txt$|compilelog\\.txt$", recursive = TRUE, full.names = TRUE)
    msg <- unique(unlist(lapply(ef, readLines, warn = FALSE))); stop(paste(c("the simulation gave no table:", utils::head(msg[nzchar(msg)], 4)), collapse = "\n"), call. = FALSE) }
  X <- utils::read.csv(f, check.names = FALSE); nm <- names(X)
  idc <- rev(grep("^id[0-9]", nm, value = TRUE)); idc <- idc[vapply(idc, function(c0) length(unique(X[[c0]])) > 1, TRUE)][1]; if (is.na(idc)) idc <- grep("^id", nm, value = TRUE)[1]
  data.frame(repl = X[[1]], id = X[[idc]], time = as.numeric(X$time), obs = as.numeric(X$obs_CObs), sim = as.numeric(X$CObs)) }

# percentiles 5 / 50 / 95 per time bin: observed, and the 95 % interval of each simulated percentile over the replicates
mix_vpc_sum <- function(X, lo = 0.05, hi = 0.95) {
  ob <- X[X$repl == X$repl[1], ]; tt <- sort(unique(signif(ob$time, 6)))
  br <- if (length(tt) <= 25) NULL else unique(stats::quantile(ob$time, seq(0, 1, 0.1)))
  bin <- function(t) if (is.null(br)) match(signif(t, 6), tt) else findInterval(t, br, all.inside = TRUE)
  X$b <- bin(X$time); ob$b <- bin(ob$time); bt <- sort(unique(ob$b))
  pr <- c(lo, 0.5, hi); qf <- function(y) stats::quantile(y, pr, na.rm = TRUE, names = FALSE)
  out <- do.call(rbind, lapply(bt, function(b) { o <- ob[ob$b == b, ]; s <- X[X$b == b, ]
    ps <- do.call(rbind, lapply(split(s$sim, s$repl), qf))
    ci <- apply(ps, 2, stats::quantile, c(0.025, 0.5, 0.975), na.rm = TRUE, names = FALSE)
    data.frame(bin = b, time = stats::median(o$time), n_obs = nrow(o), percentile = c("5th", "50th", "95th"), observed = qf(o$obs),
               sim_low = ci[1, ], sim_median = ci[2, ], sim_high = ci[3, ]) }))
  out$outside <- out$observed < out$sim_low | out$observed > out$sim_high
  out }

mix_vpc_draw <- function(V, X, main, logy = FALSE) {
  ob <- X[X$repl == X$repl[1], ]; y <- c(V$observed, V$sim_low, V$sim_high, if (!logy) ob$obs); y <- y[is.finite(y) & (!logy | y > 0)]
  yl <- range(y); if (logy) yl[1] <- max(yl[1], yl[2] * 1e-3)        # log scale: percentiles <= 0 (additive error) at the bottom
  cl <- function(v) if (logy) pmax(v, yl[1]) else v
  graphics::plot(NA, xlim = range(ob$time), ylim = yl, log = if (logy) "y" else "", xlab = "time", ylab = if (logy) "concentration (log scale)" else "concentration", main = main)
  for (p in c("5th", "50th", "95th")) { v <- V[V$percentile == p, ]; v <- v[order(v$time), ]
    graphics::polygon(c(v$time, rev(v$time)), cl(c(v$sim_low, rev(v$sim_high))), border = NA,
                      col = grDevices::adjustcolor(if (p == "50th") "firebrick" else "steelblue", 0.25)) }
  k <- !logy | ob$obs > 0; graphics::points(ob$time[k], ob$obs[k], pch = 19, cex = 0.35, col = grDevices::adjustcolor("grey30", 0.5))
  for (p in c("5th", "50th", "95th")) { v <- V[V$percentile == p, ]; v <- v[order(v$time), ]
    graphics::lines(v$time, cl(v$observed), lwd = 2, lty = if (p == "50th") 1 else 2, col = if (p == "50th") "firebrick4" else "navy")
    graphics::points(v$time[v$outside], cl(v$observed[v$outside]), pch = 1, cex = 1.8, lwd = 2, col = "orange") }
  if (!logy) graphics::legend("topright", c("observed median", "observed 5th / 95th", "simulated: 95 % interval", "observed outside"), cex = 0.7, bg = "white",
                   lty = c(1, 2, NA, NA), lwd = c(2, 2, NA, 2), pch = c(NA, NA, 15, 1), pt.cex = c(1, 1, 2, 1.5),
                   col = c("firebrick4", "navy", grDevices::adjustcolor("steelblue", 0.4), "orange")) }

# fit: the mixture fit (theta, model, mix, K, error); f1: optional fit with ONE population (theta) for the comparison
mix_vpc <- function(fit, S, out_dir, f1 = NULL, nrep = 200, seed = 1234) {
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE); t0 <- Sys.time()
  runs <- list(list(lab = sprintf("Mixture (%d sub-populations)", fit$K), th = fit$theta, mix = fit$mix, dir = "vpc_mixture"))
  if (!is.null(f1$theta)) runs[[2]] <- list(lab = "One population", th = f1$theta, mix = character(0), dir = "vpc_one_population")
  res <- lapply(runs, function(r) { cat(sprintf("Simulating %s: %d replicates of the %d subjects (RsNLME) ...\n", r$lab, nrep, length(S))); utils::flush.console()
    X <- mix_vpc_sim(r$th, fit$model, r$mix, fit$error, S, file.path(out_dir, r$dir), nrep, seed)
    V <- mix_vpc_sum(X); cat(sprintf("  observed percentiles outside the 95 %% interval of the simulated ones: %d of %d\n", sum(V$outside), nrow(V)))
    list(lab = r$lab, X = X, V = cbind(model = r$lab, V)) })
  tab <- do.call(rbind, lapply(res, `[[`, "V")); utils::write.csv(tab, file.path(out_dir, "mixture_vpc.csv"), row.names = FALSE)
  draw_all <- function() { op <- graphics::par(mfrow = c(length(res), 2), mar = c(4.5, 4.5, 3, 1)); on.exit(graphics::par(op))
    for (r in res) for (lg in c(FALSE, TRUE)) mix_vpc_draw(r$V[, -1], r$X, sprintf("%s: %d of %d percentiles outside%s", r$lab, sum(r$V$outside), nrow(r$V), if (lg) " (log)" else ""), lg) }
  grDevices::png(file.path(out_dir, "mixture_vpc.png"), 1600, 650 * length(res), res = 140); draw_all(); grDevices::dev.off()
  grDevices::pdf(file.path(out_dir, "mixture_vpc.pdf"), 12, 5 * length(res)); draw_all(); grDevices::dev.off()
  cat(sprintf("VPC done in %.1f min: mixture_vpc.png / .pdf / .csv in %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), out_dir))
  invisible(tab) }
#<<< QC whole file
