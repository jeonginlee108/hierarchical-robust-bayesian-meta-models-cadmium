# Convergence checks behind Section 5.1 and Table D3. Run after 03_stack_chains_bmd.R.
# Output: outputs/tables/ess_invariant.csv (Table D3), outputs/tables/MCSE_BMD.md, and the effective sample size of the stacked BMD (printed).
suppressMessages(library(posterior))
source("R/functions.R")

## ---- Table D3: R-hat and bulk ESS of the quantities that do not depend on the labels (covariate effects, study-effect precision, nu, mean curve on 40 exposures)
m <- readRDS("outputs/data/analysis_data.rds")$m
grid <- exp(seq(log(min(m$Ucd_GM)), log(max(m$Ucd_GM)), length.out = 40))
runs <- list(c("std_pl_t", "Standard-PL"), c("std_hill_t", "Standard-Hill"),
             c("hme_pl_t", "HME-PL"), c("hme_hill_t", "HME-Hill"))
out <- list()
for (r in runs) {
  ch <- lapply(1:4, function(j) readRDS(sprintf("outputs/fits/%s_ch%d.rds", r[1], j))$samples)
  cn <- colnames(ch[[1]]); hme <- "bkgd2" %in% cn
  mu <- function(M, u, a) { d <- rep(log(u), nrow(M))
    base <- if (hme) { p <- gate(M, a); p * e1(d, M) + (1 - p) * e2(d, M) }
            else if ("amp" %in% cn) hill(d, M[, "bkgd"], M[, "amp"], M[, "eta"], M[, "ed50"])
            else pl(d, M[, "bkgd"], M[, "sl1"], M[, "sl2"], M[, "ld1"])
    base + M[, "women"] + M[, "age"] * a }
  for (p in c("men", "women", "age", "tau_st", "nu")) {
    X <- sapply(ch, function(M) M[, p])
    out[[length(out) + 1]] <- data.frame(model = r[2], quantity = p, rhat = rhat(X), ess = ess_bulk(X)) }
  for (a in c(0, 1)) {
    X <- lapply(ch, function(M) sapply(grid, function(u) mu(M, u, a)))
    dd <- t(sapply(seq_along(grid), function(g) { Y <- sapply(X, function(x) x[, g]); c(rhat(Y), ess_bulk(Y)) }))
    out[[length(out) + 1]] <- data.frame(model = r[2], quantity = sprintf("curve_age%s50", if (a == 0) "lt" else "ge"),
                                         rhat = max(dd[, 1]), ess = median(dd[, 2])) }
  cat(r[2], "done\n")
}
out <- do.call(rbind, out)
write.csv(out, "outputs/tables/ess_invariant.csv", row.names = FALSE)
print(out, digits = 3)

## ---- Monte Carlo standard error of the BMD5 and BMDL5 of the HME-Hill model (ESS-based and batch means), BMD5 by chain, R-hat over chains 1-4 and 1-3
run <- "hme_hill_t"
ch <- lapply(1:4, function(k) readRDS(sprintf("outputs/fits/%s_ch%d.rds", run, k))$samples)
w <- read.csv(sprintf("outputs/tables/%s_stack.csv", run))$weight; w <- w / sum(w)
rep_bmd <- read.csv(sprintf("outputs/tables/%s_bmd.csv", run))
rep_bmd <- rep_bmd[rep_bmd$definition == "lognormal" & rep_bmd$cutoff == 1000 & rep_bmd$BMR == 0.05 & rep_bmd$target == "mix", ]

wq <- function(vals, wts, a) { o <- order(vals); cw <- cumsum(wts[o]) / sum(wts); vals[o][which(cw >= a)[1]] }
mix_q <- function(B, a, idx = NULL) {
  vals <- unlist(lapply(seq_along(B), function(k) if (is.null(idx)) B[[k]] else B[[k]][idx]))
  wts <- unlist(lapply(seq_along(B), function(k) { n <- if (is.null(idx)) length(B[[k]]) else length(idx); rep(w[k] / n, n) }))
  wq(vals[wts > 0], wts[wts > 0], a) }
mcse_ess <- function(B, a) {
  q <- mix_q(B, a)
  v <- sum(sapply(seq_along(B), function(k) { if (w[k] == 0) return(0); I <- as.numeric(B[[k]] <= q); p <- mean(I)
    if (p == 0 || p == 1) return(0); w[k]^2 * p * (1 - p) / ess_basic(I) }))
  s <- sqrt(v); (mix_q(B, min(a + s, 0.999)) - mix_q(B, max(a - s, 0.001))) / 2 }
mcse_batch <- function(B, a, nb = 10) { n <- length(B[[1]]); L <- n %/% nb
  qs <- sapply(seq_len(nb), function(j) mix_q(B, a, ((j - 1) * L + 1):(j * L))); sd(qs) / sqrt(nb) }

set.seed(124)
out <- c("# MCSE of the reported BMD5 / BMDL5, HME-Hill with the Student-t likelihood", "",
         sprintf("4 chains x %d draws (burn-in 1.4M); stacking weights %s; BMD lognormal (sigma_w bootstrap), c 1000, BMR 5%%, marginal mixture.",
                 nrow(ch[[1]]), paste(sprintf("%.2f", w), collapse = " / ")),
         "Reported = pool of 20,000 resampled draws (03_stack_chains_bmd.R); direct = weighted quantile of the 4 chains.", "",
         "| group | reported BMD5 (BMDL5) | direct BMD5 (BMDL5) | MCSE BMD5: ESS / batch | MCSE BMDL5: ESS / batch | MCSE as % of BMDL5 |",
         "|---|---|---|---|---|---|")
per_chain <- c("", "## Per chain (for reference; chains with weight 0 do not enter the reported numbers)", "",
               "| group | chain | weight | BMD5 (BMDL5) | bulk ESS of BMD5 | MCSE of the chain's own BMDL5 |", "|---|---|---|---|---|---|")
for (nm in names(profiles)) { v <- profiles[[nm]]
  B <- lapply(seq_along(ch), function(k) { set.seed(100 + k); bmd(ch[[k]], 1000, 0.05, v[1], v[2], v[3], "mix", "lognormal") })
  r <- rep_bmd[rep_bmd$group == nm, ]
  d50 <- mix_q(B, 0.5); d05 <- mix_q(B, 0.05)
  e50 <- mcse_ess(B, 0.5); e05 <- mcse_ess(B, 0.05); b50 <- mcse_batch(B, 0.5); b05 <- mcse_batch(B, 0.05)
  out <- c(out, sprintf("| %s | %.2f (%.2f) | %.2f (%.2f) | %.3f / %.3f | %.3f / %.3f | %.1f%% |", nm, r$BMD, r$BMDL, d50, d05, e50, b50, e05, b05,
                        100 * max(e05, b05) / d05))
  for (k in seq_along(B)) per_chain <- c(per_chain, sprintf("| %s | %d | %.2f | %.2f (%.2f) | %.0f | %.3f |", nm, k, w[k], median(B[[k]]),
                                                        quantile(B[[k]], 0.05), ess_bulk(B[[k]]), mcse_quantile(B[[k]], 0.05)))
}
out <- c(out, per_chain)
pars <- c("bkgd1", "bkgd2", "amp1", "amp2", "ed1", "ed2", "eta1", "eta2", "alpha", "beta", "nu", "women", "men", "age", "tau_st")
chA <- lapply(ch, align)
rh <- function(L, ks) { r <- sapply(pars, function(p) rhat(sapply(L[ks], function(M) M[, p]))); sprintf("%.2f (%s)", max(r), names(which.max(r))) }
out <- c(out, "", "## Rank-normalised R-hat of the parameters (max over 15 parameters)", "",
         "| chains | as sampled (labels as in each chain) | relabelled (align) |", "|---|---|---|",
         sprintf("| 1-4 | %s | %s |", rh(ch, 1:4), rh(chA, 1:4)), sprintf("| 1-3 (same partition) | %s | %s |", rh(ch, 1:3), rh(chA, 1:3)),
         "", sprintf("alpha (gate intercept) median per chain as sampled: %s", paste(sprintf("%.2f", sapply(ch, function(M) median(M[, "alpha"]))), collapse = " / ")))
writeLines(out, "outputs/tables/MCSE_BMD.md"); cat(out, sep = "\n")

## ---- effective sample size of the BMD5 (median) and BMDL5 (5th percentile) of the stacked sample, HME-Hill and HME-PL
wq <- function(vals, wts, a) { o <- order(vals); cw <- cumsum(wts[o]) / sum(wts); vals[o][which(cw >= a)[1]] }
for (run in c("hme_hill_t", "hme_pl_t")) { res <- try({
  ch <- lapply(1:4, function(k) readRDS(sprintf("outputs/fits/%s_ch%d.rds", run, k))$samples)
  w <- read.csv(sprintf("outputs/tables/%s_stack.csv", run))$weight; w <- w / sum(w)
  cat("\n##", run, "weights", sprintf("%.2f", w), "\n")
  for (nm in names(profiles)) { v <- profiles[[nm]]
    B <- lapply(seq_along(ch), function(k) { set.seed(100 + k); bmd(ch[[k]], 1000, 0.05, v[1], v[2], v[3], "mix", "lognormal") })
    n <- length(B[[1]]); vals <- unlist(B); wts <- rep(w / n, each = n)
    ess_q <- function(a) { q <- wq(vals, wts, a)
      vv <- sum(sapply(seq_along(B), function(k) { if (w[k] == 0) return(0); I <- as.numeric(B[[k]] <= q); p <- mean(I)
        if (p == 0 || p == 1) return(0); w[k]^2 * p * (1 - p) / ess_basic(I) })); a * (1 - a) / vv }
    m <- sum(w * sapply(B, mean)); vmix <- sum(w * sapply(B, function(b) mean((b - m)^2)))
    vm <- sum(sapply(seq_along(B), function(k) if (w[k] == 0) 0 else w[k]^2 * var(B[[k]]) / ess_mean(B[[k]])))
    cat(sprintf("%-11s median ESS %5.0f | 5th pct ESS %5.0f | mean ESS %5.0f | per-chain bulk: %s\n", nm, ess_q(0.5), ess_q(0.05), vmix / vm,
                paste(sprintf("%.0f", sapply(B, ess_bulk)), collapse = "/"))) } })
  if (inherits(res, "try-error")) cat("failed:", run, "\n") }
