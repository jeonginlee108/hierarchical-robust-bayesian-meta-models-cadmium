# Combines the four chains of a run by stacking and computes PSIS-LOO, posterior summaries and the BMD (Tables 4, 5, 6, 7, F1, F2, F3).
# Output per run: outputs/tables/<run>_loo_pointwise.rds, <run>_stack.csv (weights), <run>_params.csv, <run>_bmd.csv, and outputs/fits/<run>_pool.rds.
# Usage (from the repository root): Rscript R/03_stack_chains_bmd.R <run> <data_rds> [<run2> <data_rds2> ...]
source("R/functions.R")
dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)
args <- commandArgs(TRUE); stopifnot(length(args) %% 2 == 0)
for (a in seq(1, length(args), by = 2)) {
  run <- args[a]; d <- readRDS(args[a + 1]); dat <- d$dat; DC <- if (is.null(dat$dc)) 0 else dat$dc
  files <- sort(list.files("outputs/fits", sprintf("^%s_ch[0-9]+\\.rds$", run), full.names = TRUE))
  ch <- lapply(files, function(f) readRDS(f)$samples); K <- length(ch)
  lpd <- sapply(seq_len(K), function(k) { L <- loglikC(ch[[k]], dat)
    lo <- suppressWarnings(loo(L, r_eff = relative_eff(exp(L), chain_id = rep(1, nrow(L)))))
    lo$pointwise[, "elpd_loo"] })
  w <- if (K > 1) as.numeric(stacking_weights(lpd)) else 1                       # stacking weights of the chains (Yao et al. 2022)
  elpd_stack_i <- apply(lpd, 1, function(v) { mx <- max(v); mx + log(sum(w * exp(v - mx))) })
  saveRDS(list(lpd = lpd, w = w, elpd_stack_i = elpd_stack_i), sprintf("outputs/tables/%s_loo_pointwise.rds", run))
  st <- data.frame(run = run, chain = seq_len(K), weight = round(w, 4), elpd_loo_chain = colSums(lpd),
                   elpd_stacked = sum(elpd_stack_i), se_stacked = sqrt(length(elpd_stack_i)) * sd(elpd_stack_i))
  if (is_hme(ch[[1]])) { st$pi1_lt50 <- sapply(ch, function(M) median(gate(M, 0))); st$pi1_ge50 <- sapply(ch, function(M) median(gate(M, 1)))
    k1 <- if (is_hhill(ch[[1]])) "ed1" else "ld1"; k2 <- if (is_hhill(ch[[1]])) "ed2" else "ld2"
    st$ld1 <- sapply(ch, function(M) median(M[, k1])); st$ld2 <- sapply(ch, function(M) median(M[, k2])) }
  write.csv(st, sprintf("outputs/tables/%s_stack.csv", run), row.names = FALSE)
  set.seed(2026); n_k <- as.vector(rmultinom(1, 20000, w))                       # pooled sample of 20,000 label-aligned draws
  pool <- do.call(rbind, lapply(seq_len(K), function(k) if (n_k[k]) { A <- align(ch[[k]]); A[sample(nrow(A), n_k[k], TRUE), , drop = FALSE] }))
  saveRDS(pool, sprintf("outputs/fits/%s_pool.rds", run))
  pars <- intersect(c("age", "men", "women", "bkgd", "amp", "eta", "ed50", "amp1", "eta1", "ed1", "amp2", "eta2", "ed2", "bkgd1", "bkgd2", "sl1", "sl2", "sl3", "sl4", "ld1", "ld2", "nu", "taub0",
                      "taud0", "tau_st", "alpha", "beta", "gd"), colnames(pool))
  pt <- data.frame(run = run, param = pars, mean = colMeans(pool[, pars]), sd = apply(pool[, pars], 2, sd),
                   q2.5 = apply(pool[, pars], 2, quantile, .025), q50 = apply(pool[, pars], 2, median), q97.5 = apply(pool[, pars], 2, quantile, .975))
  if (is_hme(pool)) pt <- rbind(pt, data.frame(run = run, param = c("share_steep_lt50", "share_steep_ge50"),
    mean = c(mean(1 - gate(pool, 0)), mean(1 - gate(pool, 1))), sd = c(sd(1 - gate(pool, 0)), sd(1 - gate(pool, 1))),
    q2.5 = c(quantile(1 - gate(pool, 0), .025), quantile(1 - gate(pool, 1), .025)), q50 = c(median(1 - gate(pool, 0)), median(1 - gate(pool, 1))),
    q97.5 = c(quantile(1 - gate(pool, 0), .975), quantile(1 - gate(pool, 1), .975))))
  write.csv(pt, sprintf("outputs/tables/%s_params.csv", run), row.names = FALSE)
  rows <- list(); targets <- if (is_hme(pool)) c("mix", "main", "steep") else "single"
  set.seed(11)
  for (def in c("paper", "lognormal")) for (cc in c(1000, 300)) for (bmr in c(0.05, 0.10)) for (nm in names(profiles)) for (tg in targets) {
    v <- profiles[[nm]]; b <- bmd(pool, cc, bmr, v[1], v[2], v[3], tg, def)
    rows[[length(rows) + 1]] <- data.frame(run = run, definition = def, cutoff = cc, BMR = bmr, group = nm, target = tg,
      BMD = median(b), BMDL = unname(quantile(b, .05)), q025 = unname(quantile(b, .025)), q95 = unname(quantile(b, .95)))
  }
  write.csv(do.call(rbind, rows), sprintf("outputs/tables/%s_bmd.csv", run), row.names = FALSE)
  cat(sprintf("%s: chains %d | weights %s | stacked elpd %.1f (SE %.1f)\n", run, K, paste(round(w, 2), collapse = "/"),
              sum(elpd_stack_i), sqrt(length(elpd_stack_i)) * sd(elpd_stack_i)))
}
