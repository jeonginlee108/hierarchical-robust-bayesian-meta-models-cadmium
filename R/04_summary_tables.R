# Tables 2-7, D1, D2 and F2: R-hat and bulk ESS (convergence), posterior summaries, PSIS-LOO, WAIC and Pareto k, paired ELPD differences,
# BMD (BMDL) and the allocation of the groups, for the four models with the Student-t likelihood and for their normal-likelihood counterparts.
# Reads the saved chains and the tables of 03_stack_chains_bmd.R. Output: outputs/manuscript/*.csv (suffix _plnormal, _hillnormal for the normal likelihood), SUMMARY_T_MODELS.md, NORMAL_PAIR_*.md.
suppressMessages({ library(posterior); library(loo) })
source("R/functions.R")
dat <- readRDS("outputs/data/analysis_data.rds")$dat; N <- length(dat$m9); stopifnot(N == 197)
O <- "outputs/manuscript"; dir.create(O, showWarnings = FALSE, recursive = TRUE)
studies <- sort(unique(dat$m1)); stopifnot(length(studies) == 42)

# convergence, predictive accuracy and allocation of the runs in `runs` (ALLP: parameters reported, COMMON: parameters that do not depend on the labels)
summarise_runs <- function(runs, ALLP, COMMON) {
  conv <- list(); essr <- list(); pred <- list(); pw_loo <- list(); pw_waic <- list(); alloc <- list()
  for (nm in names(runs)) { r <- runs[[nm]]; t0 <- Sys.time()
    ch <- lapply(1:4, function(k) readRDS(sprintf("outputs/fits/%s_ch%d.rds", r, k))$samples); stopifnot(all(sapply(ch, nrow) == 10000))
    lw <- readRDS(sprintf("outputs/tables/%s_loo_pointwise.rds", r)); w <- lw$w; pw_loo[[nm]] <- lw$elpd_stack_i
    A <- lapply(ch, align); pars <- intersect(ALLP, colnames(ch[[1]]))
    # rank-normalised split R-hat per parameter (as sampled and after label alignment) and of the study effects
    rh_raw <- sapply(pars, function(p) rhat(sapply(ch, function(M) M[, p]))); rh_al <- sapply(pars, function(p) rhat(sapply(A, function(M) M[, p])))
    rh_st <- sapply(studies, function(j) rhat(sapply(ch, function(M) M[, sprintf("st[%d]", j)])))
    conv[[nm]] <- rbind(data.frame(model = nm, run = r, param = pars, kind = ifelse(pars %in% COMMON, "common", "curve or gate"), rhat_as_sampled = rh_raw, rhat_aligned = rh_al,
                                   chain_medians_aligned = sapply(pars, function(p) paste(sprintf("%.2f", sapply(A, function(M) median(M[, p]))), collapse = " / "))),
                        data.frame(model = nm, run = r, param = "study effects (42): max", kind = "common", rhat_as_sampled = max(rh_st), rhat_aligned = max(rh_st),
                                   chain_medians_aligned = sprintf("median %.3f; %d of 42 above 1.1", median(rh_st), sum(rh_st > 1.1))))
    # bulk ESS of the BMD5 per chain and R-hat of the BMD5 over the chains, per subgroup (cut-off 1000, BMR 5%)
    tg <- if (is_hme(ch[[1]])) "mix" else "single"
    for (g in names(profiles)) { v <- profiles[[g]]
      B <- lapply(seq_along(ch), function(k) { set.seed(100 + k); bmd(ch[[k]], 1000, 0.05, v[1], v[2], v[3], tg, "lognormal") })
      essr[[length(essr) + 1]] <- data.frame(model = nm, run = r, group = g, chain = 1:4, weight = round(w, 4), bmd5_median = sapply(B, median),
        bmdl5 = sapply(B, quantile, 0.05), ess_bulk = sapply(B, ess_bulk), rhat_4chains = rhat(do.call(cbind, B))) }
    # WAIC and Pareto k on the chains that carry stacking weight
    ks <- which(w > 1e-3); wk <- w[ks] / sum(w[ks]); E <- NULL; pwaic <- k07 <- numeric(0)
    for (k in ks) { L <- loglikC(ch[[k]], dat); wa <- suppressWarnings(waic(L)); lo <- suppressWarnings(loo(L, r_eff = relative_eff(exp(L), chain_id = rep(1, nrow(L)))))
      stopifnot(max(abs(lo$pointwise[, "elpd_loo"] - lw$lpd[, k])) < 1e-6)
      E <- cbind(E, wa$pointwise[, "elpd_waic"]); pwaic <- c(pwaic, wa$estimates["p_waic", "Estimate"]); k07 <- c(k07, sum(pareto_k_values(lo) > 0.7)); rm(L) }
    pw_waic[[nm]] <- apply(E, 1, function(v) { mx <- max(v); mx + log(sum(wk * exp(v - mx))) })
    se <- function(e) sqrt(length(e) * var(e))
    pred[[nm]] <- data.frame(model = nm, run = r, elpd_loo = sum(pw_loo[[nm]]), se_loo = se(pw_loo[[nm]]), elpd_waic = sum(pw_waic[[nm]]), se_waic = se(pw_waic[[nm]]),
      p_waic = sum(pwaic * wk), k_gt_0.7 = sum(k07 * wk), k_gt_0.7_by_chain = paste(k07, collapse = "/"), chains_used = paste(ks, collapse = "/"),
      weights = paste(sprintf("%.2f", w), collapse = "/"))
    # allocation of the groups: posterior probability of curve 2 given the data of the group (stacked pool, label-aligned)
    if (is_hme(ch[[1]])) { M <- readRDS(sprintf("outputs/fits/%s_pool.rds", r)); stopifnot(nrow(M) == 20000)
      p2 <- sapply(seq_len(N), function(i) { cv <- col0(M, "women") * dat$m2[i] + col0(M, "men") * dat$m21[i] + col0(M, "age") * dat$m16[i] + M[, paste0("st[", dat$m1[i], "]")]
        D <- M[, sprintf("d[%d]", i)]; p <- gate(M, dat$m16[i])
        l1 <- log(p) + ldens(dat$m9[i], e1(D, M) + cv, dat$m11[i], M); l2 <- log1p(-p) + ldens(dat$m9[i], e2(D, M) + cv, dat$m11[i], M); mean(1 / (1 + exp(l1 - l2))) })
      alloc[[nm]] <- data.frame(model = nm, run = r, group = seq_len(N), age_ge50 = dat$m16, p_curve2 = p2); rm(M) }
    rm(ch, A); gc(verbose = FALSE)
    cat(sprintf("%s (%s): done in %.1f min\n", nm, r, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  conv <- do.call(rbind, conv); essr <- do.call(rbind, essr); pred <- do.call(rbind, pred); alloc <- do.call(rbind, alloc); rownames(conv) <- rownames(pred) <- NULL
  list(conv = conv, essr = essr, pred = pred, pw_loo = pw_loo, pw_waic = pw_waic, alloc = alloc)
}

## ---- models with the Student-t likelihood (Tables 2-7, D1, D2)
runs <- c(`HME-PL` = "hme_pl_t", `HME-Hill` = "hme_hill_t", `Standard-PL` = "std_pl_t", `Standard-Hill` = "std_hill_t")
ALLP <- c("age", "men", "women", "tau_st", "nu", "bkgd", "bkgd1", "bkgd2", "sl1", "sl2", "sl3", "sl4", "ld1", "ld2",
          "amp", "amp1", "amp2", "eta", "eta1", "eta2", "ed50", "ed1", "ed2", "alpha", "beta")
COMMON <- c("age", "men", "women", "tau_st", "nu")
list2env(summarise_runs(runs, ALLP, COMMON), globalenv())

pairs <- list(c("HME-PL", "Standard-PL"), c("HME-Hill", "Standard-Hill"), c("HME-PL", "HME-Hill"), c("Standard-PL", "Standard-Hill"))
pt <- do.call(rbind, lapply(pairs, function(p) { l <- pw_loo[[p[1]]] - pw_loo[[p[2]]]; a <- pw_waic[[p[1]]] - pw_waic[[p[2]]]
  data.frame(comparison = paste(p[1], "minus", p[2]), loo_diff = sum(l), loo_se = sqrt(N * var(l)), waic_diff = sum(a), waic_se = sqrt(N * var(a))) }))

# posterior summaries and BMD, collected from the tables of 03_stack_chains_bmd.R
post <- do.call(rbind, lapply(names(runs), function(nm) cbind(model = nm, read.csv(sprintf("outputs/tables/%s_params.csv", runs[[nm]])))))
bm <- do.call(rbind, lapply(names(runs), function(nm) { b <- read.csv(sprintf("outputs/tables/%s_bmd.csv", runs[[nm]]))
  cbind(model = nm, b[b$definition == "lognormal" & b$target %in% c("mix", "single"), ]) }))
al <- do.call(rbind, lapply(split(alloc, alloc$model), function(z) data.frame(model = z$model[1], curve1 = sum(z$p_curve2 <= 0.5), curve2 = sum(z$p_curve2 > 0.5),
  curve2_lt50 = sum(z$p_curve2 > 0.5 & z$age_ge50 == 0), curve2_ge50 = sum(z$p_curve2 > 0.5 & z$age_ge50 == 1), n_lt50 = sum(z$age_ge50 == 0), n_ge50 = sum(z$age_ge50 == 1))))

write.csv(conv, file.path(O, "convergence_rhat.csv"), row.names = FALSE); write.csv(essr, file.path(O, "convergence_bmd5_by_chain.csv"), row.names = FALSE)
write.csv(pred, file.path(O, "predictive_accuracy.csv"), row.names = FALSE); write.csv(pt, file.path(O, "predictive_paired.csv"), row.names = FALSE)
write.csv(post, file.path(O, "posterior_summary.csv"), row.names = FALSE); write.csv(bm, file.path(O, "bmd_estimates.csv"), row.names = FALSE)
write.csv(alloc, file.path(O, "allocation_by_group.csv"), row.names = FALSE); write.csv(al, file.path(O, "allocation_counts.csv"), row.names = FALSE)

f2 <- function(x) sprintf("%.2f", x); f1 <- function(x) sprintf("%.1f", x)
md <- c("# Models with the Student-t likelihood: convergence, predictive accuracy, allocation, BMD and posterior summaries", "",
  "## Rank-normalised R-hat over the four chains (as sampled | after label alignment) and chain medians after alignment", "",
  "| model | parameter | kind | as sampled | aligned | chain medians (aligned) |", "|---|---|---|---|---|---|",
  sprintf("| %s | %s | %s | %s | %s | %s |", conv$model, conv$param, conv$kind, f2(conv$rhat_as_sampled), f2(conv$rhat_aligned), conv$chain_medians_aligned), "",
  "## BMD5 by chain (cut-off 1000, BMR 5%): median (5th percentile), bulk ESS, R-hat over the four chains", "",
  "| model | group | chain | weight | BMD5 (BMDL5) | bulk ESS | R-hat (4 chains) |", "|---|---|---|---|---|---|---|",
  sprintf("| %s | %s | %d | %.2f | %s (%s) | %.0f | %s |", essr$model, essr$group, essr$chain, essr$weight, f2(essr$bmd5_median), f2(essr$bmdl5), essr$ess_bulk, f2(essr$rhat_4chains)), "",
  "Minimum bulk ESS of BMD5 over the four strata, chains 1-4:", "",
  sapply(names(runs), function(nm) { z <- essr[essr$model == nm, ]; sprintf("- %s: %s; weights %s", nm, paste(sprintf("%.0f", tapply(z$ess_bulk, z$chain, min)), collapse = "/"),
    paste(sprintf("%.2f", z$weight[z$group == z$group[1]]), collapse = "/")) }), "",
  "## Predictive accuracy (197 groups; stacked over chains)", "",
  "| model | PSIS-LOO (SE) | WAIC (SE) | p_WAIC | groups with Pareto k > 0.7 (by chain) | chains with weight | weights |", "|---|---|---|---|---|---|---|",
  sprintf("| %s | %s (%s) | %s (%s) | %.0f | %.0f (%s) | %s | %s |", pred$model, f1(pred$elpd_loo), f1(pred$se_loo), f1(pred$elpd_waic), f1(pred$se_waic), pred$p_waic, pred$k_gt_0.7,
          pred$k_gt_0.7_by_chain, pred$chains_used, pred$weights), "",
  "## Paired differences in ELPD (SE)", "", "| comparison | PSIS-LOO | WAIC |", "|---|---|---|",
  sprintf("| %s | %+.1f (%.1f) | %+.1f (%.1f) |", pt$comparison, pt$loo_diff, pt$loo_se, pt$waic_diff, pt$waic_se), "",
  "## Groups allocated to each curve (posterior allocation probability of curve 2 > 0.5; stacked pool, label-aligned)", "",
  "| model | curve 1 | curve 2 | curve 2 among <50 | curve 2 among >=50 |", "|---|---|---|---|---|",
  sprintf("| %s | %d | %d | %d of %d | %d of %d |", al$model, al$curve1, al$curve2, al$curve2_lt50, al$n_lt50, al$curve2_ge50, al$n_ge50), "",
  "## BMD (BMDL), lognormal definition, marginal mixture (HME) or the single curve", "",
  "| model | cut-off | BMR | Men <50 | Women <50 | Men >=50 | Women >=50 |", "|---|---|---|---|---|---|---|",
  unlist(lapply(names(runs), function(nm) unlist(lapply(c(1000, 300), function(cc) sapply(c(0.05, 0.10), function(b) { z <- bm[bm$model == nm & bm$cutoff == cc & bm$BMR == b, ]
    z <- z[match(names(profiles), z$group), ]; sprintf("| %s | %d | %d%% | %s |", nm, cc, round(100 * b), paste(sprintf("%.2f (%.2f)", z$BMD, z$BMDL), collapse = " | ")) }))))), "",
  "## Posterior summaries (stacked pool, label-aligned): mean, SD, median, 95% CrI", "",
  "| model | parameter | mean | SD | median | 2.5% | 97.5% |", "|---|---|---|---|---|---|---|",
  sprintf("| %s | %s | %.3f | %.3f | %.3f | %.3f | %.3f |", post$model, post$param, post$mean, post$sd, post$q50, post$q2.5, post$q97.5))
writeLines(md, file.path(O, "SUMMARY_T_MODELS.md")); cat(md, sep = "\n")

## ---- models with the normal likelihood, PL pair and Hill pair, with the Student-t models of the same curve (Tables 6, F2)
for (pair in c("pl", "hill")) {
  runs <- if (pair == "pl") c(`HME-PL, normal` = "hme_pl_normal", `Standard-PL, normal` = "std_pl_normal", `HME-PL` = "hme_pl_t", `Standard-PL` = "std_pl_t") else
                            c(`HME-Hill, normal` = "hme_hill_normal", `Standard-Hill, normal` = "std_hill_normal", `HME-Hill` = "hme_hill_t", `Standard-Hill` = "std_hill_t")
  ALLP <- c("age", "men", "women", "tau_st", "nu", "taub0", "bkgd", "bkgd1", "bkgd2", "sl1", "sl2", "sl3", "sl4", "ld1", "ld2",
            "amp", "amp1", "amp2", "eta", "eta1", "eta2", "ed50", "ed1", "ed2", "alpha", "beta")
  COMMON <- c("age", "men", "women", "tau_st", "nu", "taub0")
  list2env(summarise_runs(runs, ALLP, COMMON), globalenv())

  ref <- read.csv(file.path(O, "predictive_accuracy.csv"))
  for (nm in names(runs)[3:4]) { z <- ref[ref$model == nm, ]; p <- pred[pred$model == nm, ]
    stopifnot(nrow(z) == 1, abs(z$elpd_loo - p$elpd_loo) < 1e-6, abs(z$elpd_waic - p$elpd_waic) < 1e-6) }
  nn <- names(runs)
  pairs <- list(c(nn[1], nn[2]), c(nn[3], nn[4]), c(nn[3], nn[1]), c(nn[4], nn[2]))
  pt <- do.call(rbind, lapply(pairs, function(p) { l <- pw_loo[[p[1]]] - pw_loo[[p[2]]]; w_ <- pw_waic[[p[1]]] - pw_waic[[p[2]]]
    data.frame(comparison = paste(p[1], "minus", p[2]), loo_diff = sum(l), loo_se = sqrt(N * var(l)), waic_diff = sum(w_), waic_se = sqrt(N * var(w_))) }))
  post <- do.call(rbind, lapply(nn[1:2], function(nm) cbind(model = nm, read.csv(sprintf("outputs/tables/%s_params.csv", runs[[nm]])))))
  bm <- do.call(rbind, lapply(nn[1:2], function(nm) { b_ <- read.csv(sprintf("outputs/tables/%s_bmd.csv", runs[[nm]]))
    cbind(model = nm, b_[b_$definition == "lognormal" & b_$target %in% c("mix", "single"), ]) }))
  al <- do.call(rbind, lapply(split(alloc, alloc$model), function(z) data.frame(model = z$model[1], curve1 = sum(z$p_curve2 <= 0.5), curve2 = sum(z$p_curve2 > 0.5),
    curve2_lt50 = sum(z$p_curve2 > 0.5 & z$age_ge50 == 0), curve2_ge50 = sum(z$p_curve2 > 0.5 & z$age_ge50 == 1))))
  sfx <- sprintf("_%snormal.csv", pair)
  write.csv(conv, file.path(O, paste0("convergence_rhat", sfx)), row.names = FALSE); write.csv(essr, file.path(O, paste0("convergence_bmd5_by_chain", sfx)), row.names = FALSE)
  write.csv(pred, file.path(O, paste0("predictive_accuracy", sfx)), row.names = FALSE); write.csv(pt, file.path(O, paste0("predictive_paired", sfx)), row.names = FALSE)
  write.csv(post, file.path(O, paste0("posterior_summary", sfx)), row.names = FALSE); write.csv(bm, file.path(O, paste0("bmd_estimates", sfx)), row.names = FALSE)
  write.csv(al, file.path(O, paste0("allocation_counts", sfx)), row.names = FALSE)

  f2 <- function(x) sprintf("%.2f", x); f1 <- function(x) sprintf("%.1f", x); cn <- conv[conv$model %in% nn[1:2], ]; en <- essr[essr$model %in% nn[1:2], ]
  md <- c(sprintf("# Normal-likelihood pair, %s", pair), "",
    "## Predictive accuracy (197 groups; stacked over chains)", "",
    "| model | PSIS-LOO (SE) | WAIC (SE) | p_WAIC | groups with Pareto k > 0.7 (by chain) | chains with weight | weights |", "|---|---|---|---|---|---|---|",
    sprintf("| %s | %s (%s) | %s (%s) | %.0f | %.0f (%s) | %s | %s |", pred$model, f1(pred$elpd_loo), f1(pred$se_loo), f1(pred$elpd_waic), f1(pred$se_waic), pred$p_waic, pred$k_gt_0.7,
            pred$k_gt_0.7_by_chain, pred$chains_used, pred$weights), "",
    "## Paired differences in ELPD (SE)", "", "| comparison | PSIS-LOO | WAIC |", "|---|---|---|",
    sprintf("| %s | %+.1f (%.1f) | %+.1f (%.1f) |", pt$comparison, pt$loo_diff, pt$loo_se, pt$waic_diff, pt$waic_se), "",
    "## Rank-normalised R-hat over the four chains, normal-likelihood models (as sampled | after label alignment)", "",
    "| model | parameter | as sampled | aligned | chain medians (aligned) |", "|---|---|---|---|---|",
    sprintf("| %s | %s | %s | %s | %s |", cn$model, cn$param, f2(cn$rhat_as_sampled), f2(cn$rhat_aligned), cn$chain_medians_aligned), "",
    "## BMD5 by chain, normal-likelihood models (cut-off 1000, BMR 5%): median (5th percentile), bulk ESS, R-hat over the four chains", "",
    "| model | group | chain | weight | BMD5 (BMDL5) | bulk ESS | R-hat (4 chains) |", "|---|---|---|---|---|---|---|",
    sprintf("| %s | %s | %d | %.2f | %s (%s) | %.0f | %s |", en$model, en$group, en$chain, en$weight, f2(en$bmd5_median), f2(en$bmdl5), en$ess_bulk, f2(en$rhat_4chains)), "",
    "## Groups allocated to each curve (posterior allocation probability of curve 2 > 0.5)", "",
    sprintf("- %s: curve 1 %d, curve 2 %d (curve 2 among <50: %d, among >=50: %d)", al$model, al$curve1, al$curve2, al$curve2_lt50, al$curve2_ge50), "",
    "## BMD (BMDL), normal-likelihood models, lognormal definition", "", "| model | cut-off | BMR | Men <50 | Women <50 | Men >=50 | Women >=50 |", "|---|---|---|---|---|---|---|",
    unlist(lapply(nn[1:2], function(nm) unlist(lapply(c(1000, 300), function(cc) sapply(c(0.05, 0.10), function(b_) { z <- bm[bm$model == nm & bm$cutoff == cc & bm$BMR == b_, ]
      z <- z[match(names(profiles), z$group), ]; sprintf("| %s | %d | %d%% | %s |", nm, cc, round(100 * b_), paste(sprintf("%.2f (%.2f)", z$BMD, z$BMDL), collapse = " | ")) }))))), "",
    "## Posterior summaries, normal-likelihood models (stacked pool, label-aligned): mean, SD, median, 95% CrI", "",
    "| model | parameter | mean | SD | median | 2.5% | 97.5% |", "|---|---|---|---|---|---|---|",
    sprintf("| %s | %s | %.3f | %.3f | %.3f | %.3f | %.3f |", post$model, post$param, post$mean, post$sd, post$q50, post$q2.5, post$q97.5))
  writeLines(md, file.path(O, sprintf("NORMAL_PAIR_%s.md", pair))); cat(md, sep = "\n")
}
