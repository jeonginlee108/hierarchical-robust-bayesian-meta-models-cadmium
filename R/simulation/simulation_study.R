# Section 5.5 (Table 8) and Appendix H (Tables H1, H2): simulation study, scenarios A (one curve), B (two curves) and C (two curves, normal errors, 0/10/20% outlying groups).
# 20 data sets per scenario; each fit has 4 chains, burn-in 1,400,000, 3,000 draws (thin 60), stacking. Truth from the fitted std_hill_t and hme_hill_t chains.
# Usage: SIM_STAGE=A Rscript R/simulation/simulation_study.R run   (stages A, B, C or all)   then   Rscript R/simulation/simulation_study.R summarise
# Output: outputs/simulation/*.rds (one file per fit), outputs/tables/simulation_*.csv, SIMULATION.md.
suppressMessages({ library(rjags); library(parallel); library(loo) })
mode <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "run"
source("R/functions.R")
NCH <- as.integer(Sys.getenv("SIM_CHAINS", "4")); NBURN <- as.integer(Sys.getenv("SIM_BURN", "1400000"))
NPOST <- as.integer(Sys.getenv("SIM_NPOST", "3000")); NTHIN <- as.integer(Sys.getenv("SIM_THIN", "60"))
settings <- list(nburn = NBURN, npost = NPOST, nthin = NTHIN)
SIGMA_W <- median(sw_boot); SHIFT <- 1.5
v <- readRDS("outputs/data/analysis_data.rds"); dat0 <- v$dat; N <- length(dat0$m9); TAUD0 <- v$taud0_fixed; stopifnot(N == 197)
models <- list(hme_hill_t = list(model = "models/main/hme_hill_t.txt", hme = TRUE),
               std_hill_t = list(model = "models/main/std_hill_t.txt", hme = FALSE),
               hme_hill_normal = list(model = "models/normal/hme_hill_normal.txt", hme = TRUE))

# true parameters: posterior medians of the fitted Standard-Hill model (scenario A) and of the HME-Hill chain with the largest stacking weight (scenarios B, C)
med <- function(M) t(as.matrix(apply(M[, !grepl("^(st|d|z|mu0|mu01|mu02)\\[", colnames(M)), drop = FALSE], 2, median)))
truthA <- med(do.call(rbind, lapply(1:4, function(k) readRDS(sprintf("outputs/fits/std_hill_t_ch%d.rds", k))$samples)))
wst <- read.csv("outputs/tables/hme_hill_t_stack.csv"); kB <- wst$chain[which.max(wst$weight)]
truthB <- med(align(readRDS(sprintf("outputs/fits/hme_hill_t_ch%d.rds", kB))$samples))
RM <- as.integer(Sys.getenv("SIM_REPS_AB", "20")); RC <- as.integer(Sys.getenv("SIM_REPS_C", "20"))
scen <- data.frame(scenario = c("A", "B", "C0", "C10", "C20"), stage = c("A", "B", "C", "C", "C"), truth = c("A", "B", "B", "B", "B"),
                   noise = c("t", "t", "normal", "normal", "normal"), frac = c(0, 0, 0, 0.10, 0.20),
                   reps = c(RM, RM, RC, RC, RC), stringsAsFactors = FALSE)
scen_models <- list(A = c("hme_hill_t", "std_hill_t"), B = c("hme_hill_t", "std_hill_t"), C0 = c("hme_hill_t", "hme_hill_normal"), C10 = c("hme_hill_t", "hme_hill_normal"), C20 = c("hme_hill_t", "hme_hill_normal"))
STAGE <- Sys.getenv("SIM_STAGE", "all")
run_scen <- if (STAGE == "all") scen$scenario else scen$scenario[scen$stage %in% strsplit(STAGE, ",")[[1]]]; stopifnot(length(run_scen) > 0)
groups <- list(women_ge50 = c(0, 1, 1), men_lt50 = c(1, 0, 0))

# exceedance probability and BMD5 with sigma_w fixed at the median of its bootstrap distribution
risk_fun <- function(M, m_, f_, a_, c = 1000) {
  cov <- col0(M, "men") * m_ + col0(M, "women") * f_ + col0(M, "age") * a_; S <- function(mu) pnorm((log(c) - mu) / SIGMA_W, lower.tail = FALSE)
  if (is_hme(M)) { pz <- gate(M, a_); function(dd) pz * S(e1(dd, M) + cov) + (1 - pz) * S(e2(dd, M) + cov) } else function(dd) S(curve1(dd, M) + cov)
}
bmd_fix <- function(M, m_, f_, a_, BMR = 0.05) {
  Pd <- risk_fun(M, m_, f_, a_); n <- nrow(M)
  P0 <- Pd(rep(X0, n)); tgt <- P0 + BMR * (1 - P0); a <- rep(X0, n); b <- rep(6, n)
  for (it in 1:60) { mid <- (a + b) / 2; up <- Pd(mid) >= tgt; b <- ifelse(up, mid, b); a <- ifelse(up, a, mid) }
  unname(exp((a + b) / 2))
}
mean_curve <- function(M, x, m_, f_, a_) {
  cov <- col0(M, "men") * m_ + col0(M, "women") * f_ + col0(M, "age") * a_; dd <- rep(x, nrow(M))
  if (is_hme(M)) { pz <- gate(M, a_); pz * e1(dd, M) + (1 - pz) * e2(dd, M) + cov } else curve1(dd, M) + cov
}
TR <- list(A = truthA, B = truthB)
truth_bmd <- function(tr, g) bmd_fix(TR[[tr]], g[1], g[2], g[3])
est_names <- function(model, tr, nz) c("women", "men", "age", if (model != "hme_hill_normal" && nz == "t") "nu", if (model == "hme_hill_normal" && nz == "normal") "taub0", "tau_st",
  if (model %in% c("hme_hill_t", "hme_hill_normal") && tr == "B") c("bkgd1", "amp1", "eta1", "ed1", "bkgd2", "amp2", "eta2", "ed2"), if (model == "std_hill_t" && tr == "A") c("bkgd", "amp", "eta", "ed50"))
estimands <- function(M, model, tr, nz) {
  out <- M[, est_names(model, tr, nz), drop = FALSE]
  for (gn in names(groups)) { g <- groups[[gn]]; for (u in c(1, 3, 10)) out <- cbind(out, setNames(data.frame(mean_curve(M, log(u), g[1], g[2], g[3])), sprintf("curve_%s_u%d", gn, u))) }
  if (is_hme(M) && tr == "B") out <- cbind(out, p_main_lt50 = gate(M, 0), p_main_ge50 = gate(M, 1))
  as.matrix(out)
}
truth_est <- function(model, tr, nz) { T <- TR[[tr]]; if (nz == "normal") T <- cbind(T, taub0 = 1); nm <- est_names(model, tr, nz); out <- T[, nm, drop = FALSE]
  for (gn in names(groups)) { g <- groups[[gn]]; for (u in c(1, 3, 10)) out <- cbind(out, setNames(data.frame(mean_curve(T, log(u), g[1], g[2], g[3])), sprintf("curve_%s_u%d", gn, u))) }
  if (model %in% c("hme_hill_t", "hme_hill_normal") && tr == "B") out <- cbind(out, p_main_lt50 = gate(T, 0), p_main_ge50 = gate(T, 1))
  as.matrix(out)
}

# one data set: the design of the analysis data is kept, the study effects, the allocation, the responses and the observed log UCd are generated
gen <- function(sc, seed) {
  set.seed(seed); s <- scen[scen$scenario == sc, ]; T <- TR[[s$truth]][1, ]
  st <- rnorm(J, 0, 1 / sqrt(T["tau_st"])); d_true <- dat0$m6
  cov <- T["women"] * dat0$m2 + T["men"] * dat0$m21 + T["age"] * dat0$m16 + st[dat0$m1]; z <- rep(NA, N)
  if (s$truth == "A") mu <- hill(d_true, T["bkgd"], T["amp"], T["eta"], T["ed50"]) + cov else {
    p <- plogis(T["alpha"] + T["beta"] * dat0$m16)
    c1 <- hill(d_true, T["bkgd1"], T["amp1"], T["eta1"], T["ed1"]); c2 <- hill(d_true, T["bkgd2"], T["amp2"], T["eta2"], T["ed2"])
    z <- rbinom(N, 1, p); mu <- ifelse(z == 1, c1, c2) + cov }
  y <- mu + (if (s$noise == "t") rt(N, df = T["nu"]) else rnorm(N)) / sqrt(dat0$m11)
  cont <- rep(0, N); if (s$frac > 0) { k <- sample(N, round(s$frac * N)); cont[k] <- sample(c(-SHIFT, SHIFT), length(k), replace = TRUE); y <- y + cont }
  x <- d_true + rnorm(N, 0, 1 / sqrt(dat0$m8 * TAUD0))
  d <- dat0; d$m9 <- unname(y); d$m6 <- unname(x); list(dat = d, z = z, contaminated = cont != 0)
}
tag1 <- function(hme) sprintf("_b%dk%s", NBURN %/% 1000L, if (NPOST == 3000 && NTHIN == 60) "" else sprintf("_n%dt%d", NPOST, NTHIN))
TAG <- sapply(models, function(m) tag1(m$hme))
ofile <- function(sc, mv, rep) sprintf("outputs/simulation/%s_%s_r%03d%s.rds", sc, mv, rep, TAG[mv])
burn_of <- function(mod) NBURN

ST_USED <- sprintf("st[%d]", sort(unique(dat0$m1)))
mon_of <- function(mod) c(intersect(c("age", "men", "women", "bkgd", "bkgd1", "bkgd2", "nu", "taub0", "taud0", "tau_st", "alpha", "beta",
                                      "amp1", "eta1", "ed1", "amp2", "eta2", "ed2", "amp", "eta", "ed50"), all_names(mod$model)), ST_USED, if (mod$hme) "z")
new_chain <- function(mod, d, lo, hi, seed) {
  jd <- c(d, list(N = N, J = J, x0 = X0, taud0_fixed = TAUD0)); if (mod$hme) jd <- c(jd, list(ed_lo = lo + 2.66, ed_hi = 7))
  jags.model(mod$model, data = jd, inits = list(make_inits(list(model = mod$model, dat = d, hme = mod$hme), seed, lo, hi)), n.chains = 1, quiet = TRUE)
}
draw <- function(jm, mod, n, thin) as.matrix(coda.samples(jm, mon_of(mod), n * thin, thin = thin, progress.bar = "none")[[1]])
chain_seed <- function(jb, mod, cc) jb$seed_data * 10 + cc + if (mod$hme) 0 else 5

# stacking of the chains, BMD5 of the two subgroups, allocation agreement and parameter estimates of one fit
post <- function(ch, d, jb, tr, g, mod) {
  K <- length(ch); w <- 1; nz <- scen$noise[scen$scenario == jb$scenario]
  lpd <- matrix(sapply(ch, function(M) { L <- loglikC(M[seq(2, nrow(M), by = 2), , drop = FALSE], d)
      suppressWarnings(loo(L, r_eff = relative_eff(exp(L), chain_id = rep(1, nrow(L)))))$pointwise[, "elpd_loo"] }), ncol = K)
  if (K > 1) w <- as.numeric(stacking_weights(lpd))
  elpd <- sum(apply(lpd, 1, function(v) { mx <- max(v); mx + log(sum(w * exp(v - mx))) }))
  set.seed(jb$seed_data + 7); n_k <- as.vector(rmultinom(1, nrow(ch[[1]]), w))
  pool <- do.call(rbind, lapply(seq_len(K), function(cc) if (n_k[cc]) { A <- align(ch[[cc]]); A[sample(nrow(A), n_k[cc], TRUE), !grepl("^(st|z)\\[", colnames(A)), drop = FALSE] }))
  out <- list(); cb <- list()
  for (gn in names(groups)) { gg <- groups[[gn]]; bd <- bmd_fix(pool, gg[1], gg[2], gg[3])
    bv <- matrix(sapply(ch, function(M) bmd_fix(M[seq(5, nrow(M), by = 5), , drop = FALSE], gg[1], gg[2], gg[3])), ncol = K)
    bk <- apply(bv, 2, median); cb[[gn]] <- bk; rh <- if (K > 1) posterior::rhat(log(bv)) else NA_real_
    out[[gn]] <- data.frame(scenario = jb$scenario, rep = jb$rep, model = jb$model, group = gn, truth = truth_bmd(tr, gg), bmd = median(bd),
                            bmdl = unname(quantile(bd, .05)), q95 = unname(quantile(bd, .95)), chain_bmd_min = min(bk), chain_bmd_max = max(bk), rhat = rh) }
  o <- do.call(rbind, out); o$max_weight <- max(w); o$alloc_acc <- NA; o$elpd <- elpd
  if (mod$hme && tr == "B") {
    pm <- Reduce(`+`, lapply(seq_len(K), function(cc) { M <- ch[[cc]]; sw <- gate(M, 0) < 0.5; Z <- M[, paste0("z[", seq_len(N), "]")]
      Z[sw, ] <- 1 - Z[sw, ]; w[cc] * colMeans(Z) })); o$alloc_acc <- mean((pm > 0.5) == (g$z == 1)) }
  E <- estimands(pool, jb$model, tr, nz); te <- truth_est(jb$model, tr, nz); stopifnot(identical(colnames(E), colnames(te)))
  pr <- data.frame(scenario = jb$scenario, rep = jb$rep, model = jb$model, estimand = colnames(E), truth = unname(te[1, ]), est = apply(E, 2, median),
                   q05 = apply(E, 2, quantile, .05), q95 = apply(E, 2, quantile, .95), row.names = NULL)
  list(bmd = o, par = pr, w = w, chain_bmd = cb)
}

fit_one <- function(k) {
  jb <- jobs[k, ]; mod <- models[[jb$model]]; tr <- scen$truth[scen$scenario == jb$scenario]; t0 <- Sys.time()
  res <- tryCatch({
    g <- gen(jb$scenario, jb$seed_data); d <- g$dat; lo <- unname(quantile(d$m6, 0.05)); hi <- unname(quantile(d$m6, 0.95))
    ch <- lapply(seq_len(NCH), function(cc) { jm <- new_chain(mod, d, lo, hi, chain_seed(jb, mod, cc)); update(jm, burn_of(mod), progress.bar = "none")
      draw(jm, mod, settings$npost, settings$nthin) })
    r <- post(ch, d, jb, tr, g, mod); r$bmd$minutes <- as.numeric(difftime(Sys.time(), t0, units = "mins")); r$burn <- burn_of(mod); r
  }, error = function(e) list(error = conditionMessage(e), scenario = jb$scenario, rep = jb$rep, model = jb$model))
  f <- ofile(jb$scenario, jb$model, jb$rep); saveRDS(res, paste0(f, ".tmp")); file.rename(paste0(f, ".tmp"), f); "done"
}
jobs <- do.call(rbind, lapply(which(scen$scenario %in% run_scen), function(i)
  expand.grid(model = scen_models[[scen$scenario[i]]], rep = seq_len(scen$reps[i]), scenario = scen$scenario[i], stringsAsFactors = FALSE)))
jobs$seed_data <- 4e5 + 1e4 * match(jobs$scenario, scen$scenario) + jobs$rep
jobs <- jobs[order(jobs$rep, match(jobs$scenario, scen$scenario), jobs$model != "hme_hill_t"), ]

if (mode == "run") {
  dir.create("outputs/simulation", showWarnings = FALSE, recursive = TRUE)
  cat(sprintf("stage %s (%s) | truth B = hme_hill_t chain %d | sigma_w %.4f | chains per fit %d | burn-in %d, every model | %d draws (thin %d) | BMD5 truths (women >=50 / men <50): %s\n",
              STAGE, paste(run_scen, collapse = " "), kB, SIGMA_W, NCH, burn_of(models$hme_hill_t), settings$npost, settings$nthin,
              paste(sapply(c("A", "B"), function(tr) sprintf("%s %.2f / %.2f", tr, truth_bmd(tr, groups[[1]]), truth_bmd(tr, groups[[2]]))), collapse = "; ")))
  todo <- which(!file.exists(ofile(jobs$scenario, jobs$model, jobs$rep))); cat("fits to run:", length(todo), "of", nrow(jobs), "\n")
  t0 <- Sys.time(); invisible(mclapply(todo, fit_one, mc.cores = as.integer(Sys.getenv("RUN_CORES", "4")), mc.preschedule = FALSE))
  cat(sprintf("simulation fits done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
if (mode == "summarise") {
  f <- unlist(lapply(names(models), function(m) list.files("outputs/simulation", sprintf("_%s_r[0-9]+%s\\.rds$", m, TAG[[m]]), full.names = TRUE))); R <- lapply(f, readRDS)
  err <- Filter(function(r) !is.null(r$error), R); ok <- Filter(function(r) is.null(r$error), R)
  S <- do.call(rbind, lapply(ok, `[[`, "bmd")); P <- do.call(rbind, lapply(ok, `[[`, "par"))
  write.csv(S, "outputs/tables/simulation_reps.csv", row.names = FALSE); write.csv(P, "outputs/tables/simulation_param_reps.csv", row.names = FALSE)
  agg <- do.call(rbind, lapply(split(S, list(S$scenario, S$model, S$group), drop = TRUE), function(z) { cv <- mean(z$bmdl <= z$truth & z$truth <= z$q95); lb <- log(z$bmd / z$truth)
    data.frame(scenario = z$scenario[1], model = z$model[1], group = z$group[1], reps = nrow(z), truth = z$truth[1], median_bmd = median(z$bmd), log_bias = mean(lb),
               bias_pct = 100 * (exp(mean(lb)) - 1), rmse_log = sqrt(mean(lb^2)), coverage90 = cv, mcse_cov = sqrt(cv * (1 - cv) / nrow(z)), p_bmdl_below = mean(z$bmdl < z$truth),
               alloc_acc = mean(z$alloc_acc), max_weight = mean(z$max_weight), chain_spread = median(z$chain_bmd_max / z$chain_bmd_min), rhat_median = median(z$rhat, na.rm = TRUE),
               rhat_over_1.1 = mean(z$rhat > 1.1, na.rm = TRUE), minutes = mean(z$minutes)) }))
  agg <- agg[order(match(agg$scenario, scen$scenario), agg$group, agg$model), ]; write.csv(agg, "outputs/tables/simulation_summary.csv", row.names = FALSE)
  pa <- do.call(rbind, lapply(split(P, list(P$scenario, P$model, P$estimand), drop = TRUE), function(z) { cv <- mean(z$q05 <= z$truth & z$truth <= z$q95)
    data.frame(scenario = z$scenario[1], model = z$model[1], estimand = z$estimand[1], reps = nrow(z), truth = z$truth[1], mean_est = mean(z$est), bias = mean(z$est - z$truth),
               rmse = sqrt(mean((z$est - z$truth)^2)), coverage90 = cv, mcse_cov = sqrt(cv * (1 - cv) / nrow(z))) }))
  pa <- pa[order(match(pa$scenario, scen$scenario), pa$model, pa$estimand), ]; write.csv(pa, "outputs/tables/simulation_params.csv", row.names = FALSE)
  out <- c("# Simulation study",
           sprintf("Fits summarised: %d, failed: %d. Chains per fit %d, burn-in %d for every model, %d draws (thin %d). Truth B = hme_hill_t chain %d; sigma_w %.4f.",
                   length(ok), length(err), NCH, burn_of(models$hme_hill_t), settings$npost, settings$nthin, kB, SIGMA_W), "", "## BMD5 (c 1000, lognormal)", "",
           "| world | group | model | reps | truth | median | bias % | RMSE (log) | coverage 90% (MC SE) | P(BMDL < truth) | allocation | max weight | chain spread | R-hat median | share R-hat > 1.1 |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|",
           sprintf("| %s | %s | %s | %d | %.2f | %.2f | %+.1f | %.3f | %.2f (%.2f) | %.2f | %s | %.2f | %.2f | %.2f | %.2f |", agg$scenario, agg$group, agg$model, agg$reps, agg$truth, agg$median_bmd, agg$bias_pct,
                   agg$rmse_log, agg$coverage90, agg$mcse_cov, agg$p_bmdl_below, ifelse(is.na(agg$alloc_acc), "-", sprintf("%.2f", agg$alloc_acc)), agg$max_weight, agg$chain_spread,
                   agg$rhat_median, agg$rhat_over_1.1))
  W <- S[S$group == "women_ge50", c("scenario", "rep", "model", "elpd")]
  cmp <- do.call(rbind, lapply(list(c("hme_hill_t", "std_hill_t"), c("hme_hill_t", "hme_hill_normal")), function(p) { m <- merge(W[W$model == p[1], ], W[W$model == p[2], ], by = c("scenario", "rep"))
    if (!nrow(m)) return(NULL); m$diff <- m$elpd.x - m$elpd.y
    do.call(rbind, lapply(split(m, m$scenario), function(z) data.frame(world = z$scenario[1], comparison = paste(p, collapse = " - "), reps = nrow(z),
      mean_diff = mean(z$diff), sd_diff = if (nrow(z) > 1) sd(z$diff) else NA_real_, share_first_higher = mean(z$diff > 0)))) }))
  if (!is.null(cmp)) { cmp <- cmp[order(match(cmp$world, scen$scenario)), ]; write.csv(cmp, "outputs/tables/simulation_loo.csv", row.names = FALSE)
    out <- c(out, "", "## PSIS-LOO of the stacked chains: difference between the models fitted to the same data set", "",
             "| world | comparison | reps | mean difference | SD over data sets | share of data sets where the first model is higher |", "|---|---|---|---|---|---|",
             sprintf("| %s | %s | %d | %+.1f | %.1f | %.2f |", cmp$world, cmp$comparison, cmp$reps, cmp$mean_diff, cmp$sd_diff, cmp$share_first_higher)) }
  if (length(err)) out <- c(out, "", "Errors:", unique(sapply(err, function(r) sprintf("- %s %s: %s", r$scenario, r$model, r$error))))
  writeLines(out, "outputs/tables/SIMULATION.md"); cat(out, sep = "\n")
}
