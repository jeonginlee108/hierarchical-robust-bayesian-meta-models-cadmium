# Fits every model of the manuscript with JAGS: the four models with the Student-t likelihood and their normal-likelihood counterparts
# (Tables 2-7), the sensitivity analyses (Appendix F) and the prior settings (Appendix F, Table F3).
# Each run: 4 chains from random initial values, 200,000 + 1,200,000 iterations discarded (burn-in 1,400,000), then 10,000 draws kept (thin 60).
# Output: outputs/fits/<run>_ch<k>.rds. A finished chain is skipped when the script is started again.
# Usage (from the repository root): Rscript R/02_fit_models.R [only=RUN1,RUN2]     (RUN_CORES = number of chains run at once, default 4)
suppressMessages({ library(rjags); library(parallel) })
source("R/functions.R")
args <- commandArgs(TRUE)
only <- sub("^only=", "", grep("^only=", args, value = TRUE)); only <- if (length(only)) strsplit(only, ",")[[1]] else character(0)
v <- readRDS("outputs/data/analysis_data.rds"); ve <- readRDS("outputs/data/analysis_data_efsa.rds"); vg <- readRDS("outputs/data/analysis_data_gate.rds")
stopifnot(length(v$dat$m9) == 197, length(ve$dat$m9) == 137, isTRUE(all.equal(ve$taud0_fixed, v$taud0_fixed)), isTRUE(all.equal(vg$dat$m9, v$dat$m9)))
TAUD0_FIXED <- v$taud0_fixed
settings <- list(nburn = 200000, npost = 30000, nthin = 60, keep = 10000)

# run = list(model file, data, HME or single curve, seed of chain k = seed0 + k)
run <- function(model, dat, hme, seed0) list(model = file.path("models", model), dat = dat, hme = hme, seed0 = seed0)
runs <- list(
  hme_hill_t          = run("main/hme_hill_t.txt",          v$dat,  TRUE,  110100),
  std_hill_t          = run("main/std_hill_t.txt",          v$dat,  FALSE, 110200),
  hme_pl_t            = run("main/hme_pl_t.txt",            v$dat,  TRUE,  139000),
  std_pl_t            = run("main/std_pl_t.txt",            v$dat,  FALSE, 140000),
  hme_hill_normal     = run("normal/hme_hill_normal.txt",     v$dat,  TRUE,  110500),
  std_hill_normal     = run("normal/std_hill_normal.txt",     v$dat,  FALSE, 110600),
  hme_pl_normal       = run("normal/hme_pl_normal.txt",       v$dat,  TRUE,  141000),
  std_pl_normal       = run("normal/std_pl_normal.txt",       v$dat,  FALSE, 142000),
  sens_efsa             = run("main/hme_hill_t.txt",            ve$dat, TRUE, 113500),
  sens_age_gate_only    = run("sensitivity/sens_age_gate_only.txt",    v$dat,  TRUE, 111000),
  sens_age_experts_only = run("sensitivity/sens_age_experts_only.txt", v$dat,  TRUE, 111100),
  sens_gate_dose        = run("sensitivity/sens_gate_dose.txt",        vg$dat, TRUE, 120500),
  sens_noninformative   = run("sensitivity/sens_noninformative.txt",   v$dat,  TRUE, 113200))
grid <- c(wi_amp_half = 111700, wi_amp_double = 111800, wi_bkgd_half = 111900, wi_bkgd_double = 112000, wi_cov_half = 112100, wi_cov_double = 112200,
          wi_eta_half = 112300, wi_eta_double = 112400, wi_tau_gamma0001 = 112500, wi_tau_gamma01 = 112600, wi_gate_sd1 = 112700, wi_gate_sd5 = 112800,
          wi_tau_halfcauchy = 112900, wi_nu_gamma21 = 113000, wi_nu_uniform = 113100,
          noninf_tau_gamma0001 = 111200, noninf_tau_gamma01 = 111300, noninf_tau_halfcauchy = 111400, noninf_nu_gamma21 = 111500, noninf_nu_uniform = 111600)
for (g in names(grid)) runs[[paste0("prior_", g)]] <- run(file.path("prior_sensitivity", paste0(g, ".txt")), v$dat, TRUE, grid[[g]])
stopifnot(length(runs) == 33, all(file.exists(sapply(runs, `[[`, "model"))))

jobs <- do.call(rbind, lapply(names(runs), function(n) data.frame(run = n, chain = 1:4, stringsAsFactors = FALSE)))
jobs$seed <- sapply(seq_len(nrow(jobs)), function(k) runs[[jobs$run[k]]]$seed0 + jobs$chain[k])
if (length(only)) { stopifnot(all(only %in% names(runs))); jobs <- jobs[jobs$run %in% only, ] }
dir.create("outputs/fits", showWarnings = FALSE, recursive = TRUE); dir.create("outputs/logs", showWarnings = FALSE, recursive = TRUE)
sv <- function(obj, path) { tmp <- paste0(path, ".tmp"); saveRDS(obj, tmp); stopifnot(file.rename(tmp, path)) }

run_job <- function(k) {
  jb <- jobs[k, ]; r <- runs[[jb$run]]; tag <- sprintf("%s_ch%d", jb$run, jb$chain)
  f <- file.path("outputs/fits", paste0(tag, ".rds")); lg <- file.path("outputs/logs", paste0("fit_", tag, ".log"))
  if (file.exists(f) && file.exists(lg) && grepl("^OK", readLines(lg, warn = FALSE)[1])) return(sprintf("SKIP %s (already done)", tag))
  t0 <- Sys.time()
  res <- tryCatch({
    lo <- unname(quantile(r$dat$m6, 0.05)); hi <- unname(quantile(r$dat$m6, 0.95))
    mtxt <- paste(readLines(r$model, warn = FALSE), collapse = "\n")
    jd <- c(r$dat[setdiff(names(r$dat), "dc")], list(N = length(r$dat$m9), J = J, x0 = X0))
    if (grepl("\\bdc\\b", mtxt)) jd$dc <- r$dat$dc
    if (grepl("\\bed_lo\\b", mtxt)) jd <- c(jd, list(ed_lo = lo + 2.66, ed_hi = 7))      # range of the half-maximal doses of the Hill experts
    if (grepl("\\bbp_lo\\b", mtxt)) jd <- c(jd, list(bp_lo = lo, bp_hi = hi))            # range of the breakpoints
    if (grepl("taud0_fixed", mtxt)) jd$taud0_fixed <- TAUD0_FIXED
    ini <- make_inits(r, jb$seed, lo, hi)
    mon <- c(intersect(c("age", "men", "women", "bkgd", "bkgd1", "bkgd2", "nu", "taub0", "taud0", "tau_st", "alpha", "beta", "sd_st",
                         "amp1", "eta1", "ed1", "amp2", "eta2", "ed2", "amp", "eta", "ed50", "sl1", "sl2", "sl3", "sl4", "ld1", "ld2", "gd"), all_names(r$model)),
             "st", "d", if (r$hme) c("z", "mu01", "mu02") else "mu0")
    jm <- jags.model(r$model, data = jd, inits = list(ini), n.chains = 1, quiet = TRUE)
    update(jm, n.iter = settings$nburn, progress.bar = "none")
    s <- coda.samples(jm, mon, n.iter = settings$npost * settings$nthin, thin = settings$nthin, progress.bar = "none")
    S <- as.matrix(s[[1]]); rm(s); stopifnot(nrow(S) == settings$npost)
    i1 <- settings$npost - settings$keep + 1
    sv(list(samples = S[i1:settings$npost, , drop = FALSE],
            meta = list(run = jb$run, model_file = r$model, chain = jb$chain, seed = jb$seed, settings = settings, taud0_fixed = TAUD0_FIXED,
                        x0 = X0, J = J, bp_lo = lo, bp_hi = hi, N = length(r$dat$m9), inits = ini[setdiff(names(ini), "d")], started = t0, finished = Sys.time())), f)
    sprintf("OK %s %.1f min", tag, as.numeric(difftime(Sys.time(), t0, units = "mins")))
  }, error = function(e) sprintf("FAILED %s: %s", tag, conditionMessage(e)))
  writeLines(res, lg); res
}
cat("jobs:", nrow(jobs), "| runs", length(unique(jobs$run)), "| taud0_fixed", round(TAUD0_FIXED, 4), "| groups", length(v$dat$m9), "\n")
out <- mclapply(seq_len(nrow(jobs)), run_job, mc.cores = as.integer(Sys.getenv("RUN_CORES", "4")), mc.preschedule = FALSE)
cat(unlist(out), sep = "\n")
