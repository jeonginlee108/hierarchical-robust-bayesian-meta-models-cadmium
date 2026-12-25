# Table 6: 10-fold cross-validation in which whole studies are left out, for one pair of models (HME and single curve).
# Each fold is refitted with the settings of the data analysis (4 chains, burn-in 1,400,000, 10,000 draws, thin 60) and the chains are stacked.
# Usage: Rscript R/model_comparison/cross_validation.R fit pair=hill   then   Rscript R/model_comparison/cross_validation.R score pair=hill     (pairs: hill, hillN, pl, plN; N = normal likelihood)
# Output: outputs/tables/kfold_<pair>_study_elpd.csv, kfold_<pair>_weights.csv, KFOLD_<PAIR>.md.
suppressMessages({ library(rjags); library(parallel); library(loo) })
args <- commandArgs(TRUE); mode <- if (length(args)) args[1] else "fit"
pair <- sub("^pair=", "", grep("^pair=", args, value = TRUE)); stopifnot(length(pair) == 1, pair %in% c("hill", "hillN", "pl", "plN"))
source("R/functions.R")
K <- 10; REPS <- as.integer(Sys.getenv("KFOLD_REPS", "20")); THIN_SCORE <- 2
settings <- list(nburn = 1400000, npost = 10000, nthin = 60)
v <- readRDS("outputs/data/analysis_data.rds"); dat <- v$dat; m <- v$m; N <- length(dat$m9); TAUD0_FIXED <- v$taud0_fixed
stopifnot(N == 197, all(dat$m1 == m$studycode), all(sapply(dat, length) == N))
# folds: studies ordered by their number of participants and assigned in a serpentine order
tot <- sort(tapply(m$b2_N, m$studycode, sum), decreasing = TRUE)
fold_of_study <- setNames(rep(c(1:K, K:1), length.out = length(tot)), names(tot)); fold <- unname(fold_of_study[as.character(m$studycode)])
stopifnot(length(tot) == 42, !anyNA(fold))
PAIRS <- list(
  hill  = list(seed_base = 130000, label = "single Hill", tag = "hill",
               models = list(hme_hill_t = list(model = "models/main/hme_hill_t.txt", hme = TRUE),
                             std_hill_t = list(model = "models/main/std_hill_t.txt",     hme = FALSE))),
  hillN = list(seed_base = 150000, label = "single Hill (normal)", tag = "hillN",
               models = list(hme_hill_normal = list(model = "models/normal/hme_hill_normal.txt", hme = TRUE),
                             std_hill_normal = list(model = "models/normal/std_hill_normal.txt",     hme = FALSE))),
  pl    = list(seed_base = 160000, label = "single PL", tag = "pl",
               models = list(hme_pl_t  = list(model = "models/main/hme_pl_t.txt",  hme = TRUE),
                             std_pl_t = list(model = "models/main/std_pl_t.txt", hme = FALSE))),
  plN   = list(seed_base = 170000, label = "single PL (normal)", tag = "plN",
               models = list(hme_pl_normal  = list(model = "models/normal/hme_pl_normal.txt",  hme = TRUE),
                             std_pl_normal = list(model = "models/normal/std_pl_normal.txt", hme = FALSE))))
P <- PAIRS[[pair]]; models <- P$models; hme_name <- names(models)[1]; single_name <- names(models)[2]
stopifnot(all(sapply(models, function(x) file.exists(x$model))))
dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE); dir.create("outputs/logs", showWarnings = FALSE, recursive = TRUE)
write.csv(data.frame(studycode = as.integer(names(fold_of_study)), fold = fold_of_study, participants = as.integer(tot[names(fold_of_study)]),
                     groups = as.integer(table(m$studycode)[names(fold_of_study)])), "outputs/tables/kfold_folds.csv", row.names = FALSE)
dirf <- "outputs/fits/kfold"; dir.create(dirf, showWarnings = FALSE, recursive = TRUE)
fpath <- function(mv, f, k) file.path(dirf, sprintf("kf_%s_f%02d_ch%d.rds", mv, f, k))

# log predictive density of group i for a given study effect st (allocation summed out, latent dose integrated)
ll_group <- function(M, dat, i, st) {
  cv <- col0(M, "women") * dat$m2[i] + col0(M, "men") * dat$m21[i] + col0(M, "age") * dat$m16[i] + st
  Dg <- dat$m6[i] + outer(1 / sqrt(dat$m8[i] * M[, "taud0"]), zg)
  if (is_hme(M)) { lp <- log(gate(M, dat$m16[i])); lq <- log1p(-exp(lp))
    Lg <- lse2(lp + ldens(dat$m9[i], e1(Dg, M) + cv, dat$m11[i], M), lq + ldens(dat$m9[i], e2(Dg, M) + cv, dat$m11[i], M))
  } else Lg <- ldens(dat$m9[i], curve1(Dg, M) + cv, dat$m11[i], M)
  lse_rows(sweep(Lg, 2, lwg, "+"))
}
lme <- function(x) { mx <- max(x); mx + log(mean(exp(x - mx))) }

if (mode == "fit") {
  jobs <- expand.grid(chain = 1:4, model = names(models), fold = 1:K, stringsAsFactors = FALSE)
  jobs$seed <- P$seed_base + 1000 * match(jobs$model, names(models)) + 10 * jobs$fold + jobs$chain
  sv <- function(obj, path) { tmp <- paste0(path, ".tmp"); saveRDS(obj, tmp); stopifnot(file.rename(tmp, path)) }
  fit_job <- function(k) {
    jb <- jobs[k, ]; mod <- models[[jb$model]]; f <- fpath(jb$model, jb$fold, jb$chain)
    tag <- sub("\\.rds$", "", basename(f)); lg <- file.path("outputs/logs", paste0("kfold_", tag, ".log"))
    if (file.exists(f) && file.exists(lg) && grepl("^OK", readLines(lg, warn = FALSE)[1])) return(sprintf("SKIP %s (already done)", tag))
    t0 <- Sys.time()
    res <- tryCatch({
      tr <- which(fold != jb$fold); d <- lapply(dat, function(x) x[tr]); r <- list(model = mod$model, dat = d, hme = mod$hme)
      lo <- unname(quantile(d$m6, 0.05)); hi <- unname(quantile(d$m6, 0.95))
      mtxt <- paste(readLines(mod$model, warn = FALSE), collapse = "\n")
      jd <- c(d, list(N = length(tr), J = J, x0 = X0))
      if (grepl("taud0_fixed", mtxt)) jd$taud0_fixed <- TAUD0_FIXED
      if (grepl("\\bbp_lo\\b", mtxt)) jd <- c(jd, list(bp_lo = lo, bp_hi = hi))
      if (grepl("\\bed_lo\\b", mtxt)) jd <- c(jd, list(ed_lo = lo + 2.66, ed_hi = 7))
      ini <- make_inits(r, jb$seed, lo, hi)
      mon <- c(intersect(c("age", "men", "women", "bkgd", "bkgd1", "bkgd2", "nu", "taub0", "taud0", "tau_st", "alpha", "beta",
                           "amp1", "eta1", "ed1", "amp2", "eta2", "ed2", "amp", "eta", "ed50",
                           "sl1", "sl2", "sl3", "sl4", "ld1", "ld2"), all_names(mod$model)), "st")
      jm <- jags.model(mod$model, data = jd, inits = list(ini), n.chains = 1, quiet = TRUE)
      update(jm, n.iter = settings$nburn, progress.bar = "none")
      s <- coda.samples(jm, mon, n.iter = settings$npost * settings$nthin, thin = settings$nthin, progress.bar = "none")
      sv(list(samples = as.matrix(s[[1]]), meta = list(model = jb$model, model_file = mod$model, fold = jb$fold, chain = jb$chain,
                                                        seed = jb$seed, settings = settings, start_mode = "random", train_rows = tr, taud0_fixed = TAUD0_FIXED,
                                                        bp_lo = lo, bp_hi = hi, inits = ini[setdiff(names(ini), "d")], started = t0, finished = Sys.time())), f)
      sprintf("OK %s %.1f min", tag, as.numeric(difftime(Sys.time(), t0, units = "mins")))
    }, error = function(e) sprintf("FAILED %s: %s", tag, conditionMessage(e)))
    writeLines(res, lg); res
  }
  cat("K-fold fits:", nrow(jobs), "| folds", length(unique(jobs$fold)), "| taud0_fixed", round(TAUD0_FIXED, 4), "\n")
  out <- mclapply(seq_len(nrow(jobs)), fit_job, mc.cores = as.integer(Sys.getenv("RUN_CORES", "4")), mc.preschedule = FALSE)
  writeLines(unlist(out), file.path("outputs/logs", "kfold_fit_summary.txt")); cat(unlist(out), sep = "\n")
}

if (mode == "score") {
  folds <- 1:K
  score_one <- function(job) {
    mv <- job$model; f <- job$fold; files <- sapply(1:4, function(k) fpath(mv, f, k)); stopifnot(all(file.exists(files)))
    ch <- lapply(files, function(x) readRDS(x)$samples); tr <- which(fold != f); dtr <- lapply(dat, function(x) x[tr])
    lpd <- sapply(ch, function(M) { L <- loglikC(M, dtr)
      suppressWarnings(loo(L, r_eff = relative_eff(exp(L), chain_id = rep(1, nrow(L)))))$pointwise[, "elpd_loo"] })
    w <- as.numeric(stacking_weights(lpd))
    rows <- list()
    for (j in sort(unique(m$studycode[fold == f]))) { idx <- which(m$studycode == j); stopifnot(all(fold[idx] == f))
      # study effect of a held-out study integrated by Monte Carlo, with the same random numbers for every model
      set.seed(770000 + j)
      U <- matrix(rnorm(ceiling(settings$npost / THIN_SCORE) * REPS), ncol = REPS)
      lk <- sapply(ch, function(M) { Ms <- M[seq(THIN_SCORE, nrow(M), by = THIN_SCORE), , drop = FALSE]; sdst <- 1 / sqrt(Ms[, "tau_st"])
        A <- sapply(seq_len(REPS), function(r) { st <- U[seq_len(nrow(Ms)), r] * sdst; lp <- 0; for (i in idx) lp <- lp + ll_group(Ms, dat, i, st); lp })
        h <- seq_len(REPS) <= REPS / 2; c(all = lme(A), half1 = lme(A[, h]), half2 = lme(A[, !h])) })
      comb <- function(v, ww) { mx <- max(v); mx + log(sum(ww * exp(v - mx))) }
      rows[[length(rows) + 1]] <- data.frame(model = mv, fold = f, studycode = j, n_groups = length(idx),
        elpd_stack = comb(lk["all", ], w), elpd_equal = comb(lk["all", ], rep(0.25, 4)), elpd_half1 = comb(lk["half1", ], w), elpd_half2 = comb(lk["half2", ], w),
        t(setNames(lk["all", ], paste0("lpd_ch", 1:4)))) }
    list(study = do.call(rbind, rows), w = data.frame(model = mv, fold = f, chain = 1:4, weight = round(w, 4), elpd_loo_train = colSums(lpd)))
  }
  jl <- unlist(lapply(folds, function(f) lapply(names(models), function(mv) list(model = mv, fold = f))), recursive = FALSE)
  res <- mclapply(jl, function(x) tryCatch(score_one(x), error = function(e) conditionMessage(e)), mc.cores = as.integer(Sys.getenv("RUN_CORES", "4")), mc.preschedule = FALSE)
  bad <- !sapply(res, is.list); if (any(bad)) { print(unlist(res[bad])); stop("scoring failed for ", sum(bad), " model x fold jobs") }
  S <- do.call(rbind, lapply(res, `[[`, "study")); W <- do.call(rbind, lapply(res, `[[`, "w"))
  write.csv(S, sprintf("outputs/tables/kfold_%s_study_elpd.csv", P$tag), row.names = FALSE); write.csv(W, sprintf("outputs/tables/kfold_%s_weights.csv", P$tag), row.names = FALSE)
  out <- character(0); say <- function(...) out <<- c(out, sprintf(...))
  say("# 10-fold cross-validation leaving out studies (pair %s: %s vs %s)", pair, hme_name, single_name)
  say("Settings: burn-in %d, %d saved draws, thin %d, 4 random-start chains per fit; study effect of a new study by Monte Carlo (%d replicates x %d draws per chain).",
      settings$nburn, settings$npost, settings$nthin, REPS, ceiling(settings$npost / THIN_SCORE))
  PP <- merge(S[S$model == hme_name, ], S[S$model == single_name, ], by = c("fold", "studycode", "n_groups"), suffixes = c(".hme", ".single")); n <- nrow(PP)
  say("Studies scored: %d (groups %d)", n, sum(PP$n_groups))
  for (cc in c("elpd_stack", "elpd_equal", "elpd_half1", "elpd_half2")) { a <- PP[[paste0(cc, ".hme")]]; b <- PP[[paste0(cc, ".single")]]; d <- a - b
    say("- %s: HME %.1f (SE %.1f), %s %.1f (SE %.1f); HME - %s %+.1f (SE %.1f), z %.2f; studies favouring HME %d of %d",
        cc, sum(a), sqrt(n) * sd(a), P$label, sum(b), sqrt(n) * sd(b), P$label, sum(d), sqrt(n) * sd(d), sum(d) / (sqrt(n) * sd(d)), sum(d > 0), n) }
  d <- PP$elpd_stack.hme - PP$elpd_stack.single; o <- order(-abs(d))[1:min(8, n)]
  say("Largest study-level differences (HME - %s): %s", P$label, paste(sprintf("study %d (%d groups) %+.1f", PP$studycode[o], PP$n_groups[o], d[o]), collapse = "; "))
  say("Per fold: %s", paste(sprintf("f%d %+.1f", sort(unique(PP$fold)), tapply(d, PP$fold, sum)), collapse = ", "))
  say("Stacking weights of the HME chains by fold: %s", paste(sapply(sort(unique(W$fold)), function(f) sprintf("f%d %s", f, paste(sprintf("%.2f", W$weight[W$model == hme_name & W$fold == f]), collapse = "/"))), collapse = "; "))
  writeLines(out, sprintf("outputs/tables/KFOLD_%s.md", toupper(P$tag))); cat(out, sep = "\n")
}
