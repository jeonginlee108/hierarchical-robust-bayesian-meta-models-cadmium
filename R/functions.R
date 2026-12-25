# Shared functions: dose-response curves, pointwise likelihood, label alignment, BMD and initial values (sourced by the other scripts).
suppressMessages(library(loo))

X0 <- -2.04   # log of the lowest observed UCd (0.13 ug/g creatinine): reference dose of the curves and of the BMD
J <- 103      # length of the study-effect vector (study codes are not renumbered; 42 studies are in the data)

pl <- function(d, b, s1, s2, ld, x0 = X0) b + s1 * (d - x0) * (d <= ld) + (d > ld) * (s1 * (ld - x0) + s2 * (d - ld))
hill <- function(d, b, amp, eta, ed50) { hd <- pmax(d + 2.66, 1e-4); b + amp * hd^eta / (hd^eta + ed50^eta) }
has <- function(M, v) v %in% colnames(M)
col0 <- function(M, v) if (v %in% colnames(M)) M[, v] else rep(0, nrow(M))
is_hill <- function(M) "ed50" %in% colnames(M)
is_hhill <- function(M) "ed1" %in% colnames(M)
is_hme <- function(M) "bkgd1" %in% colnames(M)
curve1 <- function(D, M) if (is_hill(M)) hill(D, M[, "bkgd"], M[, "amp"], M[, "eta"], M[, "ed50"]) else pl(D, M[, "bkgd"], M[, "sl1"], M[, "sl2"], M[, "ld1"])
e1 <- function(D, M) if (is_hhill(M)) hill(D, M[, "bkgd1"], M[, "amp1"], M[, "eta1"], M[, "ed1"]) else pl(D, M[, "bkgd1"], M[, "sl1"], M[, "sl2"], M[, "ld1"])
e2 <- function(D, M) if (is_hhill(M)) hill(D, M[, "bkgd2"], M[, "amp2"], M[, "eta2"], M[, "ed2"]) else pl(D, M[, "bkgd2"], M[, "sl3"], M[, "sl4"], M[, "ld2"])

# grid for the integration over the latent dose
zg <- seq(-6, 6, length.out = 241); lwg <- log(dnorm(zg) / sum(dnorm(zg)))
lse_rows <- function(L) { mx <- matrixStats::rowMaxs(L); mx + log(rowSums(exp(L - mx))) }
lse2 <- function(a, b) { mx <- pmax(a, b); mx + log(exp(a - mx) + exp(b - mx)) }

# bootstrap draws of the individual-level SD sigma_w (01_prepare_data.R)
sw_boot <- readRDS("outputs/tables/sigma_w_boot.rds")$boot

# log density of an observed group mean: Student-t, or normal with the precision multiplier taub0
ldens <- function(y, mu, n, M) {
  if ("nu" %in% colnames(M)) { v <- 1 / n
    dt((y - mu) / sqrt(v), df = M[, "nu"], log = TRUE) - 0.5 * log(v)
  } else dnorm(y, mu, 1 / sqrt(n * M[, "taub0"]), log = TRUE)
}

# probability of curve 1; the dose term applies to the dose-dependent gate only (coefficient gd, centred at DC)
DC <- 0
gate <- function(M, a, dd = NULL) {
  lp <- M[, "alpha"] + col0(M, "beta") * a
  if (!is.null(dd) && "gd" %in% colnames(M)) lp <- lp + M[, "gd"] * (dd - DC)
  plogis(lp) }

# pointwise log likelihood (draws x groups): allocation summed out, latent dose integrated on the grid
loglikC <- function(M, dat) {
  N <- length(dat$m9); L <- matrix(NA_real_, nrow(M), N)
  for (i in seq_len(N)) {
    cv <- col0(M, "women") * dat$m2[i] + col0(M, "men") * dat$m21[i] + col0(M, "age") * dat$m16[i] + M[, paste0("st[", dat$m1[i], "]")]
    Dg <- dat$m6[i] + outer(1 / sqrt(dat$m8[i] * M[, "taud0"]), zg)
    if (is_hme(M)) { lp <- log(gate(M, dat$m16[i], Dg)); lq <- log1p(-exp(lp))
      Lg <- lse2(lp + ldens(dat$m9[i], e1(Dg, M) + cv, dat$m11[i], M),
                 lq + ldens(dat$m9[i], e2(Dg, M) + cv, dat$m11[i], M))
    } else Lg <- ldens(dat$m9[i], curve1(Dg, M) + cv, dat$m11[i], M)
    L[, i] <- lse_rows(sweep(Lg, 2, lwg, "+"))
  }
  L
}

# label alignment: curve 1 is the curve of the groups younger than 50 years
align <- function(M) {
  if (!is_hme(M)) return(M)
  swap <- gate(M, 0) < 0.5; A <- M
  for (pr in list(c("bkgd1", "bkgd2"), c("sl1", "sl3"), c("sl2", "sl4"), c("ld1", "ld2"), c("amp1", "amp2"), c("eta1", "eta2"), c("ed1", "ed2"))) {
    if (!all(pr %in% colnames(M))) next
    A[swap, pr[1]] <- M[swap, pr[2]]; A[swap, pr[2]] <- M[swap, pr[1]] }
  for (g in intersect(c("alpha", "beta", "gd"), colnames(M))) A[swap, g] <- -M[swap, g]
  A
}

# BMD by bisection for each draw. def = "lognormal": individuals N(mu, sigma_w^2), sigma_w drawn from its bootstrap distribution (reported);
# def = "paper": definition of the submitted manuscript (t with scale 1, or normal with SD 1/sqrt(taub0)), kept for comparison.
# target: "mix" = marginal mixture (reported), "main" / "steep" = curve 1 / curve 2 alone, "single" = single-curve model.
bmd <- function(M, c, BMR, m_, f_, a_, target, def) {
  cov <- col0(M, "men") * m_ + col0(M, "women") * f_ + col0(M, "age") * a_
  S <- if (def == "lognormal") { sw <- sample(sw_boot, nrow(M), replace = TRUE); function(mu) pnorm((log(c) - mu) / sw, lower.tail = FALSE) }
       else if ("nu" %in% colnames(M)) function(mu) pt(log(c) - mu, df = M[, "nu"], lower.tail = FALSE)
       else function(mu) pnorm((log(c) - mu) * sqrt(M[, "taub0"]), lower.tail = FALSE)
  Pd <- if (!is_hme(M)) function(dd) S(curve1(dd, M) + cov) else {
    pzf <- function(dd) switch(target, mix = gate(M, a_, dd), main = 1, steep = 0)
    function(dd) { pz <- pzf(dd); pz * S(e1(dd, M) + cov) + (1 - pz) * S(e2(dd, M) + cov) } }
  P0 <- Pd(rep(X0, nrow(M))); tgt <- P0 + BMR * (1 - P0); a <- rep(X0, nrow(M)); b <- rep(6, nrow(M))
  for (it in 1:60) { mid <- (a + b) / 2; up <- Pd(mid) >= tgt; b <- ifelse(up, mid, b); a <- ifelse(up, a, mid) }
  exp((a + b) / 2)
}
profiles <- list(`Men <50` = c(1, 0, 0), `Women <50` = c(0, 1, 0), `Men >=50` = c(1, 0, 1), `Women >=50` = c(0, 1, 1))

# names of the stochastic nodes / of all nodes of a JAGS model file
stoch_nodes <- function(file) {
  tx <- readLines(file, warn = FALSE)
  unique(sub("^\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*~.*$", "\\1", grep("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*~", tx, value = TRUE)))
}
all_names <- function(file) {
  tx <- readLines(file, warn = FALSE)
  unique(sub("^\\s*([A-Za-z_][A-Za-z0-9_]*)\\s*(~|<-).*$", "\\1", grep("^\\s*[A-Za-z_][A-Za-z0-9_]*\\s*(~|<-)", tx, value = TRUE)))
}

# random initial values of one chain. r = list(model = file, dat = data list, hme = TRUE/FALSE); lo, hi = 5th and 95th percentile of log UCd.
# All draws are made for every model, in a fixed order, so that a seed gives the same starting values as in the reported fits.
make_inits <- function(r, seed, lo, hi) {
  set.seed(seed)
  b <- list(bkgd1 = 4.017418970462814, bkgd2 = 4.017418970462814, women = 0, age = 0, ld1 = 1.664908435828582, ld2 = 2.649151698846218,
            sl1 = 0.1732692572941852, sl2 = 4.93844502854243, sl3 = 0.1732692572941852, sl4 = 4.93844502854243,
            tau_st = 1.986637204429033, taud0 = 1.718607378451437, taub0 = 0.9978074093986481, alpha = 0, beta = 0)
  b$bkgd <- b$bkgd1; b$nu <- 3
  for (v in c("bkgd", "bkgd1", "bkgd2")) b[[v]] <- min(max(b[[v]] + runif(1, -0.3, 0.3), 0.05), 4.95)
  for (v in c("sl1", "sl2", "sl3", "sl4")) b[[v]] <- b[[v]] * exp(rnorm(1, 0, 0.3))
  for (v in c("tau_st", "taud0", "taub0")) b[[v]] <- b[[v]] * exp(rnorm(1, 0, 0.5))
  b$alpha <- rnorm(1, 0, 1); b$beta <- rnorm(1, 0, 1)
  if (b$bkgd2 >= b$bkgd1) b$bkgd2 <- max(b$bkgd1 - 0.5, 0.01)
  if (r$hme) { b$ld1 <- runif(1, lo, hi); b$ld2 <- runif(1, lo, hi) } else b$ld1 <- 1.66 + runif(1, -0.3, 0.3)
  b$sd_st <- 1 / sqrt(b$tau_st)
  b$amp1 <- runif(1, 3, 9); b$eta1 <- runif(1, 3, 30); b$ed1 <- runif(1, 3.5, 6.5)
  b$amp2 <- runif(1, 3, 9); b$eta2 <- runif(1, 3, 30); b$ed2 <- runif(1, 3.5, 6.5)
  b$amp <- runif(1, 3, 9); b$eta <- runif(1, 3, 30); b$ed50 <- runif(1, 4.5, 6.5)
  u <- runif(1, 4.5, 6.5); runif(1, lo + 2.66 + 0.2, u - 0.2)   # two unused draws that keep the random-number stream of the reported fits
  ini <- b[intersect(names(b), setdiff(stoch_nodes(r$model), c("m9", "m6", "d", "z", "st")))]
  ini$d <- r$dat$m6 + rnorm(length(r$dat$m6), 0.001, 0.001)
  ini$.RNG.name <- "base::Mersenne-Twister"; ini$.RNG.seed <- seed
  ini
}
