# Appendix A (Figure A1): prior predictive check of the four models. 20,000 curves are drawn from the priors of each model and the share with a geometric mean
# of beta2MG between 10 and 100,000 ug/g creatinine at UCd 1 and 7 is reported. Output: outputs/manuscript/appendix_prior_predictive.csv, outputs/figures/fig_prior_predictive.png.
source("R/functions.R")
set.seed(126)
dat <- readRDS("outputs/data/analysis_data.rds")$dat
stopifnot(length(dat$m9) == 197)

S    <- 20000
sdv  <- sqrt(1000)
grid <- sort(unique(c(log(c(0.13, 0.5, 1, 3, 7, 15, 30)), seq(log(0.13), log(30), length.out = 70))))
COL1 <- which(abs(grid - log(1)) < 1e-12); COL2 <- which(abs(grid - log(7)) < 1e-12); stopifnot(length(COL1) == 1, length(COL2) == 1)
LO   <- log(10); HI <- log(1e5)

ed_lo <- unname(quantile(dat$m6, .05)) + 2.66; ed_hi <- 7
bp_lo <- unname(quantile(dat$m6, .05)); bp_hi <- unname(quantile(dat$m6, .95))

# truncated normal by rejection
rtn <- function(n, mean, sd, lo, hi) {
  x <- numeric(0)
  while (length(x) < n) { y <- rnorm(4 * n, mean, sd); x <- c(x, y[y > lo & y < hi]) }
  x[1:n]
}
pl <- function(d, b, s1, s2, ld, x0 = X0)
  b + s1 * (d - x0) * (d <= ld) + (d > ld) * (s1 * (ld - x0) + s2 * (d - ld))

on_grid <- function(f) sapply(grid, f)
# a curve passes when the geometric mean of beta2MG at UCd 1 and 7 lies in 10-100,000 ug/g creatinine
plaus   <- function(C) mean(C[, COL1] > LO & C[, COL1] < HI & C[, COL2] > LO & C[, COL2] < HI)

# curves drawn from the priors of the Hill models. The five prior sets are drawn in this order so that the random numbers of the reported sets are reproduced:
# H2, H5, HH = priors with variance 1000 (not reported), H5w = Standard-Hill, HHw = HME-Hill
draw <- function(which) {
  if (which == "H2") {
    b  <- rtn(S, 0, sdv, 0, 5);   s1 <- rtn(S, 0, sdv, 0, 100)
    s2 <- rtn(S, 0, sdv, 0, 100); ld <- rtn(S, 0, sdv, bp_lo, bp_hi)
    return(on_grid(function(g) pl(g, b, s1, s2, ld)))
  }
  if (which == "H5") {
    b <- rtn(S, 0, sdv, 0, Inf); amp <- rtn(S, 0, sdv, 0, 20)
    eta <- rtn(S, 0, sdv, 0, 50); ed <- rtn(S, 0, sdv, 0, 10)
    return(on_grid(function(g) hill(g, b, amp, eta, ed)))
  }
  if (which == "H5w") {
    b <- rtn(S, 4.5, 1.5, 0, 10); amp <- rtn(S, 0, 5, 0, 20)
    eta <- rtn(S, 0, 20, 0, 50);  ed <- rtn(S, 0, sdv, 0, 10)
    return(on_grid(function(g) hill(g, b, amp, eta, ed)))
  }
  p <- plogis(rnorm(S, 0, 2.5) + rnorm(S, 0, 2.5) * 1)
  z <- rbinom(S, 1, p)
  if (which == "HH") {
    b1 <- rtn(S, 0, sdv, 0, 10); b2 <- sapply(b1, function(u) rtn(1, 0, sdv, 0, u))
    a1 <- rtn(S, 0, sdv, 0, 20); a2 <- rtn(S, 0, sdv, 0, 20)
    h1 <- rtn(S, 0, sdv, 0, 50); h2 <- rtn(S, 0, sdv, 0, 50)
  } else if (which == "HHw") {
    b1 <- rtn(S, 4.5, 1.5, 0, 10); b2 <- sapply(b1, function(u) rtn(1, 4.5, 1.5, 0, u))
    a1 <- rtn(S, 0, 5, 0, 20);  a2 <- rtn(S, 0, 5, 0, 20)
    h1 <- rtn(S, 0, 20, 0, 50); h2 <- rtn(S, 0, 20, 0, 50)
  } else stop("unknown prior set: ", which)
  d1 <- rtn(S, 0, sdv, ed_lo, ed_hi); d2 <- rtn(S, 0, sdv, ed_lo, ed_hi)
  on_grid(function(g) ifelse(z == 1, hill(g, b1, a1, h1, d1), hill(g, b2, a2, h2, d2)))
}

cov_sd <- function(which) if (grepl("w$", which)) 1 else sdv

SETS <- c("H2", "H5", "HH", "H5w", "HHw")
LAB  <- c(H2  = "H2 (submitted paper, vague)",
          H5  = "H5 (single Hill, vague)",      HH  = "HH (HME-Hill, vague)",
          H5w = "H5w (single Hill, weakly inf.)", HHw = "HHw (HME-Hill, weakly inf.)")
keep <- list(); rows <- list()
for (w in SETS) {
  C  <- draw(w); sd <- cov_sd(w)
  Cc <- C + rnorm(S, 0, sd) + rnorm(S, 0, sd)
  keep[[w]] <- C
  rows[[w]] <- data.frame(
    priors = LAB[[w]],
    P_plausible_reference  = plaus(C),
    P_plausible_with_covar = plaus(Cc),
    median_GM_at_1 = exp(median(C[, COL1])),
    median_GM_at_7 = exp(median(C[, COL2])),
    GM_at_7_q025   = exp(quantile(C[, COL2], .025)),
    GM_at_7_q975   = exp(quantile(C[, COL2], .975)))
}
out <- do.call(rbind, rows)

# curves drawn from the priors of the PL models (s_first = prior SD of the first slope)
draw_pl <- function(hme, s_first) {
  if (!hme) { b <- rtn(S, 4.5, 1.5, 0, 10); s1 <- rtn(S, 0, s_first, 0, Inf); s2 <- rtn(S, 0, 2.5, 0, Inf); ld <- rtn(S, 0.001, sdv, bp_lo, bp_hi)
    return(on_grid(function(g) pl(g, b, s1, s2, ld))) }
  p <- plogis(rnorm(S, 0, 2.5) + rnorm(S, 0, 2.5) * 1); z <- rbinom(S, 1, p)
  b1 <- rtn(S, 4.5, 1.5, 0, 10); b2 <- sapply(b1, function(u) rtn(1, 4.5, 1.5, 0, u))
  s1 <- rtn(S, 0, s_first, 0, Inf); s2 <- rtn(S, 0, 2.5, 0, Inf); s3 <- rtn(S, 0, s_first, 0, Inf); s4 <- rtn(S, 0, 2.5, 0, Inf)
  l1 <- rtn(S, 0.001, sdv, bp_lo, bp_hi); l2 <- rtn(S, 0.001, sdv, bp_lo, bp_hi)
  on_grid(function(g) ifelse(z == 1, pl(g, b1, s1, s2, l1), pl(g, b2, s3, s4, l2))) }
set.seed(150)
PLS <- list(`Standard-PL` = list(hme = FALSE, s = 0.4), `HME-PL` = list(hme = TRUE, s = 0.4),
            `Standard-PL, first slope 2.5` = list(hme = FALSE, s = 2.5), `HME-PL, first slope 2.5` = list(hme = TRUE, s = 2.5))
res <- list(); curves <- list()
for (nm in names(PLS)) { Cm <- draw_pl(PLS[[nm]]$hme, PLS[[nm]]$s); Cc <- Cm + rnorm(S, 0, 1) + rnorm(S, 0, 1); curves[[nm]] <- Cm
  res[[nm]] <- data.frame(model = nm, curves = S, n_pass = round(S * plaus(Cm)), n_pass_sex_age = round(S * plaus(Cc)), pass_curve = plaus(Cm), pass_with_sex_age = plaus(Cc), median_GM_at_1 = exp(median(Cm[, COL1])), median_GM_at_7 = exp(median(Cm[, COL2]))) }
hill_row <- function(nm, key) data.frame(model = nm, curves = S, n_pass = round(S * out$P_plausible_reference[out$priors == LAB[[key]]]), n_pass_sex_age = round(S * out$P_plausible_with_covar[out$priors == LAB[[key]]]), pass_curve = out$P_plausible_reference[out$priors == LAB[[key]]], pass_with_sex_age = out$P_plausible_with_covar[out$priors == LAB[[key]]],
                                         median_GM_at_1 = out$median_GM_at_1[out$priors == LAB[[key]]], median_GM_at_7 = out$median_GM_at_7[out$priors == LAB[[key]]])
tab <- rbind(hill_row("Standard-Hill", "H5w"), hill_row("HME-Hill", "HHw"), do.call(rbind, res)); rownames(tab) <- NULL
tab$mcse_pass <- sqrt(tab$pass_curve * (1 - tab$pass_curve) / S)
curves[["Standard-Hill"]] <- keep[["H5w"]]; curves[["HME-Hill"]] <- keep[["HHw"]]
dir.create("outputs/manuscript", showWarnings = FALSE, recursive = TRUE)
write.csv(tab, "outputs/manuscript/appendix_prior_predictive.csv", row.names = FALSE); print(tab, digits = 4, row.names = FALSE)
cat(sprintf("window: %.0f-%.0f ug/g at UCd %.0f and %.0f; breakpoint limits (UCd) %.2f-%.2f; groups %d\n", exp(LO), exp(HI), exp(grid[COL1]), exp(grid[COL2]), exp(bp_lo), exp(bp_hi), length(dat$m9)))

source("R/figures/plot_style.R")
PAN <- c("Standard-Hill", "HME-Hill", "Standard-PL", "HME-PL"); top <- log(1e12); pc1 <- function(n) sprintf("%.1f", floor(1000 * n / S + 0.5) / 10)
cat("largest value among the 150 plotted curves, log10:", sapply(PAN, function(w) round(max(curves[[w]][1:150, ]) / log(10), 1)), "\n")
XT <- c(0.13, 0.5, 1, 3, 7, 15, 30)
dev_open("fig_prior_predictive.png", 6.8, 4.9); par(mfrow = c(2, 2), oma = c(1.7, 0, 0, 0)); style(mar = c(2.8, 3.6, 1.5, 0.7))
for (w in PAN) { Cm <- curves[[w]]
  canvas(range(grid), c(0, top), xat = log(XT), xlabels = XT, yat = log(10^c(1, 3, 5, 8, 11)),
         ylabels = c(expression(10), expression(10^3), expression(10^5), expression(10^8), expression(10^11)), guides = FALSE)
  rect(par("usr")[1], LO, par("usr")[2], HI, col = adjustcolor(C$blue, 0.12), border = NA)
  for (k in 1:150) lines(grid, pmin(Cm[k, ], top + 5), col = adjustcolor("grey25", 0.22), lwd = 0.45)
  abline(v = grid[c(COL1, COL2)], lty = 3, lwd = 0.7, col = "grey35")
  pt(dat$m6, dat$m9, 21, adjustcolor(C$orange, 0.9), cex = 0.5)
  box(bty = "l", lwd = 0.7, col = "grey30"); ttl(sprintf("%s priors: %s%% of the curves pass", w, pc1(tab$n_pass[tab$model == w]))); xlab(xl)
  ylab(expression(beta[2] * "MG geometric mean (" * mu * "g/g creatinine)"), line = 2.5) }
strip_legend(list(il("Curve drawn from the prior (150 of 20,000)", 1, 1.2, "grey55"), ip("Observed group (197)", 21, C$orange),
                  list(label = "Plausibility window", pch = 22, bg = adjustcolor(C$blue, 0.18), edge = NA, pt.cex = 1.6, pt.lwd = 0, sym = 1.3), il("UCd of 1 and 7", 3, 0.9, "grey35")))
invisible(dev.off()); cat("wrote outputs/manuscript/appendix_prior_predictive.csv and", file.path(FD, "fig_prior_predictive.png"), "\n")
