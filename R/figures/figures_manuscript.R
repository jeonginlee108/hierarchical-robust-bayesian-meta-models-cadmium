# Figure 3 (data), Figures 4 and 5 (fitted curves of the single-curve and HME models), Figures 6 and 7 (posterior predictive check by age group and by sex)
# and Figure G1 (posterior distribution of the BMD at the cut-off 300).
# Run after 03_stack_chains_bmd.R, 04_summary_tables.R and checks/posterior_predictive_check.R. Output: outputs/figures/fig_*.png.
source("R/functions.R"); source("R/figures/plot_style.R"); O <- "outputs/manuscript"
v <- readRDS("outputs/data/analysis_data.rds"); dat <- v$dat; N <- length(dat$m9); stopifnot(N == 197)
sex <- ifelse(dat$m2 == 1, "women", ifelse(dat$m21 == 1, "men", "both")); age <- dat$m16; x <- dat$m6; y <- dat$m9
shape <- c(women = 21, men = 24, both = 22); sexlab <- c(women = "Women", men = "Men", both = "Both sexes")
hue_age <- function(a) ifelse(a == 1, C$green, C$blue); fill_age <- function(a) ifelse(a == 1, L$green, L$blue)
AGE50 <- "Age \u226550 years"

strata <- expand.grid(sex = c("women", "men", "both"), age = 0:1, stringsAsFactors = FALSE)
strip <- function(val, main, yl_, at = NULL, labels = at) { set.seed(141); rg <- range(val)
  canvas(c(0.45, 7.05), rg + c(-0.04, 0.06) * diff(rg), xat = numeric(0), yat = at, ylabels = labels); ttl(main); ylab(yl_)
  abline(v = 3.75, col = "grey80", lwd = 0.6); gx <- function(k) k + 0.5 * (k > 3)
  for (k in seq_len(nrow(strata))) { i <- sex == strata$sex[k] & age == strata$age[k]; a <- strata$age[k]; q <- quantile(val[i], c(.25, .5, .75))
    rect(gx(k) - 0.33, q[1], gx(k) + 0.33, q[3], border = NA, col = adjustcolor(fill_age(a), 0.6)); segments(gx(k) - 0.33, q[2], gx(k) + 0.33, q[2], col = hue_age(a), lwd = 1.6)
    pt(gx(k) + runif(sum(i), -0.22, 0.22), val[i], shape[[strata$sex[k]]], adjustcolor(hue_age(a), 0.85), cex = 0.6)
    mtext(sprintf("%s\n(n = %d)", sexlab[[strata$sex[k]]], sum(i)), 1, at = gx(k), line = 1.25, cex = 0.74, col = "grey15") }
  mtext("Age <50 years", 1, at = 2, line = 2.35, cex = 0.92, col = C$blue, font = 2); mtext(AGE50, 1, at = 5.5, line = 2.35, cex = 0.92, col = C$green, font = 2) }
scat <- function(sx) { i <- sex == sx; cd_canvas(sprintf("%s (%d groups)", sexlab[[sx]], sum(i)), c(1.5, 12.6), yl, yat = seq(2, 12, 2))
  points(x[!i], y[!i], pch = 16, cex = 0.35, col = "grey86"); pt(x[i], y[i], shape[[sx]], adjustcolor(hue_age(age[i]), 0.9)) }
# data: distributions of UCd and beta2MG by sex and age group, and beta2MG against UCd by sex
dev_open("fig_data.png", 5.6, 3.91); layout(matrix(c(1, 1, 1, 2, 2, 2, 3, 3, 4, 4, 5, 5), 2, 6, byrow = TRUE)); par(oma = c(1.7, 0, 0, 0)); style(mar = c(3.4, 3.2, 1.5, 0.7))
strip(x, "Urinary cadmium, group geometric mean", expression("UCd"[GM] ~ "(" * mu * "g/g creatinine)"), at = log(TK), labels = TK)
strip(y, expression(bold(beta[2] * "MG, group geometric mean")), yl, at = seq(2, 12, 2))
par(mar = c(2.8, 3.2, 1.5, 0.7)); scat("women"); scat("men"); scat("both")
strip_legend(list(ip("Age <50 years", 21, C$blue), ip(AGE50, 21, C$green), ip("Women", 21, C$grey), ip("Men", 24, C$grey, pt.cex = 0.95), ip("Both sexes combined", 22, C$grey),
                  ip("Groups of the other two panels (lower row)", 21, "grey82", pt.cex = 0.55)))
dev.off(); cat("wrote fig_data.png\n")

# fitted curves over the observed group means: each curve is shifted by the mean of the sex, age and study effects of the 197 groups
dg <- seq(xr[1], xr[2], length.out = 121); qb <- function(F) apply(F, 2, quantile, c(0.05, 0.5, 0.95))
cv_draws <- function(M) outer(col0(M, "women"), dat$m2) + outer(col0(M, "men"), dat$m21) + outer(col0(M, "age"), dat$m16) + M[, paste0("st[", dat$m1, "]"), drop = FALSE]
band <- function(Q, fill) polygon(c(dg, rev(dg)), c(pmin(Q[1, ], 14), rev(pmin(Q[3, ], 14))), col = adjustcolor(fill, 0.45), border = NA)
yadj <- expression(log(beta[2] * MG[GM])); al <- read.csv(file.path(O, "allocation_by_group.csv"))
panel_hme <- function(run, model, main) { M <- readRDS(sprintf("outputs/fits/%s_pool.rds", run)); stopifnot(nrow(M) == 20000, is_hme(M))
  ya <- dat$m9; sh <- rowMeans(cv_draws(M)); p2 <- al$p_curve2[al$model == model]; stopifnot(length(p2) == N)
  pbar <- rowMeans(sapply(dat$m16, function(a) gate(M, a)))
  F1 <- sapply(dg, function(z) e1(rep(z, nrow(M)), M) + sh); F2 <- sapply(dg, function(z) e2(rep(z, nrow(M)), M) + sh); Q1 <- qb(F1); Q2 <- qb(F2); Qm <- qb(pbar * F1 + (1 - pbar) * F2)
  pl_ <- has(M, "ld1") && !has(M, "ed1"); loc <- if (pl_) c(median(M[, "ld1"]), median(M[, "ld2"])) else c(median(M[, "ed1"]), median(M[, "ed2"])) - 2.66
  what <- if (pl_) "breakpoint" else "ED50"
  cd_canvas(main, c(1.5, 13), yadj, yat = seq(2, 12, 2)); band(Q1, L$blue); band(Q2, L$orange)
  segments(loc, par("usr")[3], loc, c(approx(dg, Q1[2, ], loc[1])$y, approx(dg, Q2[2, ], loc[2])$y), col = c(C$blue, C$orange), lty = 3, lwd = 0.9)
  pt(dat$m6, ya, 21, adjustcolor(ifelse(p2 > 0.5, C$orange, C$blue), 0.85), cex = 0.62)
  lines(dg, Q1[2, ], col = C$blue, lwd = 1.4, lty = "52"); lines(dg, Q2[2, ], col = C$orange, lwd = 1.4, lty = "52"); lines(dg, Qm[2, ], col = C$ink, lwd = 1.7)
  leg("topleft", c("Marginal mean", sprintf("Curve 1: %d groups, %s %.1f", sum(p2 <= 0.5), what, exp(loc[1])), sprintf("Curve 2: %d groups, %s %.1f", sum(p2 > 0.5), what, exp(loc[2]))),
      col = c(C$ink, C$blue, C$orange), lty = c("solid", "52", "52"), lwd = c(1.7, 1.4, 1.4), seg.len = 2.4)
  data.frame(model = model, what = what, loc1 = exp(loc[1]), loc2 = exp(loc[2]), curve1 = sum(p2 <= 0.5), curve2 = sum(p2 > 0.5)) }
panel_std <- function(run, model, main) { M <- readRDS(sprintf("outputs/fits/%s_pool.rds", run)); stopifnot(nrow(M) == 20000, !is_hme(M))
  ya <- dat$m9; sh <- rowMeans(cv_draws(M)); Q <- qb(sapply(dg, function(z) curve1(rep(z, nrow(M)), M) + sh))
  hl <- has(M, "ed50"); loc <- if (hl) median(M[, "ed50"]) - 2.66 else median(M[, "ld1"]); what <- if (hl) "ED50" else "Breakpoint"
  cd_canvas(main, c(1.5, 13), yadj, yat = seq(2, 12, 2)); band(Q, L$blue); segments(loc, par("usr")[3], loc, approx(dg, Q[2, ], loc)$y, col = C$blue, lty = 3, lwd = 0.9)
  pt(dat$m6, ya, 21, adjustcolor(C$grey, 0.85), cex = 0.62); lines(dg, Q[2, ], col = C$blue, lwd = 1.7)
  leg("topleft", c("Posterior median, 90% band", sprintf("%s %.1f", what, exp(loc))), col = C$blue, lty = c(1, 3), lwd = c(1.7, 0.9), seg.len = 2.4)
  data.frame(model = model, what = what, loc1 = exp(loc), loc2 = NA, curve1 = NA, curve2 = NA) }
dev_open("fig_standard_curves.png", 3.4, 4.9); par(mfrow = c(2, 1)); style(mar = c(2.8, 3.2, 1.5, 0.7))
k0 <- panel_std("std_pl_t", "Standard-PL", "Standard-PL, Student t"); k1 <- panel_std("std_hill_t", "Standard-Hill", "Standard-Hill, Student t"); dev.off()
dev_open("fig_hme_curves.png", 3.4, 4.9); par(mfrow = c(2, 1)); style(mar = c(2.8, 3.2, 1.5, 0.7))
k2 <- panel_hme("hme_pl_t", "HME-PL", "HME-PL, Student t"); k3 <- panel_hme("hme_hill_t", "HME-Hill", "HME-Hill, Student t"); dev.off()
kk <- rbind(k0, k1, k2, k3); write.csv(kk, file.path(O, "fitted_curve_legend_values.csv"), row.names = FALSE)
print(kk, digits = 3, row.names = FALSE); cat("wrote fig_standard_curves.png, fig_hme_curves.png\n")

# posterior predictive check by age group and by sex
P <- read.csv("outputs/tables/ppc_groups.csv", check.names = FALSE); P <- P[P$version == "new-study", ]; stopifnot(max(P$i) == 197)
single <- "Standard-Hill"; hme <- "HME-Hill"; stopifnot(all(P$model %in% c(single, hme)))
mname <- c("Standard-Hill, Student t", "HME-Hill, Student t"); names(mname) <- c(single, hme); shp <- c(female = 21, male = 24, mixed = 22)
marks <- function(z) { a <- as.integer(z$agegrp == ">=50"); o <- !z$inside
  segments(z$logUCd, z$lo90, z$logUCd, z$hi90, col = adjustcolor(fill_age(a), 0.85), lwd = 1.1)
  pt(z$logUCd[!o], z$y[!o], shp[z$sex[!o]], adjustcolor(hue_age(a[!o]), 0.9), cex = 0.6)
  pt(z$logUCd[o], z$y[o], shp[z$sex[o]], C$orange, cex = 0.95, edge = C$ink, lwd = 0.5)
  u <- par("usr"); text(u[1], u[4], sprintf("%d of %d groups inside the interval (%.2f)", sum(z$inside), nrow(z), mean(z$inside)), adj = c(-0.04, 1.5), cex = 0.9, col = "grey15") }
ppc_key <- function() strip_legend(list(ip("Age <50 years", 21, C$blue), ip(AGE50, 21, C$green), ip("Women", 21, C$grey), ip("Men", 24, C$grey, pt.cex = 0.95),
  ip("Both sexes combined", 22, C$grey), il("90% predictive interval", 1, 1.6, "grey78"), ip("Group outside the interval", 21, C$orange, edge = C$ink, pt.cex = 1.15, pt.lwd = 0.5)))
dev_open("fig_ppc_age.png", 5.6, 3.91); par(mfrow = c(2, 2), oma = c(1.7, 0, 0, 0)); style(mar = c(2.8, 3.2, 1.5, 0.7))
for (nm in c(single, hme)) for (ag in c("<50", ">=50")) { z <- P[P$model == nm & P$agegrp == ag, ]
  cd_canvas(sprintf("%s: age %s years", mname[[nm]], if (ag == "<50") "<50" else "\u226550"), c(1.5, 14.8), yl, yat = seq(2, 14, 2)); marks(z) }
ppc_key(); dev.off()
dev_open("fig_ppc_sex.png", 6.8, 4.4); par(mfrow = c(2, 3), oma = c(1.7, 0, 0, 0)); style(mar = c(2.8, 3.2, 1.5, 0.7))
for (nm in c(single, hme)) for (sx in c("female", "male", "mixed")) { z <- P[P$model == nm & P$sex == sx, ]
  cd_canvas(sprintf("%s: %s", mname[[nm]], c(female = "women", male = "men", mixed = "both sexes")[[sx]]), c(1.5, 14.8), yl, yat = seq(2, 14, 2)); marks(z) }
ppc_key(); dev.off(); cat("wrote fig_ppc_age.png, fig_ppc_sex.png\n")
cv <- function(nm, f) mean(P$inside[P$model == nm & f]); for (nm in c(single, hme))
  cat(sprintf("%-28s all %.3f | <50 %.3f | >=50 %.3f | women %.3f | men %.3f | both %.3f\n", nm, cv(nm, TRUE), cv(nm, P$agegrp == "<50"), cv(nm, P$agegrp == ">=50"),
              cv(nm, P$sex == "female"), cv(nm, P$sex == "male"), cv(nm, P$sex == "mixed")))

# posterior distribution of the BMD at the cut-off 300 (the same draws as the BMD tables)
nmode <- function(b) { d <- density(log(b), n = 1024); yy <- d$y; pk <- which(diff(sign(diff(yy))) == -2) + 1; pk <- pk[yy[pk] > 0.10 * max(yy)]
  list(n = length(pk), at = paste(sprintf("%.1f", exp(d$x[pk])), collapse = " / ")) }
hm <- c(`HME-PL` = "hme_pl_t", `HME-Hill` = "hme_hill_t"); D <- list(); sh <- list(); XB <- log(c(0.2, 12))
for (nm in names(hm)) { pool <- readRDS(sprintf("outputs/fits/%s_pool.rds", hm[[nm]])); tb <- read.csv(sprintf("outputs/tables/%s_bmd.csv", hm[[nm]]))
  tb <- tb[tb$definition == "lognormal" & tb$target == "mix", ]; set.seed(11)
  for (cc in c(1000, 300)) for (bmr in c(0.05, 0.10)) for (g in names(profiles)) { p <- profiles[[g]]
    b <- bmd(pool, cc, bmr, p[1], p[2], p[3], "mix", "lognormal"); for (k in 1:2) sample(sw_boot, nrow(pool), replace = TRUE)
    r <- tb[tb$cutoff == cc & abs(tb$BMR - bmr) < 1e-9 & tb$group == g, ]
    stopifnot(nrow(r) == 1, abs(median(b) - r$BMD) < 1e-8, abs(quantile(b, 0.05) - r$BMDL) < 1e-8)
    D[[paste(nm, cc, bmr, g)]] <- b; mo <- nmode(b)
    sh[[length(sh) + 1]] <- data.frame(model = nm, cutoff = cc, BMR = bmr, group = g, BMD = median(b), BMDL = unname(quantile(b, 0.05)), q95 = unname(quantile(b, 0.95)),
      ratio_bmd_bmdl = median(b) / unname(quantile(b, 0.05)), ratio_q95_q05 = unname(quantile(b, 0.95) / quantile(b, 0.05)), modes = mo$n, modes_at = mo$at,
      share_outside_axis = mean(log(b) < XB[1] | log(b) > XB[2])) }
  rm(pool) }
sh <- do.call(rbind, sh); write.csv(sh, file.path(O, "bmd_posterior_shape.csv"), row.names = FALSE); print(sh, digits = 3, row.names = FALSE)
ga <- c(`Men <50` = 0, `Women <50` = 0, `Men >=50` = 1, `Women >=50` = 1)
glab <- list(`Men <50` = "Men, age <50 years", `Women <50` = "Women, age <50 years", `Men >=50` = "Men, age \u226550 years", `Women >=50` = "Women, age \u226550 years")
BW <- 0.1; brk <- seq(XB[1], XB[2] + BW, by = BW); rows <- expand.grid(model = names(hm), bmr = c(0.05, 0.10), stringsAsFactors = FALSE)
hst <- function(b) { lb <- log(b); hist(lb[lb >= brk[1] & lb < max(brk)], breaks = brk, plot = FALSE)$counts / (length(b) * BW) }
dev_open("fig_bmd_posterior_c300.png", 6.8, 5.6); par(mfrow = c(4, 4), oma = c(4.4, 2.6, 1.9, 1.8)); style(mar = c(1.0, 1.2, 0.5, 0.5))
for (rr in seq_len(nrow(rows))) { nm <- rows$model[rr]; bmr <- rows$bmr[rr]; B <- lapply(names(profiles), function(g) D[[paste(nm, 300, bmr, g)]])
  ymax <- 1.08 * max(sapply(B, function(b) max(hst(b), density(log(b), n = 1024)$y)))
  for (j in seq_along(B)) { b <- B[[j]]; g <- names(profiles)[j]; a <- ga[[g]]; d <- density(log(b), n = 1024)
    canvas(XB, c(0, ymax), xat = log(c(0.3, 1, 3, 10)), xlabels = c(0.3, 1, 3, 10), xaxs = "i", yaxs = "i", guides = FALSE, xnum = rr == nrow(rows), ynum = j == 1)
    rect(brk[-length(brk)], 0, brk[-1], hst(b), col = fill_age(a), border = "white", lwd = 0.25); lines(d, col = hue_age(a), lwd = 1.2)
    segments(log(median(b)), 0, log(median(b)), ymax, col = C$ink, lty = "42", lwd = 1.0); segments(log(quantile(b, 0.05)), 0, log(quantile(b, 0.05)), ymax, col = C$ink, lty = "12", lwd = 1.2)
    if (rr == 1) mtext(glab[[g]], 3, line = 0.55, cex = 0.95, font = 2)
    if (j == 4) mtext(sprintf("%s, BMR %d%%", nm, round(100 * bmr)), 4, line = 0.55, cex = 0.95, font = 2, las = 0) } }
mtext(expression("BMD (" * mu * "g/g creatinine)"), 1, outer = TRUE, line = 1.3, cex = 0.95); mtext("Posterior density", 2, outer = TRUE, line = 1.3, cex = 0.95, las = 0)
strip_legend(list(ip("Posterior draws", 22, "grey82", pt.cex = 1.6), il("Density", "solid", 1.2, C$grey), il("BMD (posterior median)", "42", 1.0, C$ink), il("BMDL (5th percentile)", "12", 1.2, C$ink)))
dev.off(); cat("wrote fig_bmd_posterior_c300.png\n")
