# Appendix F (Table F1): the model with the dose-dependent gate (sens_gate_dose) against the main analysis: paired PSIS-LOO difference, BMD5 (BMDL5), gate coefficients.
# Run 03_stack_chains_bmd.R for hme_hill_t and sens_gate_dose first. Output: outputs/tables/GATE_DOSE_SUMMARY.md, gate_dose_coefs.csv.
suppressMessages(library(posterior))
source("R/functions.R")
dat <- readRDS("outputs/data/analysis_data_gate.rds")$dat; DC <- dat$dc
runs <- c(sens_gate_dose = "age + latent log dose")
lab <- c(beta = "age >=50", gd = "log dose (per unit)")
main <- readRDS("outputs/tables/hme_hill_t_loo_pointwise.rds")$elpd_stack_i
out <- character(0); say <- function(...) out <<- c(out, sprintf(...)); coefs <- list()
say("# Dose-dependent gate compared with the main analysis (HME-Hill, Student-t)"); say("")
say("| variant | gate | stacked LOO | LOO - main (SE) | women >=50 BMD5 (BMDL5) | men <50 BMD5 (BMDL5) | BMD R-hat | chain weights | chain LOO |"); say("|---|---|---|---|---|---|---|---|---|")
x0 <- read.csv("outputs/tables/hme_hill_t_bmd.csv"); x0 <- x0[x0$definition == "lognormal" & x0$cutoff == 1000 & x0$BMR == 0.05 & x0$target == "mix", ]
s0 <- read.csv("outputs/tables/hme_hill_t_stack.csv")
say("| hme_hill_t | age (main model) | %.1f | - | %.2f (%.2f) | %.2f (%.2f) | - | %s | %s |", s0$elpd_stacked[1], x0$BMD[x0$group == "Women >=50"], x0$BMDL[x0$group == "Women >=50"],
    x0$BMD[x0$group == "Men <50"], x0$BMDL[x0$group == "Men <50"], paste(sprintf("%.2f", s0$weight), collapse = "/"), paste(sprintf("%.0f", s0$elpd_loo_chain), collapse = "/"))
for (r in names(runs)) {
  st <- read.csv(sprintf("outputs/tables/%s_stack.csv", r)); b <- read.csv(sprintf("outputs/tables/%s_bmd.csv", r))
  b <- b[b$definition == "lognormal" & b$cutoff == 1000 & b$BMR == 0.05 & b$target == "mix", ]
  d <- readRDS(sprintf("outputs/tables/%s_loo_pointwise.rds", r))$elpd_stack_i - main
  B <- sapply(1:4, function(j) { M <- readRDS(sprintf("outputs/fits/%s_ch%d.rds", r, j))$samples; set.seed(300 + j); log(bmd(M, 1000, 0.05, 0, 1, 1, "mix", "lognormal")) })
  say("| %s | %s | %.1f | %+.1f (%.1f) | %.2f (%.2f) | %.2f (%.2f) | %.2f | %s | %s |", r, runs[[r]], st$elpd_stacked[1], sum(d), sqrt(length(d) * var(d)),
      b$BMD[b$group == "Women >=50"], b$BMDL[b$group == "Women >=50"], b$BMD[b$group == "Men <50"], b$BMDL[b$group == "Men <50"], rhat(B),
      paste(sprintf("%.2f", st$weight), collapse = "/"), paste(sprintf("%.0f", st$elpd_loo_chain), collapse = "/"))
  P <- readRDS(sprintf("outputs/fits/%s_pool.rds", r))
  for (k in intersect(names(lab), colnames(P))) coefs[[length(coefs) + 1]] <- data.frame(variant = r, coefficient = lab[[k]], median = median(P[, k]),
    q2.5 = quantile(P[, k], .025), q97.5 = quantile(P[, k], .975), P_gt0 = mean(P[, k] > 0), row.names = NULL) }
coefs <- do.call(rbind, coefs); write.csv(coefs, "outputs/tables/gate_dose_coefs.csv", row.names = FALSE)
say(""); say("## Gate coefficients (logit scale, effect on the probability of curve 1 = the curve followed by most groups aged <50; stacked pool)"); say("")
say("| variant | coefficient | median | 95%% CrI | P(> 0) |"); say("|---|---|---|---|---|")
for (i in seq_len(nrow(coefs))) say("| %s | %s | %.2f | %.2f to %.2f | %.2f |", coefs$variant[i], coefs$coefficient[i], coefs$median[i], coefs$q2.5[i], coefs$q97.5[i], coefs$P_gt0[i])
P0 <- readRDS("outputs/fits/hme_hill_t_pool.rds"); say(""); say("Main model: age >=50 coefficient median %.2f (95%% %.2f to %.2f), P(> 0) %.2f",
    median(P0[, "beta"]), quantile(P0[, "beta"], .025), quantile(P0[, "beta"], .975), mean(P0[, "beta"] > 0))
writeLines(out, "outputs/tables/GATE_DOSE_SUMMARY.md"); cat(out, sep = "\n")
