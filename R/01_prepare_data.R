# Data preparation: from the analysis data (197 exposure groups, 42 studies) to the objects used by the other scripts.
# Input: data/analysis_data.csv, data/dispersion_other.csv, data/groups_without_age.csv (see data/README.md).
# Output: outputs/data/analysis_data.rds, analysis_data_efsa.rds (EFSA data only, 137 groups), analysis_data_gate.rds (with the mean log UCd for the dose gate),
# outputs/tables/sigma_w_boot.rds (bootstrap of the pooled SD of log beta2MG). Run from the repository root: Rscript R/01_prepare_data.R
dir.create("outputs/data", showWarnings = FALSE, recursive = TRUE); dir.create("outputs/tables", showWarnings = FALSE, recursive = TRUE)

## ---- Step 1: analysis data
d <- read.csv("data/analysis_data.csv", stringsAsFactors = FALSE)
for (k in names(d)) if (is.integer(d[[k]])) d[[k]] <- as.numeric(d[[k]])
stopifnot(nrow(d) == 197, length(unique(d$study_code)) == 42, sum(d$b2MG_n) == 29713)

## ---- Step 2: within-group SD of log beta2MG (sig) and of log UCd (su)
# log of the reported GSD. For the groups that do not report a GSD, the SD is converted from the reported
# 95% confidence interval of the geometric mean, range or interquartile range (Wan et al. 2014; Higgins et al. 2024).
sig <- log(d$b2MG_GSD); su <- log(d$UCd_GSD)
q <- read.csv("data/dispersion_other.csv", stringsAsFactors = FALSE)
convert <- function(statistic, lower, upper, n) switch(statistic,
  "IQR"              = (log(upper) - log(lower)) / (2 * qnorm((0.75 * n - 0.125) / (n + 0.25))),
  "range"            = (log(upper) - log(lower)) / (2 * qnorm((n - 0.375) / (n + 0.25))),
  "95% CI of the GM" = sqrt(n) * log(upper / lower) / (2 * 1.96),
  stop("unknown statistic"))
for (k in seq_len(nrow(q))) {
  i <- which(d$row == q$row[k]); stopifnot(length(i) == 1)
  s_k <- convert(q$statistic[k], q$lower[k], q$upper[k], q$n[k])
  if (q$variable[k] == "b2MG") { stopifnot(is.na(sig[i])); sig[i] <- s_k } else { stopifnot(is.na(su[i])); su[i] <- s_k }
}
stopifnot(all(!is.na(sig)), all(sig > 0), all(!is.na(su)), all(su > 0))
cat(sprintf("GSD reported: beta2MG %d of 197 groups, UCd %d of 197 groups\n", sum(!is.na(d$b2MG_GSD)), sum(!is.na(d$UCd_GSD))))

## ---- Step 3: data for JAGS, EFSA subset, theta and bootstrap of sigma_w
gender <- c(male = 0, combined = 0.5, female = 1)[d$sex]; stopifnot(!anyNA(gender))
m <- data.frame(studycode = d$study_code, gender = unname(gender), age = d$mean_age, Ucd_GM = d$UCd_GM, Ucd_N = d$UCd_n,
                b2_GM = d$b2MG_GM, b2_N = d$b2MG_n, more50 = as.numeric(d$mean_age >= 50), Study = d$study, excel_row = d$row,
                stringsAsFactors = FALSE)
# m9: log GM of beta2MG; m11: n / sig^2 (precision of the mean log beta2MG); m6: log GM of UCd; m8: n of UCd;
# m2, m21: women, men; m16: mean age of 50 years or older; m1: study
dat <- list(m9 = log(m$b2_GM), m2 = ifelse(m$gender == 1, 1, 0), m21 = ifelse(m$gender == 0, 1, 0), m8 = m$Ucd_N, m11 = m$b2_N / sig^2,
            m16 = m$more50, m1 = m$studycode, m6 = log(m$Ucd_GM))
sig <- sqrt(m$b2_N / dat$m11)
keep <- seq_len(nrow(m))
pooled_u <- function(idx) sqrt(sum((m$Ucd_N[idx] - 1) * su[idx]^2) / sum(m$Ucd_N[idx] - 1))
pooled_b <- function(idx) sqrt(sum((m$b2_N[idx] - 1) * sig[idx]^2) / sum(m$b2_N[idx] - 1))
taud0 <- 1 / pooled_u(keep)^2      # precision of log UCd: 1 / theta^2
# bootstrap of the pooled SD sigma_w, resampling studies
set.seed(2026); studies <- unique(m$studycode[keep])
boot <- replicate(2000, { s <- sample(studies, replace = TRUE)
  idx <- unlist(lapply(s, function(j) keep[m$studycode[keep] == j])); pooled_b(idx) })
saveRDS(list(boot = boot, sw_all = pooled_b(keep)), "outputs/tables/sigma_w_boot.rds")

sub <- function(x, k) lapply(x, function(v) v[k])
save_v <- function(k, file) saveRDS(list(taud0_fixed = taud0, m = m[k, ], dat = sub(dat, k)), file.path("outputs/data", file))
keep_efsa <- which(d$source == "EFSA data"); stopifnot(length(keep_efsa) == 137)
save_v(keep, "analysis_data.rds"); save_v(keep_efsa, "analysis_data_efsa.rds")
txt <- c(sprintf("197 groups: UCd pooled log-SD %.4f -> taud0_fixed %.4f; beta2MG pooled sigma_w %.4f (bootstrap 95%% %.3f-%.3f)",
                 pooled_u(keep), taud0, pooled_b(keep), quantile(boot, .025), quantile(boot, .975)))
writeLines(txt, "outputs/data/constants.txt"); cat(txt, sep = "\n")

# data for the dose-dependent gate: the same groups with dc = mean of the observed log UCd
v <- readRDS("outputs/data/analysis_data.rds")
saveRDS(c(v[setdiff(names(v), "dat")], list(dat = c(v$dat, list(dc = mean(v$dat$m6))))), "outputs/data/analysis_data_gate.rds")
