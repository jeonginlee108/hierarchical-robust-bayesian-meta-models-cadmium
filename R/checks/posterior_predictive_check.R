# Section 5.3 (Figures 6, 7 and E1): posterior predictive check of the Standard-Hill and HME-Hill models (Student-t), 90% predictive intervals by group.
# Reads the stacked pools. Output: outputs/tables/ppc_groups.csv, ppc_coverage.csv (all, by age group, sex and period), ppc_coverage_by_study.csv.
source("R/functions.R"); set.seed(2026)
v2 <- readRDS("outputs/data/analysis_data.rds"); m <- v2$m; dat <- v2$dat; N <- length(dat$m9)
block <- ifelse(m$excel_row <= 144, "EFSA 2009 DB", ifelse(m$excel_row <= 176, "2010-2012", "2014+"))
sex <- ifelse(dat$m2 == 1, "female", ifelse(dat$m21 == 1, "male", "mixed")); agegrp <- ifelse(dat$m16 == 1, ">=50", "<50")

# replicates of log(Y) for every group from S draws of the stacked pool: with the study effect of the group (within-study) or for a group of a new study (new-study, reported)
ppc <- function(M, label, S = 3000) {
  M <- M[sample(nrow(M), S), ]; hme <- is_hme(M); is_t <- has(M, "nu"); out <- list()
  for (version in c("within-study", "new-study")) {
    Y <- matrix(NA_real_, S, N); st_new <- rnorm(S, 0, 1 / sqrt(M[, "tau_st"]))
    for (i in seq_len(N)) {
      st <- if (version == "within-study") M[, paste0("st[", dat$m1[i], "]")] else st_new
      cv <- col0(M, "women") * dat$m2[i] + col0(M, "men") * dat$m21[i] + col0(M, "age") * dat$m16[i] + st
      dd <- dat$m6[i] + rnorm(S) / sqrt(dat$m8[i] * M[, "taud0"])
      mu <- if (hme) { z <- rbinom(S, 1, gate(M, dat$m16[i])); ifelse(z == 1, e1(dd, M), e2(dd, M)) } else curve1(dd, M)
      eps <- if (is_t) rt(S, df = M[, "nu"]) * sqrt(1 / dat$m11[i]) else rnorm(S) / sqrt(dat$m11[i] * M[, "taub0"])
      Y[, i] <- mu + cv + eps
    }
    q <- apply(Y, 2, quantile, c(.05, .95)); inside <- dat$m9 >= q[1, ] & dat$m9 <= q[2, ]
    pit <- colMeans(Y <= matrix(dat$m9, S, N, byrow = TRUE))
    out[[version]] <- data.frame(model = label, version = version, i = seq_len(N), study = m$Study, agegrp, sex, block,
                                 logUCd = dat$m6, y = dat$m9, lo90 = q[1, ], hi90 = q[2, ], inside, pit)
  }
  do.call(rbind, out)
}
strat <- function(P) {
  f <- function(by) do.call(rbind, lapply(split(P, list(P$model, P$version, P[[by]]), drop = TRUE), function(z)
    data.frame(model = z$model[1], version = z$version[1], stratum = by, level = z[[by]][1], groups = nrow(z), coverage90 = mean(z$inside))))
  rbind(do.call(rbind, lapply(split(P, list(P$model, P$version), drop = TRUE), function(z)
    data.frame(model = z$model[1], version = z$version[1], stratum = "all", level = "all", groups = nrow(z), coverage90 = mean(z$inside)))),
    f("agegrp"), f("sex"), f("block"))
}
pools <- c(`Standard-Hill` = "std_hill_t", `HME-Hill` = "hme_hill_t")
P <- do.call(rbind, lapply(names(pools), function(nm) ppc(readRDS(sprintf("outputs/fits/%s_pool.rds", pools[[nm]])), nm)))
write.csv(P, "outputs/tables/ppc_groups.csv", row.names = FALSE)
cov_tab <- strat(P); write.csv(cov_tab, "outputs/tables/ppc_coverage.csv", row.names = FALSE)
study_tab <- do.call(rbind, lapply(split(P, list(P$model, P$version, P$study), drop = TRUE), function(z)
  data.frame(model = z$model[1], version = z$version[1], study = z$study[1], groups = nrow(z), coverage90 = mean(z$inside))))
write.csv(study_tab, "outputs/tables/ppc_coverage_by_study.csv", row.names = FALSE)

x <- cov_tab[cov_tab$stratum %in% c("all", "agegrp", "block"), ]; x$coverage90 <- round(x$coverage90, 3)
print(reshape(x[, c("model", "version", "stratum", "level", "coverage90")], idvar = c("version", "stratum", "level"), timevar = "model", direction = "wide"), row.names = FALSE)
