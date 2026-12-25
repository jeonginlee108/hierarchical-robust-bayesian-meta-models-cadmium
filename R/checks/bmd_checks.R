# Two summaries of the BMD5 quoted in the text. Run after 03_stack_chains_bmd.R. Output: outputs/tables/bmd_age_difference.csv and printed shares.
source("R/functions.R")

## ---- Section 5.4: posterior probability that the BMD5 of the groups younger than 50 years is higher than that of the older groups of the same sex (stacked pools)
hm <- c(`HME-PL` = "hme_pl_t", `HME-Hill` = "hme_hill_t"); print(profiles); out <- list()
for (nm in names(hm)) { pool <- readRDS(sprintf("outputs/fits/%s_pool.rds", hm[[nm]]))
  B <- sapply(names(profiles), function(g) { p <- profiles[[g]]; set.seed(157); bmd(pool, 1000, 0.05, p[1], p[2], p[3], "mix", "lognormal") })
  cat(nm, "medians", round(apply(B, 2, median), 2), "\n")
  for (sx in c("Men", "Women")) { y <- B[, grep(paste0("^", sx, ".*<"), colnames(B))]; o <- B[, grep(paste0("^", sx, ".*>="), colnames(B))]; d <- y - o
    out[[length(out) + 1]] <- data.frame(model = nm, sex = sx, n = length(d), p_young_higher = mean(d > 0), diff_median = median(d),
      diff_q05 = unname(quantile(d, 0.05)), diff_q95 = unname(quantile(d, 0.95)), diff_q025 = unname(quantile(d, 0.025)), diff_q975 = unname(quantile(d, 0.975)), ratio_median = median(y / o)) } }
out <- do.call(rbind, out); write.csv(out, "outputs/tables/bmd_age_difference.csv", row.names = FALSE); print(out, digits = 3)

## ---- Section 5.3: share of the stacked posterior draws of the Standard-PL model in which the BMD5 lies below the breakpoint
pool <- readRDS("outputs/fits/std_pl_t_pool.rds"); bp <- exp(pool[, "ld1"])
for (nm in names(profiles)) { v <- profiles[[nm]]; set.seed(157); B <- bmd(pool, 1000, 0.05, v[1], v[2], v[3], "mix", "lognormal")
  cat(sprintf("Standard-PL %-11s BMD5 median %.2f, 5th percentile %.2f | median breakpoint %.2f | share of draws with the BMD5 below the breakpoint: %.3f\n", nm, median(B), quantile(B, .05), median(bp), mean(B < bp))) }
