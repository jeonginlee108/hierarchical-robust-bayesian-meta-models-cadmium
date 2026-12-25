# Table 8: bias (%), mean absolute percentage error (MAPE, %) and coverage of the BMD5 by scenario, subgroup and model, with Monte Carlo standard errors.
# Input: outputs/tables/simulation_reps.csv (simulation/simulation_study.R summarise). Output: outputs/manuscript/simulation_bmd.csv, simulation_bmd_paired.csv.
O <- "outputs/manuscript"; dir.create(O, showWarnings = FALSE, recursive = TRUE)
r <- read.csv("outputs/tables/simulation_reps.csv"); r$e <- 100 * (r$bmd / r$truth - 1); r$cov <- r$bmdl <= r$truth & r$truth <= r$q95
sc <- c("A", "B", "C0", "C10", "C20"); gr <- c("men_lt50", "women_ge50"); stopifnot(all(r$scenario %in% sc), all(r$group %in% gr))
k <- expand.grid(model = unique(r$model), group = gr, scenario = sc, stringsAsFactors = FALSE)
k <- k[sapply(seq_len(nrow(k)), function(i) any(r$scenario == k$scenario[i] & r$model == k$model[i])), ]
o <- do.call(rbind, lapply(seq_len(nrow(k)), function(i) { z <- r[r$scenario == k$scenario[i] & r$model == k$model[i] & r$group == k$group[i], ]; n <- nrow(z); stopifnot(n == 20)
  data.frame(scenario = k$scenario[i], group = k$group[i], model = k$model[i], main = k$model[i] == "hme_hill_t", data_sets = n, truth = z$truth[1], bias = mean(z$e), bias_mcse = sd(z$e) / sqrt(n),
             mape = mean(abs(z$e)), mape_mcse = sd(abs(z$e)) / sqrt(n), coverage = mean(z$cov), coverage_mcse = sqrt(mean(z$cov) * (1 - mean(z$cov)) / n),
             rmse_log = sqrt(mean(log(z$bmd / z$truth)^2)), share_rhat_gt_1.1 = mean(z$rhat > 1.1)) }))
o <- o[order(match(o$scenario, sc), match(o$group, gr), !o$main), ]
p <- do.call(rbind, lapply(sc, function(s) do.call(rbind, lapply(gr, function(g) { a <- r[r$scenario == s & r$group == g & r$model == "hme_hill_t", ]; b <- r[r$scenario == s & r$group == g & r$model != "hme_hill_t", ]
  mm <- merge(a[, c("rep", "e")], b[, c("rep", "e", "model")], by = "rep"); stopifnot(nrow(mm) == 20); d <- abs(mm$e.y) - abs(mm$e.x)
  data.frame(scenario = s, group = g, comparator = mm$model[1], mape_diff = mean(d), mape_diff_se = sd(d) / sqrt(nrow(mm)), main_closer = sum(abs(mm$e.x) < abs(mm$e.y))) }))))
l <- read.csv("outputs/tables/simulation_loo.csv")
write.csv(o, file.path(O, "simulation_bmd.csv"), row.names = FALSE); write.csv(p, file.path(O, "simulation_bmd_paired.csv"), row.names = FALSE)
num <- sapply(o, is.numeric); o[num] <- lapply(o[num], round, 2); print(o, row.names = FALSE); num <- sapply(p, is.numeric); p[num] <- lapply(p[num], round, 1); print(p, row.names = FALSE)
cat("\nPSIS-LOO differences (simulation_loo.csv):\n"); print(l, row.names = FALSE, digits = 4)
