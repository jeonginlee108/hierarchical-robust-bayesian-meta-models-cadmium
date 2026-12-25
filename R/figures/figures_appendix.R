# Tables B1 and B2 (included studies, groups excluded for missing age), Figures D1 and D2 (trace plots of the HME models) and Figure E1 (posterior predictive check by study).
# Run after 04_summary_tables.R and checks/posterior_predictive_check.R. Output: outputs/manuscript/appendix_*.csv, outputs/figures/fig_ppc_study.png, fig_trace_hme_*.png.
source("R/functions.R"); source("R/figures/plot_style.R"); O <- "outputs/manuscript"; dir.create(O, showWarnings = FALSE, recursive = TRUE)
hue_age <- function(a) ifelse(a == 1, C$green, C$blue); fill_age <- function(a) ifelse(a == 1, L$green, L$blue)
v <- readRDS("outputs/data/analysis_data.rds"); m <- v$m; stopifnot(nrow(m) == 197)
# table of the included studies and of the groups excluded for missing age
short <- function(study, code) { nm <- tapply(study, code, function(x) x[1]); dup <- names(nm)[nm %in% nm[duplicated(nm)]]
  for (s in unique(nm[dup])) { k <- sort(as.integer(dup[nm[dup] == s])); nm[as.character(k)] <- paste0(s, letters[seq_along(k)]) }
  nm[] <- sub("^(.*), ", "\\1 ", sub("\\((a|b)\\)$", "\\1", nm))
  base <- sub("[a-z]$", "", nm); one <- !(base %in% base[duplicated(base)]); nm[one] <- base[one]; nm }
nm <- short(m$Study, m$studycode)
st <- data.frame(studycode = as.integer(names(nm)), study = unname(nm))
st$source <- ifelse(tapply(m$excel_row, m$studycode, max)[as.character(st$studycode)] <= 144, "EFSA data", "Update search")
st$groups <- as.integer(tapply(m$b2_N, m$studycode, length)[as.character(st$studycode)]); st$participants <- as.integer(tapply(m$b2_N, m$studycode, sum)[as.character(st$studycode)])
st$groups_ge50 <- as.integer(tapply(m$more50, m$studycode, sum)[as.character(st$studycode)])
st$year <- as.integer(sub("^.* ([0-9]{4}).*$", "\\1", st$study)); st <- st[order(st$source, st$year, st$study), ]
tot <- function(s) c(sum(st$source == s), sum(st$groups[st$source == s]), sum(st$participants[st$source == s]))
stopifnot(nrow(st) == 42, sum(st$groups) == 197, sum(st$participants) == 29713, all(tot("EFSA data") == c(30, 137, 17205)), all(tot("Update search") == c(12, 60, 12508)),
          all(st$year[st$source == "Update search"] >= 2010), all(st$year[st$source == "EFSA data"] <= 2008))
write.csv(st, file.path(O, "appendix_studies.csv"), row.names = FALSE)
na <- read.csv("data/groups_without_age.csv"); stopifnot(nrow(na) == 6)
ex <- aggregate(cbind(groups = 1, participants = b2MG_n) ~ study, na, sum); ex$study <- sub(", ", " ", ex$study); stopifnot(sum(ex$groups) == 6)
write.csv(ex[, c("study", "groups", "participants")], file.path(O, "appendix_excluded_age.csv"), row.names = FALSE); print(ex[, c("study", "groups", "participants")], row.names = FALSE)

# posterior predictive check by study (HME-Hill intervals, counts inside for HME-Hill and Standard-Hill)
P <- read.csv("outputs/tables/ppc_groups.csv", check.names = FALSE); P <- P[P$version == "new-study", ]; stopifnot(max(P$i) == 197)
single <- "Standard-Hill"; hme <- "HME-Hill"; stopifnot(all(P$model %in% c(single, hme)))
P$code <- m$studycode[P$i]; stopifnot(all(P$study == m$Study[P$i])); shp <- c(female = 21, male = 24, mixed = 22)
H <- P[P$model == hme, ]; S1 <- P[P$model == single, ]; ord <- st$studycode[order(st$year, st$study)]
dev_open("fig_ppc_study.png", 6.8, 8.9); par(mfrow = c(7, 6), oma = c(3.6, 1.7, 0, 0)); style(mar = c(1.5, 1.6, 2.1, 0.35), cex.axis = 0.78, mgp = c(1.9, 0.3, 0))
for (k in ord) { z <- H[H$code == k, ]; zs <- S1[S1$code == k, ]; a <- as.integer(z$agegrp == ">=50"); o <- !z$inside
  canvas(xr, c(1.5, 14.8), xat = log(TK), xlabels = TK, yat = seq(2, 14, 4))
  segments(z$logUCd, z$lo90, z$logUCd, z$hi90, col = adjustcolor(fill_age(a), 0.9), lwd = 1.0)
  if (any(!o)) pt(z$logUCd[!o], z$y[!o], shp[z$sex[!o]], adjustcolor(hue_age(a[!o]), 0.9), cex = 0.6)
  if (any(o)) pt(z$logUCd[o], z$y[o], shp[z$sex[o]], C$orange, cex = 0.9, edge = C$ink, lwd = 0.5)
  nmk <- st$study[st$studycode == k]; title(nmk, line = 1.05, adj = 0, cex.main = min(0.95, 0.95 * 0.98 * diff(par("usr")[1:2]) / strwidth(nmk, cex = 0.95, font = 2)))
  title(sprintf("%d/%d, %d/%d", sum(z$inside), nrow(z), sum(zs$inside), nrow(zs)), line = 0.3, adj = 0, cex.main = 0.82, font.main = 1, col.main = "grey25") }
mtext(xl, side = 1, outer = TRUE, line = 0.4, cex = 0.95); mtext(yl, side = 2, outer = TRUE, line = 0.5, cex = 0.95, las = 0)
strip_legend(list(ip("Age <50 years", 21, C$blue), ip("Age \u226550 years", 21, C$green), ip("Women", 21, C$grey), ip("Men", 24, C$grey, pt.cex = 0.95),
  ip("Both sexes combined", 22, C$grey), il("90% predictive interval", 1, 1.6, "grey78"), ip("Group outside the interval", 21, C$orange, edge = C$ink, pt.cex = 1.15, pt.lwd = 0.5)))
invisible(dev.off())
cat(sprintf("PPC by study: HME-Hill %d of 197 inside, Standard-Hill %d of 197; studies with every group inside: %d and %d of 42\n", sum(H$inside), sum(S1$inside),
            sum(tapply(H$inside, H$code, all)), sum(tapply(S1$inside, S1$code, all))))
bs <- data.frame(studycode = ord, study = st$study[match(ord, st$studycode)], groups = as.integer(table(factor(H$code, ord))), inside_hme_hill = as.integer(tapply(H$inside, factor(H$code, ord), sum)),
                 inside_standard_hill = as.integer(tapply(S1$inside, factor(S1$code, ord), sum)))
stopifnot(sum(bs$groups) == 197, all(bs$groups == st$groups[match(ord, st$studycode)])); write.csv(bs, file.path(O, "appendix_ppc_by_study.csv"), row.names = FALSE)

# trace plots of the BMD5 of the four subgroups and of four parameters, HME-PL and HME-Hill
ref <- read.csv(file.path(O, "convergence_bmd5_by_chain.csv")); cc <- c(C$blue, C$green, C$orange, "grey20")
glab <- list(`Men <50` = expression(bold("BMD5, men <50 years")), `Women <50` = expression(bold("BMD5, women <50 years")),
             `Men >=50` = expression(bold("BMD5, men " >= "50 years")), `Women >=50` = expression(bold("BMD5, women " >= "50 years")))
plab <- list(age = expression(bolditalic(r)[bolditalic(a)] * bold(" (Age)")), women = expression(bolditalic(r)[bolditalic(f)] * bold(" (Female)")),
             tau_st = expression(bold("1/") * bold(tau)[bolditalic(st)] * bold(" (Study RE)")), nu = expression(bold(nu) * bold(" (d.f.)")))
for (rr in list(c("HME-PL", "hme_pl_t", "fig_trace_hme_pl.png"), c("HME-Hill", "hme_hill_t", "fig_trace_hme_hill.png"))) {
  ch <- lapply(1:4, function(k) readRDS(sprintf("outputs/fits/%s_ch%d.rds", rr[2], k))$samples); stopifnot(all(sapply(ch, nrow) == 10000))
  tr <- list()
  for (g in names(profiles)) { p <- profiles[[g]]
    B <- lapply(seq_along(ch), function(k) { set.seed(100 + k); bmd(ch[[k]], 1000, 0.05, p[1], p[2], p[3], "mix", "lognormal") })
    r0 <- ref[ref$run == rr[2] & ref$group == g, ]; stopifnot(max(abs(sapply(B, median) - r0$bmd5_median[order(r0$chain)])) < 1e-8)
    tr[[g]] <- B }
  for (pn in names(plab)) tr[[pn]] <- lapply(ch, function(M) M[, pn])
  idx <- seq(1, 10000, by = 5)
  dev_open(rr[3], 6.8, 3.75); par(mfrow = c(2, 4), oma = c(1.7, 0, 0, 0)); style(mar = c(2.6, 2.6, 1.5, 1.2))
  for (w in names(tr)) { yl2 <- quantile(unlist(tr[[w]]), c(0.0005, 0.9995)); canvas(c(0, 10000), yl2, xat = c(0, 5000, 10000), xlabels = c("0", "5,000", "10,000"))
    for (k in 1:4) lines(idx, tr[[w]][[k]][idx], col = adjustcolor(cc[k], 0.6), lwd = 0.3)
    title(if (w %in% names(glab)) glab[[w]] else plab[[w]], line = 0.45, adj = 0); xlab("Retained sample", line = 1.5) }
  strip_legend(lapply(1:4, function(k) il(sprintf("Chain %d", k), 1, 1.6, cc[k])))
  invisible(dev.off()); rm(ch, tr); gc(verbose = FALSE); cat("wrote", rr[3], "\n") }
