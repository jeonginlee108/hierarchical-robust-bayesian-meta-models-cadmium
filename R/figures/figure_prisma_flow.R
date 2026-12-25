# Figure 2: PRISMA 2020 flow diagram of the additional search (counts entered by hand). Output: outputs/figures/fig_prisma.png.
OUT <- "outputs/figures/fig_prisma.png"
dir.create("outputs/figures", showWarnings = FALSE, recursive = TRUE)

n_pubmed <- 19433; n_scienceon <- 184; n_scholar <- 1230
n_dup <- 1072; n_other_rm <- 311
n_screened <- 19464; n_excluded <- 16602 + 207 + 2635
n_ex_nothuman <- 16602; n_ex_nodr <- 207; n_ex_nonrenal <- 2635
n_sought <- 20; n_eligible <- 17
n_notret <- 3
n_efsa <- 35; n_efsa_ex <- 3; n_efsa_in <- 32; n_included <- 49

id_total <- n_pubmed + n_scienceon + n_scholar
cat(sprintf("identified %d - duplicates %d - other %d = %d (box says %d) %s\n",
            id_total, n_dup, n_other_rm, id_total - n_dup - n_other_rm, n_screened,
            if (id_total - n_dup - n_other_rm == n_screened) "OK" else "MISMATCH"))
ex_sum <- n_ex_nothuman + n_ex_nodr + n_ex_nonrenal
cat(sprintf("exclusion reasons %d + %d + %d = %d (box says %d) %s\n", n_ex_nothuman, n_ex_nodr, n_ex_nonrenal,
            ex_sum, n_excluded, if (ex_sum == n_excluded) "OK" else "MISMATCH by " ))
if (ex_sum != n_excluded) cat(sprintf("   -> MISMATCH by %d\n", ex_sum - n_excluded))
cat(sprintf("screened %d - excluded %d = %d (box says sought %d) %s\n", n_screened, n_excluded,
            n_screened - n_excluded, n_sought, if (n_screened - n_excluded == n_sought) "OK" else "MISMATCH"))
cat(sprintf("sought %d - not retrieved %d = %d (box says eligible %d)", n_sought, n_notret,
            n_sought - n_notret, n_eligible))
cat(if (n_sought - n_notret == n_eligible) " OK\n" else sprintf(" -> MISMATCH by %d\n", n_sought - n_notret - n_eligible))
cat(sprintf("eligible %d + other-source reports %d = %d (box says %d) %s\n", n_eligible, n_efsa_in,
            n_eligible + n_efsa_in, n_included, if (n_eligible + n_efsa_in == n_included) "OK" else "MISMATCH"))

fmt <- function(n) formatC(n, big.mark = ",", format = "d")
CEX <- 0.78; LH <- 2.05

boxh <- function(lines) length(lines) * LH + 1.6

bx <- function(xc, ytop, w, lines, fill = "white", lty = 1) {
  h <- boxh(lines)
  rect(xc - w / 2, ytop - h, xc + w / 2, ytop, col = fill, border = "black", lwd = 1.1, lty = lty)
  y <- ytop - 1.5
  for (i in seq_along(lines)) {
    text(xc - w / 2 + 1.2, y - (i - 1) * LH, lines[i], adj = c(0, 1), cex = CEX,
         font = if (i == 1) 2 else 1)
  }
  invisible(c(top = ytop, bottom = ytop - h, xc = xc, w = w))
}
down <- function(b, to_y) arrows(b["xc"], b["bottom"], b["xc"], to_y, length = .09, lwd = 1.1, angle = 22)
side <- function(b, e) {
  ym <- (e["top"] + e["bottom"]) / 2
  x0 <- if (ym < b["top"] && ym > b["bottom"]) b["xc"] + b["w"] / 2 else {
    segments(b["xc"], b["bottom"], b["xc"], ym, lwd = 1.1); b["xc"]
  }
  arrows(x0, ym, e["xc"] - e["w"] / 2, ym, length = .09, lwd = 1.1, angle = 22)
  invisible(ym)
}

png(OUT, width = 2200, height = 1680, res = 200)
par(mar = c(0.3, 0.3, 0.3, 0.3))
plot(NA, xlim = c(0, 100), ylim = c(0, 100), axes = FALSE, xlab = "", ylab = "", xaxs = "i", yaxs = "i")

stages <- list(c("Identification", 100, 76), c("Screening", 76, 26), c("Included", 26, 0))
for (s in stages) {
  y0 <- as.numeric(s[3]); y1 <- as.numeric(s[2])
  rect(0.5, y0 + 0.6, 5.5, y1 - 0.6, col = "grey92", border = "grey45", lwd = 1)
  text(3, (y0 + y1) / 2, s[1], srt = 90, cex = 0.85, font = 2)
}

MX <- 29; MW <- 40
EX <- 76; EW <- 40
text(MX, 98.2, "Identification of studies via databases and registers", cex = 0.86, font = 2)

b1 <- bx(MX, 95.5, MW, c("Records identified from:",
                         paste0("PubMed (n = ", fmt(n_pubmed), ")"),
                         paste0("ScienceON (n = ", fmt(n_scienceon), ")"),
                         paste0("Google Scholar (n = ", fmt(n_scholar), ")"),
                         "Search date: 1 June 2023"))
e1 <- bx(EX, 95.5, EW, c("Records removed before screening:",
                         paste0("Duplicate records removed (n = ", fmt(n_dup), ")"),
                         paste0("Records removed for other reasons (n = ", fmt(n_other_rm), ")")))
side(b1, e1)

b2 <- bx(MX, 74, MW, c(paste0("Records screened (n = ", fmt(n_screened), ")")))
down(b1, b2["top"])
e2 <- bx(EX, 74, EW, c(paste0("Records excluded (n = ", fmt(n_excluded), ")"),
                       paste0("Not human epidemiological data (n = ", fmt(n_ex_nothuman), ")"),
                       paste0("No dose-response with renal biomarkers (n = ", fmt(n_ex_nodr), ")"),
                       paste0("Non-renal outcomes (n = ", fmt(n_ex_nonrenal), ")")))
side(b2, e2)

b3 <- bx(MX, 59, MW, c(paste0("Reports sought for retrieval (n = ", fmt(n_sought), ")")))
down(b2, b3["top"])
e3 <- bx(EX, 59, EW, c(paste0("Reports not retrieved (n = ", fmt(n_notret), ")"),
                       "Full text could not be obtained"))
side(b3, e3)

b4 <- bx(MX, 44, MW, c(paste0("Reports assessed for eligibility (n = ", fmt(n_eligible), ")")))
down(b3, b4["top"])

o1 <- bx(EX, 44, EW, c("Reports identified from other sources:",
                       paste0("Studies reviewed by EFSA and JECFA (n = ", fmt(n_efsa), ")"),
                       paste0("Excluded, full text not available (n = ", fmt(n_efsa_ex), ")"),
                       paste0("Reports included (n = ", fmt(n_efsa_in), ")")))

b5 <- bx(52, 25, 56, c(paste0("Reports of included studies (n = ", fmt(n_included), ")")))
down(b4, b5["top"] )
segments(o1["xc"], o1["bottom"], o1["xc"], b5["top"] + 4, lwd = 1.1)
segments(b4["xc"], b4["bottom"] - 0, b4["xc"], b5["top"] + 4, lwd = 1.1)
segments(b4["xc"], b5["top"] + 4, o1["xc"], b5["top"] + 4, lwd = 1.1)
arrows(b5["xc"], b5["top"] + 4, b5["xc"], b5["top"], length = .09, lwd = 1.1, angle = 22)

b6 <- bx(52, 16, 76, c("Analysis data set (250 rows in the compiled data):",
                       "removed: 27 pooled rows entered with their subgroups, 2 rows of Suwazono 2011 (4 groups replaced by 2),",
                       "6 groups without reported age (2 reports) and 18 groups of cohorts covered by a retained report.",
                       "Analysed: 42 studies, 197 exposure groups and 29,713 participants."),
         fill = "grey96", lty = 2)
down(b5, b6["top"])

invisible(dev.off())
cat("\nwrote", OUT, "\n")
