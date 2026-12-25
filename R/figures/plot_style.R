# Common style of the figures (colours, axes, legends). Sourced by the figure scripts.
FD <- "outputs/figures"; dir.create(FD, showWarnings = FALSE, recursive = TRUE)
C <- list(blue = "#2166AC", green = "#1B8A5A", orange = "#D1541A", ink = "grey12", grey = "grey50")
L <- list(blue = "#A9CFEA", green = "#A8DCC4", orange = "#F8C8A4", grey = "grey86")
TK <- c(0.1, 0.3, 1, 3, 10, 30); xr <- c(-2.4, 3.4)
xl <- expression("Urinary cadmium (" * mu * "g/g creatinine)"); yl <- expression(log(beta[2] * MG[GM]))
dev_open <- function(file, w, h, ps = 7.5) png(file.path(FD, file), width = w, height = h, units = "in", res = 600, pointsize = ps)
style <- function(...) par(family = "sans", las = 1, mgp = c(1.9, 0.4, 0), tcl = -0.2, cex = 1, cex.axis = 0.9, cex.main = 1.05, font.main = 2,
                           lend = 1, ljoin = 1, col.axis = "grey15", ...)
ax <- function(side, ...) axis(side, ..., lwd = 0, lwd.ticks = 0.6, col.ticks = "grey30")
canvas <- function(xlim, ylim, xat = NULL, xlabels = xat, yat = NULL, ylabels = yat, guides = TRUE, xaxs = "r", yaxs = "r", xnum = TRUE, ynum = TRUE) {
  plot(NA, xlim = xlim, ylim = ylim, xlab = "", ylab = "", axes = FALSE, xaxs = xaxs, yaxs = yaxs)
  if (is.null(yat)) { yat <- axTicks(2); ylabels <- yat }; if (is.null(xat)) { xat <- axTicks(1); xlabels <- xat }
  if (guides) abline(h = yat, col = "grey93", lwd = 0.5)
  ax(1, at = xat, labels = if (xnum) xlabels else FALSE); ax(2, at = yat, labels = if (ynum) ylabels else FALSE); box(bty = "l", lwd = 0.7, col = "grey30") }
ttl <- function(main) title(main, line = 0.45, adj = 0)
xlab <- function(e, line = 1.6) mtext(e, 1, line = line, cex = 0.95)
ylab <- function(e, line = 1.9) mtext(e, 2, line = line, cex = 0.95, las = 0)
leg <- function(pos, ...) legend(pos, ..., bty = "o", bg = "white", box.col = "grey75", box.lwd = 0.5, cex = 0.85, inset = 0.015, x.intersp = 0.8)
ip <- function(label, pch, bg, edge = "white", pt.cex = 1, pt.lwd = 0.35) list(label = label, pch = pch, bg = bg, edge = edge, pt.cex = pt.cex, pt.lwd = pt.lwd, sym = 1.3)
il <- function(label, lty, lwd, col) list(label = label, lty = lty, lwd = lwd, col = col, sym = 2.6)
strip_legend <- function(items, cex = 0.9, gap = 1.7) {
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  fit <- function(cx, gp) { em <- strwidth("M", cex = cx); w <- sapply(items, function(it) (it$sym + 0.5) * em + strwidth(it$label, cex = cx))
    list(em = em, w = w, tot = sum(w) + gp * em * (length(items) - 1)) }
  f <- fit(cex, gap); while (f$tot >= 0.99 && cex > 0.55) { cex <- cex - 0.02; gap <- max(gap - 0.03, 0.9); f <- fit(cex, gap) }
  em <- f$em; w <- f$w; tot <- f$tot
  stopifnot(tot < 0.99); x <- (1 - tot) / 2; y <- 0.105 / par("fin")[2]
  for (k in seq_along(items)) { it <- items[[k]]; sw <- it$sym * em
    if (!is.null(it$lty)) segments(x, y, x + sw, y, lty = it$lty, lwd = it$lwd, col = it$col)
    if (!is.null(it$pch)) points(x + sw / 2, y, pch = it$pch, bg = it$bg, col = it$edge, cex = it$pt.cex, lwd = it$pt.lwd)
    text(x + sw + 0.5 * em, y, it$label, adj = c(0, 0.5), cex = cex, col = "grey15"); x <- x + w[k] + gap * em } }
pt <- function(x, y, pch, hue, cex = 0.7, edge = "white", lwd = 0.35) points(x, y, pch = pch, cex = cex, lwd = lwd, col = edge, bg = hue)
cd_canvas <- function(main, ylim, yl_, yat = NULL) { canvas(xr, ylim, xat = log(TK), xlabels = TK, yat = yat); ttl(main); xlab(xl); ylab(yl_) }
