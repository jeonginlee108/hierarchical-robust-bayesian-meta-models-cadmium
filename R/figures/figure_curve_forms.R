# Figure 1: forms of the piecewise linear and Hill dose-response curves (schematic, no data). Output: outputs/figures/fig_curve_forms.png.
source("R/figures/plot_style.R")
sym <- function(x, y, e) text(x, y, e, cex = 0.95, col = "grey15")
drop_line <- function(x, y) segments(x, par("usr")[3], x, y, col = C$blue, lty = 3, lwd = 0.9)
key <- function(e) legend("topleft", legend = e, bty = "o", bg = "white", box.col = "grey75", box.lwd = 0.5, cex = 0.85, inset = 0.015, x.intersp = 0.1)
labs <- function() { xlab(expression("Dose, " * italic(d))); ylab(expression("Mean response, " * mu(italic(d))), line = 2.9) }

dev_open("fig_curve_forms.png", 3.4, 4.9); par(mfrow = c(2, 1)); style(mar = c(2.8, 4.2, 1.5, 0.7))
a1 <- 1.5; b1 <- 0.1; dl <- 5.8; b2 <- 1.15; a2 <- a1 + b1 * dl; xm <- 10
canvas(c(0, xm), c(0, 7.4), xat = dl, xlabels = expression(delta), yat = c(a1, a2), ylabels = expression(alpha[1], alpha[2]), xaxs = "i", yaxs = "i")
ttl("Piecewise linear (PL) curve"); labs(); drop_line(dl, a2)
lines(c(0, dl, xm), c(a1, a2, a2 + b2 * (xm - dl)), col = C$blue, lwd = 1.7)
sym(dl / 2, a1 + b1 * dl / 2 - 0.42, expression(beta[1])); sym(8.45, a2 + b2 * (8.0 - dl) - 0.1, expression(beta[2]))
key(expression(alpha[1] * ": background response", beta[1] * ": slope before the breakpoint", delta * ": breakpoint",
                                   alpha[2] * ": response at the breakpoint", beta[2] * ": slope after the breakpoint"))
al <- 1.3; gm <- 3.6; kp <- 5.0; et <- 5; hill <- function(d, eta = et) al + gm * d^eta / (d^eta + kp^eta); d <- seq(0, xm, length.out = 600)
canvas(c(0, xm), c(0, 7.4), xat = kp, xlabels = expression(kappa), yat = c(al, al + gm / 2, al + gm),
       ylabels = expression(alpha, alpha + gamma / 2, alpha + gamma), xaxs = "i", yaxs = "i")
ttl("Hill curve"); labs(); drop_line(kp, al + gm / 2)
for (e in c(2, 14)) lines(d, hill(d, e), col = "grey62", lwd = 0.9)
lines(d, hill(d), col = C$blue, lwd = 1.7)
text(2.75, 2.55, expression("smaller " * eta), adj = c(1, 0.5), cex = 0.85, col = "grey35"); text(5.45, 4.42, expression("larger " * eta), adj = c(1, 0.5), cex = 0.85, col = "grey35")
key(expression(alpha * ": background response", gamma * ": amplitude", kappa * ": half-maximal dose (ED50)",
                                   eta * ": Hill exponent (steepness)"))
invisible(dev.off()); cat("written:", file.path(FD, "fig_curve_forms.png"), "\n")
