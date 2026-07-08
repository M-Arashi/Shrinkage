## make_realdata_fig.R -- one figure for the S&P 500 GMV application.
## (a) cumulative out-of-sample wealth of the GMV portfolio (MENS vs LW)
## (b) rolling condition number of the estimated correlation (MENS vs LW)
r <- readRDS("realdata_results.rds")
dates <- r$oos_dates
cumL <- cumprod(1 + r$oos_ret$LW)
cumM <- cumprod(1 + r$oos_ret$MENS)
## rebalance dates for panel (b): one per window; approximate with evenly spaced
reb_idx <- seq(1, length(dates), by=r$hold)
reb_dates <- dates[reb_idx][seq_along(r$condno$MENS)]

colM <- "#1b5e20"; colL <- "#1565c0"

pdf("fig_realdata.pdf", width=9.2, height=3.8)
par(mfrow=c(1,2), mar=c(3.8,4,2.4,1), mgp=c(2.4,0.7,0), cex.axis=0.9)

## (a) cumulative wealth
plot(dates, cumM, type="l", lwd=2.2, col=colM, xlab="", ylab="cumulative return (gross of costs)",
     main="(a) Out-of-sample GMV portfolio wealth",
     ylim=range(c(cumL,cumM)))
lines(dates, cumL, lwd=2.2, col=colL)
legend("topleft", c("MENS","LW (linear)"), col=c(colM,colL), lwd=2.2, bty="n")
volM <- sd(r$oos_ret$MENS)*sqrt(252); volL <- sd(r$oos_ret$LW)*sqrt(252)
mtext(sprintf("ann. vol: MENS %.1f%%  vs  LW %.1f%%", 100*volM, 100*volL),
      side=3, line=0.2, cex=0.8)

## (b) rolling condition number (log scale)
ylim <- range(c(r$condno$LW, r$condno$MENS))
plot(reb_dates, r$condno$MENS, type="l", lwd=2.2, col=colM, log="y",
     xlab="", ylab="condition number (log scale)",
     main="(b) Conditioning of the correlation estimate", ylim=ylim)
lines(reb_dates, r$condno$LW, lwd=2.2, col=colL)
legend("topright", c("MENS","LW (linear)"), col=c(colM,colL), lwd=2.2, bty="n")

dev.off()
cat("wrote fig_realdata.pdf\n")
