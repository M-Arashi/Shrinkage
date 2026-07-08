## make_npn_figures.R -- F1 (simulation-only) figures for the nonparanormal paper.
source("mens_core.R")

mp_pdf <- function(x, g){lo<-(1-sqrt(g))^2;hi<-(1+sqrt(g))^2
  ifelse(x>lo&x<hi, sqrt((hi-x)*(x-lo))/(2*pi*g*x),0)}

cols6 <- c(SCM="#455a64", LW="#1565c0", NLSW="#c62828", Tyler="#6a1b9a",
           Kendall="#ef6c00", MENS="#1b5e20")

## ---- Figure 1: marginal invariance (raw histograms vs collapsed NS spectra)
fig_invariance <- function(file="fig_invariance.png") {
  d <- readRDS("npn_invariance.rds")
  banks <- d$banks; g <- d$gamma
  png(file, width=1500, height=760, res=150)
  layout(matrix(1:8, 2, 4, byrow=TRUE))
  par(mar=c(3.6,3.6,2.4,1), mgp=c(2.2,0.7,0))
  labs <- c(identity="identity", lognormal="lognormal",
            cubic="cubic", logistic="logistic")
  ## top row: raw data histograms (a transformed coordinate) -- differ wildly
  for (bk in banks) {
    x <- d$raw[[bk]]
    xt <- x[is.finite(x)]; q <- quantile(xt, c(.01,.99))
    hist(xt[xt>=q[1]&xt<=q[2]], breaks=40, col="grey85", border="grey60",
         main=paste0("raw margin: ", labs[bk]), xlab="value", ylab="freq")
  }
  ## bottom row: normal-scores eigenvalue spectra -- all match same MP law
  xs <- seq((1-sqrt(g))^2,(1+sqrt(g))^2, length.out=400)
  for (bk in banks) {
    ev <- d$spectra[[bk]]
    hist(ev, breaks=40, freq=FALSE, col="#c8e6c9", border="#66bb6a",
         main=paste0("NS spectrum: ", labs[bk]), xlab="eigenvalue", ylab="density",
         xlim=range(xs)+c(-0.1,0.1), ylim=c(0,max(mp_pdf(xs,g))*1.15))
    lines(xs, mp_pdf(xs,g), col="red", lwd=2)
  }
  dev.off(); cat("wrote",file,"\n")
}

## ---- Figure 2: accuracy boxplots (op-norm and Frobenius) across replications
fig_accuracy_box <- function(file="fig_accuracy_box.png") {
  a <- readRDS("npn_accuracy.rds"); ests <- colnames(a$OP)
  png(file, width=1400, height=620, res=150)
  par(mfrow=c(1,2), mar=c(4.5,4,2.2,1), mgp=c(2.4,0.7,0))
  boxplot(a$OP, col=cols6[ests], border="grey30", outpch=20, outcol="grey50",
          ylab="operator-norm loss", main="(a) Operator-norm loss", las=2)
  boxplot(a$FR, col=cols6[ests], border="grey30", outpch=20, outcol="grey50",
          ylab="Frobenius loss", main="(b) Frobenius loss", las=2)
  dev.off(); cat("wrote",file,"\n")
}

## ---- Figure 3: spike boxplots (lambda1 and alignment) vs theta, threshold marked
fig_spike_box <- function(file="fig_spike_box.png") {
  s <- readRDS("npn_spike_box.rds")
  g <- s$gamma; thc <- sqrt(g); lamplus <- (1+sqrt(g))^2
  th <- s$thetas; labs <- sprintf("%.2f", th)
  ## theory curves
  tg <- seq(0.05,2.3,length.out=200)
  phi <- ifelse(tg>thc, (1+tg)*(1+g/tg), lamplus)
  cth <- ifelse(tg>thc, (1-g/tg^2)/(1+g/tg), 0)
  png(file, width=1400, height=620, res=150)
  par(mfrow=c(1,2), mar=c(4.2,4,2.2,1), mgp=c(2.4,0.7,0))
  ## (a) lambda1 boxplots at each theta + theory curve
  boxplot(as.data.frame(s$lam1), names=labs, col="#c8e6c9", border="grey30",
          outpch=20, xlab=expression(theta), ylab=expression(hat(lambda)[1]),
          main="(a) Leading eigenvalue")
  ## overlay theory at positions 1..4 mapped to theta
  pos <- seq_along(th)
  points(pos, ifelse(th>thc,(1+th)*(1+g/th),lamplus), pch=23, bg="red", cex=1.3)
  abline(h=lamplus, lty=2, col="grey50")
  legend("topright", c("theory","edge"), pch=c(23,NA), pt.bg=c("red",NA),
         lty=c(NA,2), col=c("black","grey50"), bty="n")
  ## (b) alignment boxplots
  boxplot(as.data.frame(s$cos2), names=labs, col="#bbdefb", border="grey30",
          outpch=20, xlab=expression(theta), ylim=c(0,1),
          ylab=expression("|<"*hat(v)[1]*","*v[1]*">|"^2),
          main="(b) Eigenvector alignment")
  points(pos, ifelse(th>thc,(1-g/th^2)/(1+g/th),0), pch=23, bg="red", cex=1.3)
  dev.off(); cat("wrote",file,"\n")
}

## ---- Figure 4: portfolio GMV risk-ratio boxplots (log scale)
fig_port_box <- function(file="fig_port_box.png") {
  p <- readRDS("npn_port.rds"); ests <- colnames(p$RR)
  RR <- p$RR; RR[RR<=0] <- NA
  png(file, width=1100, height=620, res=150)
  par(mar=c(4.5,4.2,2.2,1), mgp=c(2.6,0.7,0))
  boxplot(RR, col=cols6[ests], border="grey30", outpch=20, outcol="grey50",
          log="y", ylab="GMV risk ratio (log scale, oracle = 1)",
          main="Minimum-variance risk ratio", las=2)
  abline(h=1, lty=2, col="red")
  dev.off(); cat("wrote",file,"\n")
}

## ---- Figure 5: spectral-density small multiple across banks + growing n
fig_spectral <- function(file="fig_spectral_npn.png") {
  set.seed(909)
  g <- 0.5
  configs <- list(c(150,300), c(300,600))
  banks <- c("mixed","logistic")
  png(file, width=1400, height=720, res=150)
  par(mfrow=c(2,2), mar=c(3.8,3.8,2.4,1), mgp=c(2.2,0.7,0))
  for (cf in configs) for (bk in banks) {
    p<-cf[1]; n<-cf[2]; S12<-diag(p)
    X <- gen_npn_bank(n,p,S12,bk)
    ev <- eigen(scm(normal_scores(X)),symmetric=TRUE,only.values=TRUE)$values
    xs <- seq((1-sqrt(g))^2,(1+sqrt(g))^2,length.out=400)
    hist(ev, breaks=40, freq=FALSE, col="grey85", border="grey60",
         main=sprintf("%s bank, (p,n)=(%d,%d)", bk, p, n),
         xlab="eigenvalue", ylab="density",
         xlim=range(xs)+c(-0.1,0.1), ylim=c(0,max(mp_pdf(xs,g))*1.15))
    lines(xs, mp_pdf(xs,g), col="red", lwd=2)
  }
  dev.off(); cat("wrote",file,"\n")
}

fig_invariance()
fig_accuracy_box()
fig_spike_box()
fig_port_box()
fig_spectral()
cat("all F1 figures done\n")
