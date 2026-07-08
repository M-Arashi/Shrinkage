## run_npn_sim.R -- nonparanormal-only simulations producing per-replication
## data (for boxplots) and the marginal-invariance experiment.
## Usage: Rscript run_npn_sim.R <task>   task in {accuracy, ks, invariance, port}
source("mens_core.R")
task <- commandArgs(trailingOnly = TRUE)[1]

ests <- c("SCM","LW","NLSW","Tyler","Kendall","MENS")
run_fits <- function(X) list(
  SCM=scm_est(X), LW=lw_lin_est(X), NLSW=nlsw_est(X),
  Tyler=tyler_est(X), Kendall=kendall_est(X), MENS=mens_est(X))

## ---- accuracy: per-replication op & Frobenius loss, nonparanormal (mixed bank)
if (task == "accuracy") {
  set.seed(4041)
  p <- 150; n <- 300; B <- 60
  Sig <- make_Sigma(p, "ar1", 0.5); S12 <- sqrt_mat(Sig)
  OP <- FR <- matrix(NA_real_, B, length(ests), dimnames = list(NULL, ests))
  for (b in 1:B) {
    X <- gen_npn_bank(n, p, S12, "mixed")
    fits <- run_fits(X)
    for (e in ests) { OP[b,e] <- op_loss(fits[[e]], Sig); FR[b,e] <- fro_loss(fits[[e]], Sig) }
  }
  saveRDS(list(OP=OP, FR=FR, p=p, n=n, B=B), "npn_accuracy.rds")
  cat("accuracy done. MENS op mean:", round(mean(OP[,"MENS"]),3), "\n")
}

## ---- ks: KS(ESD, MP) vs n, nonparanormal, TWO marginal banks (invariance)
if (task == "ks") {
  set.seed(4042)
  mp_pdf <- function(x, g){lo<-(1-sqrt(g))^2;hi<-(1+sqrt(g))^2
    ifelse(x>lo&x<hi, sqrt((hi-x)*(x-lo))/(2*pi*g*x),0)}
  mp_cdf <- function(q,g){lo<-(1-sqrt(g))^2;hi<-(1+sqrt(g))^2
    sapply(q,function(t){if(t<=lo)return(0);if(t>=hi)return(1)
      integrate(mp_pdf,lo,t,g=g,subdivisions=400,rel.tol=1e-7)$value})}
  configs <- list(c(50,200),c(100,200),c(150,150),c(200,400),c(250,500))
  banks <- c("mixed","lognormal","logistic")
  B <- 40
  out <- array(NA, c(length(banks), length(configs)),
               dimnames=list(banks, sapply(configs,function(z)paste0("(",z[1],",",z[2],")"))))
  for (bi in seq_along(banks)) for (ci in seq_along(configs)) {
    p<-configs[[ci]][1]; n<-configs[[ci]][2]; g<-p/n; S12<-diag(p)
    ks<-numeric(B)
    for (b in 1:B) {
      X <- gen_npn_bank(n,p,S12,banks[bi])
      ev <- sort(pmax(eigen(scm(normal_scores(X)),symmetric=TRUE,only.values=TRUE)$values,0))
      Fn<-ecdf(ev); grid<-seq((1-sqrt(g))^2,(1+sqrt(g))^2,length.out=150)
      ks[b]<-max(abs(Fn(grid)-mp_cdf(grid,g)))
    }
    out[bi,ci]<-mean(ks)
  }
  saveRDS(out, "npn_ks.rds"); print(round(out,4))
}

## ---- invariance: same latent Sigma, several banks; raw histograms + NS spectra
if (task == "invariance") {
  set.seed(4043)
  p <- 200; n <- 400; g <- p/n
  Sig <- make_Sigma(p,"ar1",0.5); S12 <- sqrt_mat(Sig)
  Y <- gen_gaussian_latent(n, p, S12)     # SINGLE latent draw, shared across banks
  banks <- c("identity","lognormal","cubic","logistic")
  raw_col1 <- list(); ns_spectra <- list()
  for (bk in banks) {
    X <- marginal_banks[[bk]](Y)
    raw_col1[[bk]] <- X[,2]                # a transformed coordinate (col 2)
    ns_spectra[[bk]] <- eigen(scm(normal_scores(X)),symmetric=TRUE,only.values=TRUE)$values
  }
  saveRDS(list(banks=banks, raw=raw_col1, spectra=ns_spectra, gamma=g, p=p, n=n),
          "npn_invariance.rds")
  cat("invariance done for banks:", paste(banks,collapse=", "), "\n")
}

## ---- port: per-replication GMV risk ratio, nonparanormal
if (task == "port") {
  set.seed(4044)
  p <- 120; n <- 240; B <- 50
  Sig <- make_Sigma(p,"ar1",0.5); S12 <- sqrt_mat(Sig)
  RR <- matrix(NA_real_, B, length(ests), dimnames=list(NULL, ests))
  for (b in 1:B) {
    X <- gen_npn_bank(n,p,S12,"mixed"); fits <- run_fits(X)
    for (e in ests) RR[b,e] <- risk_ratio(fits[[e]], Sig)
  }
  saveRDS(list(RR=RR,p=p,n=n,B=B), "npn_port.rds")
  cat("port done. MENS RR median:", round(median(RR[,"MENS"]),3), "\n")
}
