################################################################################
## mens_realdata_core.R
## Estimators for the S&P 500 minimum-variance application.
## Implements exactly the two estimators compared in the paper's real-data
## section: MENS (Algorithm 1) and Ledoit-Wolf LINEAR shrinkage toward identity.
## Covariance is formed from a correlation estimate rescaled by robust (MAD)
## marginal scales, following Remark (correlation -> covariance) in the paper.
################################################################################

suppressMessages({library(MASS); library(Matrix)})

cov2cor_safe <- function(S){ d<-sqrt(pmax(diag(S),1e-12)); S/outer(d,d) }

## ---- normal scores (rank -> Gaussian quantile), column-wise -----------------
normal_scores <- function(X){
  n <- nrow(X)
  R <- apply(X, 2, rank, ties.method="average")
  qnorm(R/(n+1))
}

## ---- analytic Ledoit-Wolf (2020) nonlinear shrinkage of eigenvalues ---------
## Epanechnikov kernel, variable bandwidth h_j = lambda_j * n^{-1/3}, closed-form
## density + Hilbert transform; then eq (mens_shrinkage) and PAV isotonization.
lw2020_nls <- function(lambda, n){
  p <- length(lambda); lambda <- pmax(lambda,0); c_ratio <- p/n
  h <- n^(-1/3)
  L  <- matrix(lambda,p,p); Lt <- t(L)
  hj <- pmax(lambda*h,1e-12); Hj <- matrix(hj,p,p,byrow=TRUE)
  x  <- (L-Lt)/Hj
  dens_k <- ifelse(abs(x)<sqrt(5), (3/(4*sqrt(5)))*(1-x^2/5)/Hj, 0)
  ftil <- rowMeans(dens_k)
  hk <- function(x){
    v <- (-3*x/(10*pi)) + (3/(4*sqrt(5)*pi))*(1-x^2/5)*log(abs((sqrt(5)-x)/(sqrt(5)+x)))
    v[!is.finite(v)] <- 0; v }
  Htil <- rowMeans(hk(x)/Hj)
  denom <- (pi*c_ratio*lambda*ftil)^2 + (1-c_ratio-pi*c_ratio*lambda*Htil)^2
  d <- lambda/denom
  d[!is.finite(d)] <- lambda[!is.finite(d)]
  ord <- order(lambda)
  d[ord] <- pmax(isoreg(pmax(d[ord],1e-8))$yf, 1e-8)   # PAV, floor
  d
}
nls_shrink_matrix <- function(S,n){
  S <- (S+t(S))/2; e <- eigen(S,symmetric=TRUE)
  d <- lw2020_nls(e$values,n); e$vectors %*% (d*t(e$vectors))
}

## ---- MENS correlation estimator (Algorithm 1) -------------------------------
mens_cor <- function(X){
  n <- nrow(X); Z <- normal_scores(X)
  S <- crossprod(Z)/n
  cov2cor_safe(nls_shrink_matrix(S,n))
}

## ---- Ledoit-Wolf LINEAR shrinkage toward identity (correlation scale) --------
## Ledoit-Wolf (2004) optimal linear intensity, target = identity.
lw_lin_cor <- function(X){
  n <- nrow(X); p <- ncol(X)
  Xc <- scale(X, center=TRUE, scale=TRUE)
  S  <- crossprod(Xc)/n
  mu <- sum(diag(S))/p
  d2 <- sum((S-mu*diag(p))^2)/p
  bbar2 <- 0
  for(i in 1:n){ zi<-Xc[i,]; Mi<-outer(zi,zi)-S; bbar2<-bbar2+sum(Mi^2) }
  bbar2 <- bbar2/(n^2*p)
  b2 <- min(bbar2,d2); rho <- if(d2>0) b2/d2 else 0
  cov2cor_safe(rho*mu*diag(p)+(1-rho)*S)
}

## ---- correlation -> covariance via robust MAD marginal scales (Remark) -------
## Returns a covariance matrix on the return scale.
to_cov <- function(cor_hat, X){
  s <- apply(X, 2, mad)                 # robust scale per asset
  s[s<=0] <- apply(X[,s<=0,drop=FALSE],2,sd)
  D <- diag(s); D %*% cor_hat %*% D
}

## ---- global minimum-variance long-short weights -----------------------------
gmv_weights <- function(Sig){
  p <- ncol(Sig); one <- rep(1,p)
  w <- solve(Sig + 1e-10*diag(p), one)
  as.numeric(w/sum(w))
}
