################################################################################
## mens_core.R
## Shared routines for the MENS simulation study (nonparanormal revision).
##
## Implements:
##   - normal_scores()        : rank -> normal-scores transform
##   - lw2020_nls()           : analytical Ledoit-Wolf (2020) nonlinear shrinkage
##                              of a set of sample eigenvalues (Epanechnikov
##                              kernel, variable bandwidth, closed-form Hilbert
##                              transform). Reference: Ledoit & Wolf (2020),
##                              "Analytical nonlinear shrinkage of large-
##                              dimensional covariance matrices," Ann. Statist.
##                              48(5):3043-3065.
##   - estimators: scm, lw_lin, nlsw (Gaussian NLS), tyler, kendall, mens
##   - data generators: nonparanormal (Gaussian copula + monotone margins) and
##                      beyond-scope (elliptical t, contaminated, non-elliptical)
##   - loss functions: operator-norm, Frobenius, portfolio risk ratio
##
## NOTE ON PROVENANCE: this is a reference implementation written for the
## revision. The analytical shrinkage uses the standard Ledoit-Wolf (2020)
## closed form. Numbers produced here should be reproduced against the authors'
## own pipeline before final submission.
################################################################################

suppressMessages({library(MASS); library(Matrix)})

## ------------------------------------------------------------------ utilities
cov2cor_safe <- function(S) {
  d <- sqrt(pmax(diag(S), 1e-12)); S / outer(d, d)
}
sqrt_mat <- function(S) {
  e <- eigen((S + t(S))/2, symmetric = TRUE)
  e$vectors %*% (sqrt(pmax(e$values, 0)) * t(e$vectors))
}
scm <- function(Z) crossprod(Z) / nrow(Z)   # (1/n) Z^T Z, columns = variables

## normal-scores transform of an n x p data matrix
normal_scores <- function(X) {
  n <- nrow(X)
  R <- apply(X, 2, rank, ties.method = "average")
  qnorm(R / (n + 1))
}

## ---------------------------------------------- Ledoit-Wolf (2020) analytic NLS
## Input:  lambda = vector of sample eigenvalues (length p), n = sample size
## Output: vector of shrunk eigenvalues (length p)
lw2020_nls <- function(lambda, n) {
  p <- length(lambda)
  lambda <- pmax(lambda, 0)
  ## effective sample size / concentration
  c_ratio <- p / n
  ## bandwidth (Ledoit-Wolf 2020, eq. for h): h = n^{-1/3}
  h <- n^(-1/3)
  ## For each eigenvalue evaluate the Epanechnikov-kernel density estimate and
  ## its Hilbert transform (closed forms in Ledoit-Wolf 2020, Sec. 3).
  ## Variable bandwidth: h_j = lambda_j * h.
  L <- matrix(lambda, p, p)                 # L[i,j] = lambda[i]
  Lt <- t(L)                                # Lt[i,j] = lambda[j]
  hj <- pmax(lambda * h, 1e-12)             # bandwidth per column j
  Hj <- matrix(hj, p, p, byrow = TRUE)      # Hj[i,j] = hj[j]
  ## x = (lambda_i - lambda_j) / (h_j)  scaled by lambda_j (variable bw)
  x <- (L - Lt) / Hj
  ## Epanechnikov density on support |x| <= sqrt(5)
  dens_k <- ifelse(abs(x) < sqrt(5),
                   (3 / (4 * sqrt(5))) * (1 - x^2 / 5) / Hj, 0)
  ftilde <- rowMeans(dens_k)                # density estimate at each lambda_i
  ## Hilbert transform of Epanechnikov kernel (closed form)
  ## Htilde kernel:
  hk <- function(x) {
    val <- (-3 * x / (10 * pi)) +
      (3 / (4 * sqrt(5) * pi)) * (1 - x^2 / 5) *
      log(abs((sqrt(5) - x) / (sqrt(5) + x)))
    val[!is.finite(val)] <- 0
    val
  }
  Hilb_k <- hk(x) / Hj
  Htilde <- rowMeans(Hilb_k)
  ## oracle shrinkage (Ledoit-Wolf 2020, eq. (dtilde))
  denom <- (pi * c_ratio * lambda * ftilde)^2 +
           (1 - c_ratio - pi * c_ratio * lambda * Htilde)^2
  dtilde <- lambda / denom
  ## For the (approximately) null eigenvalues when p>n they are handled by the
  ## same formula; guard against zeros.
  dtilde[!is.finite(dtilde)] <- lambda[!is.finite(dtilde)]
  ## enforce positivity and monotonicity (pool-adjacent-violators in increasing
  ## eigenvalue order)
  ord <- order(lambda)
  d_ord <- pmax(dtilde[ord], 1e-8)
  d_pav <- isoreg(d_ord)$yf                 # monotone nondecreasing
  dtilde[ord] <- pmax(d_pav, 1e-8)
  dtilde
}

## apply nonlinear shrinkage to a symmetric PSD matrix (returns shrunk matrix)
nls_shrink_matrix <- function(S, n) {
  S <- (S + t(S)) / 2
  e <- eigen(S, symmetric = TRUE)
  d <- lw2020_nls(e$values, n)
  e$vectors %*% (d * t(e$vectors))
}

## ------------------------------------------------------------------ estimators
## All estimators return a correlation-scale matrix estimate of the latent Sigma.

## sample correlation
scm_est <- function(X) cov2cor_safe(cov(X))

## Ledoit-Wolf linear shrinkage toward the identity (correlation scale).
## Reference: Ledoit & Wolf (2004), JMVA 88:365-411. Implemented on the
## correlation matrix with target = identity (mean eigenvalue = 1).
lw_lin_est <- function(X) {
  n <- nrow(X); p <- ncol(X)
  Xc <- scale(X, center = TRUE, scale = TRUE)   # standardize -> work on corr
  S  <- crossprod(Xc) / n                        # sample correlation (MLE scale)
  mu <- sum(diag(S)) / p                          # = 1 for correlation
  ## d^2 = || S - mu I ||_F^2 / p
  d2 <- sum((S - mu * diag(p))^2) / p
  ## b-bar^2 = (1/p) sum_k || x_k x_k^T - S ||^2 / n^2 , then b2 = min(bbar2, d2)
  bbar2 <- 0
  for (i in 1:n) {
    zi <- Xc[i, ]
    Mi <- outer(zi, zi) - S
    bbar2 <- bbar2 + sum(Mi^2)
  }
  bbar2 <- bbar2 / (n^2 * p)
  b2 <- min(bbar2, d2)
  rho <- if (d2 > 0) b2 / d2 else 0
  Shrunk <- rho * mu * diag(p) + (1 - rho) * S
  cov2cor_safe(Shrunk)
}

## Gaussian analytic nonlinear shrinkage of the sample correlation
nlsw_est <- function(X) {
  n <- nrow(X)
  S <- cov2cor_safe(cov(X))
  cov2cor_safe(nls_shrink_matrix(S, n))
}

## Tyler M-estimator of scatter (shape), then Gaussian NLS
tyler_est <- function(X, tol = 1e-6, maxit = 100) {
  n <- nrow(X); p <- ncol(X)
  Xc <- scale(X, center = TRUE, scale = FALSE)
  V <- diag(p)
  for (it in 1:maxit) {
    Vinv <- tryCatch(solve(V), error = function(e) solve(V + 1e-6 * diag(p)))
    d <- rowSums((Xc %*% Vinv) * Xc)        # quadratic forms
    d[d < 1e-12] <- 1e-12
    W <- (Xc / sqrt(d))
    Vnew <- (p / n) * crossprod(W)
    Vnew <- Vnew / mean(diag(Vnew))
    if (max(abs(Vnew - V)) < tol) { V <- Vnew; break }
    V <- Vnew
  }
  cov2cor_safe(nls_shrink_matrix(cov2cor_safe(V), n))
}

## sin-transformed Kendall matrix (no nonlinear shrinkage) -> PSD projection
.fastkendall_loaded <- FALSE
if (file.exists("fastkendall.so")) {
  dyn.load("fastkendall.so"); .fastkendall_loaded <- TRUE
}
kendall_tau_mat <- function(X) {
  if (.fastkendall_loaded) {
    storage.mode(X) <- "double"
    .Call("fast_kendall", X, nrow(X), ncol(X))
  } else cor(X, method = "kendall")
}
kendall_mat <- function(X) {
  tau <- kendall_tau_mat(X)
  S <- sin(pi/2 * tau)
  diag(S) <- 1
  (S + t(S)) / 2
}
kendall_est <- function(X) {
  ## naive sin(Kendall) with PSD projection (no NLS) -- a competitor
  S <- kendall_mat(X)
  e <- eigen(S, symmetric = TRUE)
  vals <- pmax(e$values, 1e-6)
  cov2cor_safe(e$vectors %*% (vals * t(e$vectors)))
}

## MENS: normal-scores covariance + analytic nonlinear shrinkage
mens_est <- function(X) {
  n <- nrow(X)
  Z <- normal_scores(X)
  S <- scm(Z)                                # (1/n) Z^T Z
  cov2cor_safe(nls_shrink_matrix(S, n))
}

## ------------------------------------------------------------------ generators
## Latent correlation structures
make_Sigma <- function(p, type = c("ar1","identity","spiked"), rho = 0.5,
                        theta = NULL) {
  type <- match.arg(type)
  if (type == "identity") return(diag(p))
  if (type == "ar1") {
    idx <- 0:(p-1)
    return(rho ^ abs(outer(idx, idx, "-")))
  }
  if (type == "spiked") {
    v <- rep(1/sqrt(p), p)
    return(diag(p) + theta * tcrossprod(v))
  }
}

## Gaussian latent vector y ~ N(0, Sigma) using precomputed sqrt
gen_gaussian_latent <- function(n, p, S12) {
  matrix(rnorm(n * p), n, p) %*% S12
}

## elliptical latent vector via radial generator (for beyond-scope designs)
## y =_d xi * Sigma^{1/2} u, with u uniform on sphere; we build it as
## y = R * (g / ||g||) with g ~ N(0, Sigma) to get the correct elliptical law.
gen_elliptical_latent <- function(n, p, S12, gen = c("gauss","t8","t5","t45",
                                                     "lognorm","contam")) {
  gen <- match.arg(gen)
  G <- matrix(rnorm(n * p), n, p) %*% S12    # N(0, Sigma) rows
  norms <- sqrt(rowSums((matrix(rnorm(n*p),n,p))^2))  # placeholder (unused)
  ## Build elliptical by scaling standard normal vector's radius.
  ## Represent y_i = xi_i * Sigma^{1/2} u_i. Equivalent: draw g ~ N(0,Sigma),
  ## then y = (xi / ||Sigma^{-1/2} g||_?) ... simpler: use scale mixture forms.
  Z <- matrix(rnorm(n * p), n, p) %*% S12    # N(0, Sigma)
  radial <- switch(gen,
    gauss   = rep(1, n),
    t8      = sqrt(8  / rchisq(n, df = 8)),
    t5      = sqrt(5  / rchisq(n, df = 5)),
    t45     = sqrt(4.5/ rchisq(n, df = 4.5)),
    lognorm = exp(rnorm(n, 0, 0.5)),
    contam  = ifelse(runif(n) < 0.05, 3, 1)
  )
  Z * radial                                  # scale-mixture: elliptical
}

## Apply a fixed bank of strictly-increasing marginal transformations.
## For nonparanormal designs this is applied to a GAUSSIAN latent vector so the
## copula stays Gaussian (theory applies). For beyond-scope elliptical designs
## the same bank is applied to an elliptical latent (theory does NOT apply).
apply_marginal_bank <- function(Y) {
  p <- ncol(Y)
  out <- Y
  g <- (seq_len(p) - 1) %% 3
  ## group 0: identity ; group 1: exp (lognormal-type) ; group 2: sign*|.|^3
  id1 <- which(g == 1); id2 <- which(g == 2)
  if (length(id1)) out[, id1] <- exp(Y[, id1])
  if (length(id2)) out[, id2] <- sign(Y[, id2]) * abs(Y[, id2])^3
  out
}

## Named marginal banks (all strictly increasing) for the marginal-invariance
## demonstration. Each takes a Gaussian latent matrix Y and returns observed X;
## the Gaussian copula (hence the latent correlation) is identical across banks.
marginal_banks <- list(
  identity   = function(Y) Y,
  mixed      = function(Y) apply_marginal_bank(Y),                 # exp / cubic / id
  lognormal  = function(Y) exp(Y),                                 # all lognormal
  cubic      = function(Y) sign(Y) * abs(Y)^3,                     # all heavy cubic
  logistic   = function(Y) qlogis(pnorm(Y))                        # heavy-tailed logistic margins
)
gen_npn_bank <- function(n, p, S12, bank = "mixed") {
  Y <- gen_gaussian_latent(n, p, S12)
  marginal_banks[[bank]](Y)
}

## Full generators returning the OBSERVED data matrix X (n x p)
## nonparanormal: Gaussian copula + monotone margins  (THEORY APPLIES)
gen_nonparanormal <- function(n, p, S12) {
  Y <- gen_gaussian_latent(n, p, S12)
  apply_marginal_bank(Y)
}
## beyond-scope elliptical: t / lognorm-radius / contaminated + monotone margins
gen_beyond_elliptical <- function(n, p, S12, gen) {
  Y <- gen_elliptical_latent(n, p, S12, gen)
  apply_marginal_bank(Y)
}
## beyond-scope non-elliptical: independent heavy-tailed coordinates mixed with
## a correlated Gaussian part (a genuine departure from the model)
gen_nonelliptical <- function(n, p, S12) {
  Y <- gen_gaussian_latent(n, p, S12)
  ## add independent t3 noise to break ellipticity, then monotone margins
  Y <- Y + 0.5 * matrix(rt(n * p, df = 3), n, p)
  apply_marginal_bank(Y)
}

## ------------------------------------------------------------------ losses
op_loss  <- function(Shat, Sigma) max(abs(eigen(Shat - Sigma, symmetric = TRUE,
                                               only.values = TRUE)$values))
fro_loss <- function(Shat, Sigma) sqrt(sum((Shat - Sigma)^2) / ncol(Sigma))

## GMV portfolio risk ratio: w'Sigma w / w*'Sigma w*, oracle = 1
risk_ratio <- function(Shat, Sigma) {
  p <- ncol(Sigma); one <- rep(1, p)
  w  <- solve(Shat + 1e-8*diag(p), one); w  <- w  / sum(w)
  ws <- solve(Sigma, one);              ws <- ws / sum(ws)
  as.numeric((t(w) %*% Sigma %*% w) / (t(ws) %*% Sigma %*% ws))
}
