## =====================================================================
## Simulation and figures for
##   "Minimax ridge estimators with improved conditioning for circular regressors"
##   M. Arashi
##
## Contents
##   1. Bessel-ratio spectrum of a first-harmonic von Mises design
##   2. Casella's (1985) existence index M* and shrinkage constants
##   3. Figure 1  (existence map and limits)
##   4. Table 1   (Monte Carlo risk and condition numbers)
##   5. Timing of the design diagnostic for growing (n, q)
##
## Data source  no external data, every design is simulated.
## Requirements base R (>= 4.0) only, packages stats, grDevices, graphics.
## Reproducibility  set.seed(20261130) at the top of every random block.
## Output  figures/fig1_existence.pdf, results/table1.csv, results/timing.csv
## =====================================================================

library(stats)
library(grDevices)
library(graphics)

dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

## ---------------------------------------------------------------------
## 1. Bessel ratios and the first-harmonic spectrum
## ---------------------------------------------------------------------
## rho_m(kappa) = I_m(kappa) / I_0(kappa); exponentially scaled Bessel
## functions avoid overflow for large kappa.
rho <- function(m, kappa) besselI(kappa, m, expon.scaled = TRUE) /
                          besselI(kappa, 0, expon.scaled = TRUE)

## Eigenvalues of the centred (cos, sin) block of one vM(mu, kappa) covariate
##   lambda_sin = A / kappa,   lambda_cos = 1 - A / kappa - A^2,   A = rho_1
lam_block <- function(kappa) {
  A <- rho(1, kappa)
  c(sin = A / kappa, cos = 1 - A / kappa - A^2)
}
## Population spectrum of q independent first-harmonic covariates
spec_pop <- function(kappas) unlist(lapply(kappas, lam_block), use.names = FALSE)

## ---------------------------------------------------------------------
## 2. Casella's existence index and shrinkage constants
## ---------------------------------------------------------------------
## M(a, lambda) = sum(a / lambda^2) / max(a / lambda^2) - 2
M_of <- function(a, lam) { v <- a / lam^2; sum(v) / max(v) - 2 }

## Constrained maximum of M over a_max / a_min <= lambda_1 / lambda_p
Mstar <- function(lam) {
  l <- sort(lam, decreasing = TRUE); p <- length(l)
  if (p < 3) return(l[p] / l[1] - 1)
  l[p] / l[1] - 1 + sum(pmin(1, l[1] * l[p] / l[2:(p - 1)]^2))
}

## Shrinkage pattern r^(j): r_i = min(1, lambda_i^2 / (lambda_j lambda_p)).
## j = 1 maximises M (no loss of conditioning); larger j improves the
## condition number, the minimum attainable value being lambda_j / lambda_p.
r_pattern <- function(l, j) pmin(1, l^2 / (l[j] * l[length(l)]))

## Casella's two choices, with the scale s that halves the minimax bound
##   s = m / (m + 2) * M(r, lambda) / max(r_i / lambda_i).
casella_constants <- function(l, m, choice = c("risk", "stability")) {
  choice <- match.arg(choice); p <- length(l)
  if (choice == "risk") {
    j <- 1
  } else {
    ok <- sapply(2:(p - 1), function(jj) M_of(r_pattern(l, jj), l) > 0)
    if (!any(ok)) return(NULL)          # no condition-improving minimax member
    j <- max((2:(p - 1))[ok])           # smallest lambda_j with M > 0
  }
  r <- r_pattern(l, j)
  Mr <- M_of(r, l)
  if (Mr <= 0) return(NULL)
  s <- m / (m + 2) * Mr / max(r / l)
  list(a = s * r, j = j, M = Mr)
}

## ---------------------------------------------------------------------
## von Mises sampler (Best and Fisher, 1979, Applied Statistics 28, 152-157)
## ---------------------------------------------------------------------
rvm <- function(n, mu, kappa) {
  tau <- 1 + sqrt(1 + 4 * kappa^2)
  rr  <- (tau - sqrt(2 * tau)) / (2 * kappa)
  r   <- (1 + rr^2) / (2 * rr)
  out <- numeric(0)
  while (length(out) < n) {
    k  <- 2 * (n - length(out)) + 10
    u1 <- runif(k); u2 <- runif(k); u3 <- runif(k)
    z  <- cos(pi * u1)
    f  <- (1 + r * z) / (r + z)
    cc <- kappa * (r - f)
    acc <- (cc * (2 - cc) - u2 > 0) | (log(cc / u2) + 1 - cc >= 0)
    th <- mu + sign(u3 - 0.5) * safe_acos(f)
    out <- c(out, th[acc])
  }
  (out[1:n] + pi) %% (2 * pi) - pi
}
safe_acos <- function(f) acos(pmin(1, pmax(-1, f)))

## Self-check of the sampler against E cos(theta - mu) = A(kappa)
set.seed(20261130)
chk <- sapply(c(0.5, 2, 20), function(k) mean(cos(rvm(2e5, 0, k))) - rho(1, k))
stopifnot(all(abs(chk) < 5e-3))

## Centred first-harmonic design for covariates with concentrations kappas
make_design <- function(n, kappas, mus = seq_along(kappas)) {
  X <- do.call(cbind, lapply(seq_along(kappas), function(j) {
    th <- rvm(n, mus[j], kappas[j]); cbind(cos(th), sin(th))
  }))
  sweep(X, 2, colMeans(X))
}

## ---------------------------------------------------------------------
## 3. Figure 1
## ---------------------------------------------------------------------
kgrid <- 10^seq(-1, 3, length.out = 161)
Mmap  <- outer(kgrid, kgrid, Vectorize(function(k1, k2) Mstar(spec_pop(c(k1, k2)))))

pdf("figures/fig1_existence.pdf", width = 8.6, height = 4.0)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 1.2, 1.0), mgp = c(2.6, 0.8, 0))
## (a) sign map of M*(kappa_1, kappa_2), two first-harmonic covariates
cols <- colorRampPalette(c("#b2182b", "#f7f7f7", "#2166ac"))(41)
lims <- max(abs(range(Mmap)))
image(log10(kgrid), log10(kgrid), Mmap, col = cols, zlim = c(-lims, lims),
      xlab = expression(log[10]~kappa[1]), ylab = expression(log[10]~kappa[2]),
      axes = FALSE)
axis(1); axis(2); box()
contour(log10(kgrid), log10(kgrid), Mmap, levels = 0, lwd = 2, drawlabels = FALSE, add = TRUE)
contour(log10(kgrid), log10(kgrid), Mmap, levels = c(-0.5, 0.5, 1), lty = 3,
        labcex = 0.7, add = TRUE)
## three-halves law  kappa_max = sqrt(2) kappa_min^(3/2) separates the signs
xx <- seq(0, 3, length.out = 100)
lines(xx, log10(sqrt(2)) + 1.5 * xx, lty = 2, lwd = 1.2)
lines(log10(sqrt(2)) + 1.5 * xx, xx, lty = 2, lwd = 1.2)
mtext("(a)", side = 3, adj = 0, line = 0.1)
## (b) M* along kappa_2 for fixed kappa_1, with the limits of Theorem 2
k2 <- 10^seq(-1, 5, length.out = 400)
plot(NA, xlim = range(log10(k2)), ylim = c(-1, 2.2),
     xlab = expression(log[10]~kappa[2]), ylab = expression(M^"*"))
abline(h = 0, col = "grey60")
k1s <- c(0.5, 2, 10); ltys <- 1:3
for (i in seq_along(k1s)) {
  lines(log10(k2), sapply(k2, function(k) Mstar(spec_pop(c(k1s[i], k)))), lty = ltys[i], lwd = 1.6)
  abline(h = lam_block(k1s[i])["sin"] / 2 - 1, lty = ltys[i], col = "grey45")
}
legend("topright", bty = "n", lty = ltys, lwd = 1.6, cex = 0.8,
       legend = c(expression(kappa[1] == 0.5), expression(kappa[1] == 2), expression(kappa[1] == 10)))
mtext("(b)", side = 3, adj = 0, line = 0.1)
dev.off()

## ---------------------------------------------------------------------
## 4. Table 1  Monte Carlo risk and condition numbers
## ---------------------------------------------------------------------
## Exact sampling scheme  conditionally on X, alpha_hat = P'beta_hat is
## N(alpha, sigma^2 D^{-1}) and m sigma_hat^2 / sigma^2 is chi^2_m, independent.
## Loss (beta_hat - beta)'(beta_hat - beta) / sigma^2 = ||alpha_hat - alpha||^2
## (sigma = 1). The least squares risk is sum(1 / lambda_i).
mc_design <- function(X, R = 4000, deltas = c(0, 1, 4, 16, 64, 256), seed = 1) {
  set.seed(seed)
  n <- nrow(X); p <- ncol(X); m <- n - p - 1
  ev <- eigen(crossprod(X), symmetric = TRUE); l <- ev$values
  cas1 <- casella_constants(l, m, "risk")
  cas2 <- casella_constants(l, m, "stability")
  risk_ls <- sum(1 / l)
  ## directions in the eigen basis  top, bottom, and a fixed random direction
  dirs <- list(top = c(1, rep(0, p - 1)), bottom = c(rep(0, p - 1), 1),
               random = { u <- rnorm(p); u / sqrt(sum(u^2)) })
  ests <- c("LS", "HKB", "KibriaGM", "Casella1", "Casella2")
  loss <- array(NA, c(length(ests), length(dirs), length(deltas)),
                dimnames = list(ests, names(dirs), deltas))
  cond <- matrix(NA, length(ests), 1, dimnames = list(ests, "cond"))
  condacc <- setNames(numeric(length(ests)), ests)
  for (d in seq_along(dirs)) for (g in seq_along(deltas)) {
    ## alpha with alpha' D alpha = delta * p  (signal on the scale of p)
    u <- dirs[[d]]; alpha <- u * sqrt(deltas[g] * p / sum(l * u^2))
    Z  <- matrix(rnorm(R * p), R, p)
    ah <- sweep(Z, 2, 1 / sqrt(l), "*") + matrix(alpha, R, p, byrow = TRUE)
    s2 <- rchisq(R, m) / m
    t  <- rowSums(sweep(ah^2, 2, l, "*")) / s2
    fit <- list()
    fit$LS <- ah
    kH  <- p * s2 / rowSums(ah^2)                       # Hoerl, Kennard and Baldwin
    fit$HKB <- ah * (matrix(l, R, p, byrow = TRUE) / (matrix(l, R, p, byrow = TRUE) + kH))
    kG  <- s2 / exp(rowMeans(log(ah^2)))                # Kibria (2003), geometric mean
    fit$KibriaGM <- ah * (matrix(l, R, p, byrow = TRUE) / (matrix(l, R, p, byrow = TRUE) + kG))
    shr <- function(a) ah * (matrix(l, R, p, byrow = TRUE) /
                              (matrix(l, R, p, byrow = TRUE) + outer(1 / t, a)))
    fit$Casella1 <- if (!is.null(cas1)) shr(cas1$a) else NULL
    fit$Casella2 <- if (!is.null(cas2)) shr(cas2$a) else NULL
    ## common random numbers  every estimator uses the same draws, and its
    ## risk is reported relative to the Monte Carlo risk of least squares
    A0 <- matrix(alpha, R, p, byrow = TRUE)
    r_ls <- mean(rowSums((fit$LS - A0)^2))
    for (e in ests) if (!is.null(fit[[e]]))
      loss[e, d, g] <- mean(rowSums((fit[[e]] - A0)^2)) / r_ls
    ## condition numbers of the matrix inverted, averaged over all draws
    cn <- list(LS = rep(l[1] / l[p], R),
               HKB = (l[1] + kH) / (l[p] + kH), KibriaGM = (l[1] + kG) / (l[p] + kG))
    if (!is.null(cas1)) { H <- sweep(outer(1 / t, cas1$a), 2, l, "+"); cn$Casella1 <- apply(H, 1, max) / apply(H, 1, min) }
    if (!is.null(cas2)) { H <- sweep(outer(1 / t, cas2$a), 2, l, "+"); cn$Casella2 <- apply(H, 1, max) / apply(H, 1, min) }
    for (e in names(cn)) condacc[e] <- condacc[e] + mean(cn[[e]] / (l[1] / l[p]))
  }
  ncell <- length(dirs) * length(deltas)
  data.frame(estimator = ests,
             risk_at_0 = loss[, 1, 1],
             max_risk = apply(loss, 1, function(x) if (all(is.na(x))) NA else max(x, na.rm = TRUE)),
             cond_ratio = ifelse(condacc == 0, NA, condacc / ncell),
             row.names = NULL)
}

designs <- list(D1 = rep(2, 5), D2 = c(1, 10, 100, 1000), D3 = c(2, 200))
set.seed(20261130)
tab <- do.call(rbind, lapply(names(designs), function(nm) {
  X <- make_design(60, designs[[nm]])
  l <- eigen(crossprod(X), symmetric = TRUE, only.values = TRUE)$values
  out <- mc_design(X, R = 10000, seed = which(names(designs) == nm))
  cbind(design = nm, kappas = paste(designs[[nm]], collapse = ","),
        condX = round(l[1] / l[length(l)], 1),
        Mstar_sample = round(Mstar(l), 3), Mstar_pop = round(Mstar(spec_pop(designs[[nm]])), 3),
        out)
}))
tab$risk_at_0 <- round(tab$risk_at_0, 3); tab$max_risk <- round(tab$max_risk, 3)
tab$cond_ratio <- round(tab$cond_ratio, 3)
write.csv(tab, "results/table1.csv", row.names = FALSE)
print(tab)

## Monte Carlo standard error of a relative-risk entry  Casella1 versus LS,
## design D1 at beta = 0, from 100 independent repetitions with R = 10000
set.seed(99)
X1 <- make_design(60, designs$D1); ev1 <- eigen(crossprod(X1), symmetric = TRUE)$values
c1 <- casella_constants(ev1, 60 - length(ev1) - 1, "risk"); p1 <- length(ev1)
Lrep <- replicate(100, {
  Z  <- matrix(rnorm(10000 * p1), 10000, p1); ah <- sweep(Z, 2, 1 / sqrt(ev1), "*")
  s2 <- rchisq(10000, 60 - p1 - 1) / (60 - p1 - 1); t <- rowSums(sweep(ah^2, 2, ev1, "*")) / s2
  fc <- ah * (matrix(ev1, 10000, p1, byrow = TRUE) / (matrix(ev1, 10000, p1, byrow = TRUE) + outer(1 / t, c1$a)))
  mean(rowSums(fc^2)) / mean(rowSums(ah^2)) })
cat("Monte Carlo SE of a relative-risk entry (R = 10000):", round(sd(Lrep), 4), "\n")

## ---------------------------------------------------------------------
## 5. Timing of the design diagnostic M*(X'X) for growing (n, q)
## ---------------------------------------------------------------------
set.seed(20261130)
timing <- expand.grid(n = c(200, 2000, 20000), q = c(5, 50, 200))
timing$seconds <- apply(timing, 1, function(z) {
  X <- make_design(z["n"], rep(5, z["q"]))
  system.time(Mstar(eigen(crossprod(X), symmetric = TRUE, only.values = TRUE)$values))["elapsed"]
})
write.csv(timing, "results/timing.csv", row.names = FALSE)
print(timing)
