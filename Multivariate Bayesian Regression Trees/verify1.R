## Verify the covariance-shrinkage identities before writing them down.
set.seed(1)
q <- 8
A <- matrix(rnorm(q*q), q, q); Sig <- crossprod(A)/q + diag(q)*0.5
Sig2 <- Sig; Sig2[1,2] <- Sig2[2,1] <- Sig2[1,2]*0.2   # a different sibling covariance
Sig2 <- Sig2 + diag(q)*0.3
rmv <- function(m, S) matrix(rnorm(m*q), m, q) %*% chol(S)     # m draws, mean 0
scov <- function(Z, m) crossprod(Z)/m                          # S with m d.f.
fro <- function(M) sum(M*M)

## (1)  E||S - Sigma||_F^2  =  { (tr Sigma)^2 + tr(Sigma^2) } / m
cat("--- identity 1: E||S-Sigma||^2 ---\n")
for (m in c(10, 30, 100)) {
  e <- mean(replicate(20000, fro(scov(rmv(m,Sig), m) - Sig)))
  cat(sprintf("  m=%3d  MC=%9.4f   formula=%9.4f\n", m, e,
              (sum(diag(Sig))^2 + sum(Sig*Sig))/m))
}

## (2)  fixed target: alpha* = beta^2 / (beta^2 + Delta^2)
cat("--- identity 2: oracle intensity, fixed target ---\n")
m <- 20; Fm <- diag(mean(diag(Sig)), q)
b2 <- (sum(diag(Sig))^2 + sum(Sig*Sig))/m; D2 <- fro(Sig - Fm)
a_form <- b2/(b2 + D2)
gr <- seq(0, 1, by = 0.02)
risk <- sapply(gr, function(a) mean(replicate(6000, {
  S <- scov(rmv(m,Sig), m); fro(a*Fm + (1-a)*S - Sig)})))
cat(sprintf("  formula alpha*=%.4f   grid argmin=%.4f\n", a_form, gr[which.min(risk)]))

## (3)  sibling/parent target:  alpha* = m_p beta_l^2 / ( m_s E||S_l - S_s||^2 )
cat("--- identity 3: nested (parent) target ---\n")
for (cfg in list(c(15,60), c(40,40), c(80,15))) {
  ml <- cfg[1]; ms <- cfg[2]; mp <- ml + ms
  b2l <- (sum(diag(Sig))^2 + sum(Sig*Sig))/ml
  Ed  <- b2l + (sum(diag(Sig2))^2 + sum(Sig2*Sig2))/ms + fro(Sig - Sig2)
  a_form <- mp*b2l/(ms*Ed)
  gr <- seq(0, 1.3, by = 0.02)
  risk <- sapply(gr, function(a) mean(replicate(4000, {
    Sl <- scov(rmv(ml,Sig), ml); Ss <- scov(rmv(ms,Sig2), ms)
    Sp <- (ml*Sl + ms*Ss)/mp
    fro(a*Sp + (1-a)*Sl - Sig)})))
  cat(sprintf("  m_l=%3d m_s=%3d  formula=%.4f  grid argmin=%.4f\n",
              ml, ms, a_form, gr[which.min(risk)]))
}
## identical siblings must give alpha* = 1 exactly
ml <- 25; ms <- 40; mp <- ml+ms
b2l <- (sum(diag(Sig))^2+sum(Sig*Sig))/ml
Ed  <- b2l + (sum(diag(Sig))^2+sum(Sig*Sig))/ms + 0
cat(sprintf("  identical siblings: alpha* = %.6f  (must be exactly 1)\n", mp*b2l/(ms*Ed)))
