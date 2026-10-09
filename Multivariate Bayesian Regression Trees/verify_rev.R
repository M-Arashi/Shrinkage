## Monte Carlo checks of every new identity before it enters the paper.
source("hlw.R"); set.seed(11)
rmv <- function(m, S) { q <- nrow(S); e <- eigen(S, symmetric = TRUE)
  matrix(rnorm(m*q), m, q) %*% (t(e$vectors) * sqrt(pmax(e$values, 0))) }
scov <- function(Z) crossprod(Z) / nrow(Z)
cat("=== (1) trace identities, singular regimes ===\n")
for (cfg in list(c(q=20,m=2,rk=20), c(q=20,m=5,rk=20), c(q=20,m=5,rk=3), c(q=40,m=3,rk=40))) {
  q <- cfg["q"]; m <- cfg["m"]; rk <- cfg["rk"]
  A <- matrix(rnorm(q*rk), q, rk); Sig <- tcrossprod(A)/rk
  u <- replicate(40000, { S <- scov(rmv(m, Sig)); c(sum(S*S), sum(diag(S))^2, unlist(unbiased_traces(S, m))) })
  t2 <- sum(Sig*Sig); t1 <- sum(diag(Sig))^2
  cat(sprintf(" q=%2d m=%d rank(Sigma)=%2d | E tr S^2 %8.2f vs %8.2f | E(trS)^2 %9.2f vs %9.2f | unb trSig^2 %8.2f (%8.2f) | unb (trSig)^2 %9.2f (%9.2f)\n",
    q, m, rk, mean(u[1,]), ((m+1)*t2+t1)/m, mean(u[2,]), t1+2*t2/m, mean(u[3,]), t2, mean(u[4,]), t1))
}
cat(" determinant of trace system at m=1:", (1+2)*(1-1)/1, " (singular -> m>=2 required)\n")

cat("=== (2) internal node, heterogeneous leaves: node-level vs aggregated beta^2 ===\n")
q <- 8; S1 <- crossprod(matrix(rnorm(q*q),q))/q + diag(q); S2 <- 4*(crossprod(matrix(rnorm(q*q),q))/q + diag(q))
m1 <- 6; m2 <- 30; mj <- m1 + m2; Sbar <- (m1*S1 + m2*S2)/mj
true_b <- (m1/mj)^2*beta2_true(S1,m1) + (m2/mj)^2*beta2_true(S2,m2)
r <- replicate(30000, { A1 <- scov(rmv(m1,S1)); A2 <- scov(rmv(m2,S2)); Sj <- (m1*A1+m2*A2)/mj
  c(sum((Sj-Sbar)^2), beta2_hat(Sj,mj), (m1/mj)^2*beta2_hat(A1,m1)+(m2/mj)^2*beta2_hat(A2,m2)) })
cat(sprintf(" true beta_j^2 = %.4f | MC E||S_j-Sbar||^2 = %.4f | node-level estimator mean = %.4f | aggregated mean = %.4f\n",
  true_b, mean(r[1,]), mean(r[2,]), mean(r[3,])))

cat("=== (3) multi-target b-vector identities ===\n")
q <- 6; Sl <- crossprod(matrix(rnorm(q*q),q))/q + diag(q); Ss <- Sl + 0.6*diag(q)
ml <- 10; ms <- 25; mp <- ml + ms
r <- replicate(40000, { Al <- scov(rmv(ml,Sl)); As <- scov(rmv(ms,Ss)); Ap <- (ml*Al+ms*As)/mp
  Fs <- diag(sum(diag(Al))/q, q)
  c(sum((Al-Sl)*(Al-Ap)), sum((Al-Sl)*(Al-Fs))) })
b2 <- beta2_true(Sl, ml)
cat(sprintf(" parent:    MC %.5f  formula (1-m_l/m_p) beta^2 = %.5f\n", mean(r[1,]), (1-ml/mp)*b2))
cat(sprintf(" spherical: MC %.5f  formula beta^2 - 2tr(Sig^2)/(m q) = %.5f\n", mean(r[2,]), b2 - 2*sum(Sl*Sl)/(ml*q)))

cat("=== (4) asymmetric-sibling limits of the oracle intensity ===\n")
q <- 6; Sl <- crossprod(matrix(rnorm(q*q),q))/q + diag(q); Ss <- Sl + 0.3*crossprod(matrix(rnorm(q*q),q))/q
D <- sum((Sl-Ss)^2); cl <- sum(diag(Sl))^2+sum(Sl*Sl); cs <- sum(diag(Ss))^2+sum(Ss*Ss)
ast <- function(ml, ms) (ml+ms)*(cl/ml) / (ms*(cl/ml + cs/ms + D))
for (ms in c(10, 100, 1e4, 1e6)) cat(sprintf(" m_l=10, m_s=%7g: alpha*=%.5f  limit beta_l^2/(beta_l^2+D)=%.5f\n", ms, ast(10,ms), (cl/10)/((cl/10)+D)))
for (ms in c(10, 1, 0.1, 0.001)) cat(sprintf(" m_l=1000, m_s=%6g: alpha*=%.5f  limit c_l/(c_s + m_s D)=%.5f ; eff. weight alpha*m_s/m_p=%.2e\n",
   ms, ast(1000,ms), cl/(cs+ms*D), ast(1000,ms)*ms/(1000+ms)))

cat("=== (5) multi-target with one target reproduces the single-target intensity ===\n")
Al <- scov(rmv(10,Sl)); F <- diag(sum(diag(Al))/q, q)
u <- unbiased_traces(Al,10); bh <- (u$tr_Sig_sq+u$tr_Sig2)/10
a1 <- qp_simplex(matrix(sum((Al-F)^2)), bh - 2*u$tr_Sig2/(10*q))
cat(sprintf(" MT(1 target)=%.5f   closed form min(1,b/A)=%.5f\n", a1, min(1,(bh - 2*u$tr_Sig2/(10*q))/sum((Al-F)^2))))
