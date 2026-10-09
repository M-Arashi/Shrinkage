source("hlw.R")
set.seed(2); q <- 6
A <- matrix(rnorm(q*q),q,q); Sig <- crossprod(A)/q + diag(q)*0.6
rmv <- function(m,S) matrix(rnorm(m*q),m,q) %*% chol(S)
cat("--- unbiasedness of trace estimators (q =",q,") ---\n")
cat(sprintf("  truth: tr(Sig^2)=%.4f   (tr Sig)^2=%.4f\n", sum(Sig*Sig), sum(diag(Sig))^2))
for (m in c(3, 8, 30, 200)) {
  u <- replicate(30000, { S <- crossprod(rmv(m,Sig))/m; unlist(unbiased_traces(S,m)) })
  cat(sprintf("  m=%3d  E[hat tr(Sig^2)]=%9.4f   E[hat (tr Sig)^2]=%9.4f\n",
              m, mean(u[1,]), mean(u[2,])))
}
cat("\n--- q > m (singular S) still unbiased ---\n")
q2 <- 20; A2 <- matrix(rnorm(q2*q2),q2,q2); S2 <- crossprod(A2)/q2 + diag(q2)*0.5
rmv2 <- function(m,S) matrix(rnorm(m*q2),m,q2) %*% chol(S)
for (m in c(5, 10)) {
  u <- replicate(20000, { S <- crossprod(rmv2(m,S2))/m; unlist(unbiased_traces(S,m)) })
  cat(sprintf("  m=%2d q=%d  hat tr(Sig^2)=%9.3f (truth %9.3f)   hat (tr Sig)^2=%10.3f (truth %10.3f)\n",
      m,q2,mean(u[1,]),sum(S2*S2),mean(u[2,]),sum(diag(S2))^2))
}
cat("\n--- plug-in alpha vs oracle, fixed spherical target ---\n")
for (m in c(5,15,60)) {
  Ft <- diag(mean(diag(Sig)),q)
  b2 <- (sum(diag(Sig))^2+sum(Sig*Sig))/m; orac <- b2/(b2+sum((Sig-Ft)^2))
  ah <- mean(replicate(8000,{S<-crossprod(rmv(m,Sig))/m; alpha_fixed(S,m,Ft)}))
  cat(sprintf("  m=%3d  oracle=%.4f  mean plug-in=%.4f\n", m, orac, ah))
}
cat("\n--- shrinkage restores positive definiteness when q > m ---\n")
m <- 5; S <- crossprod(rmv2(m,S2))/m
Ft <- diag(mean(diag(S)),q2); a <- alpha_fixed(S,m,Ft)
cat(sprintf("  rank(S)=%d of q=%d ; lambda_min(S)=%.3e\n", qr(S)$rank, q2, min(eigen(S,only.values=TRUE)$values)))
cat(sprintf("  alpha=%.4f ; lambda_min(shrunk)=%.4f ; cond=%.1f\n",
    a, min(eigen(a*Ft+(1-a)*S,only.values=TRUE)$values),
    kappa(a*Ft+(1-a)*S)))
