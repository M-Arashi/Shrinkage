## Per-replication spike data for boxplots (nonparanormal, identity bulk).
source("mens_core.R"); set.seed(4045)
p <- 200; n <- 400; gamma <- p/n
thetas <- c(2.0, 1.2, sqrt(gamma), 0.4)
B <- 60
v <- rnorm(p); v <- v/sqrt(sum(v^2))   # delocalized spike direction (fixed)
lam1 <- cos2 <- matrix(NA_real_, B, length(thetas))
for (ti in seq_along(thetas)) {
  Sigma <- diag(p) + thetas[ti]*tcrossprod(v); S12 <- sqrt_mat(Sigma)
  for (b in 1:B) {
    X <- gen_npn_bank(n,p,S12,"mixed")
    e <- eigen(scm(normal_scores(X)), symmetric=TRUE)
    lam1[b,ti] <- e$values[1]
    cos2[b,ti] <- (sum(e$vectors[,1]*v))^2
  }
}
saveRDS(list(thetas=thetas, lam1=lam1, cos2=cos2, gamma=gamma, p=p, n=n),
        "npn_spike_box.rds")
cat("spike box done. col means lam1:", round(colMeans(lam1),3), "\n")
