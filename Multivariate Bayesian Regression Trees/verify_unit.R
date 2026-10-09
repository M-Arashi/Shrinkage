## Check Corollary (unit range) as printed: is alpha* <= 1 for every pair of siblings?
source("hlw.R"); set.seed(3)
rmv <- function(m, S) matrix(rnorm(m*nrow(S)), m) %*% chol(S)
q <- 6; Sl <- crossprod(matrix(rnorm(q*q),q))/q + diag(q); Ss <- 0.2*Sl
for (cfg in list(c(50,3), c(50,10), c(10,10), c(5,50))) {
  ml <- cfg[1]; ms <- cfg[2]; mp <- ml+ms
  cl <- sum(diag(Sl))^2+sum(Sl*Sl); cs <- sum(diag(Ss))^2+sum(Ss*Ss); D <- sum((Sl-Ss)^2)
  ast <- mp*(cl/ml)/(ms*(cl/ml+cs/ms+D))
  gr <- seq(0, 2, by = 0.02)
  rk <- sapply(gr, function(a) mean(replicate(3000, { Al <- crossprod(rmv(ml,Sl))/ml
     As <- crossprod(rmv(ms,Ss))/ms; Ap <- (ml*Al+ms*As)/mp; sum((a*Ap+(1-a)*Al-Sl)^2) })))
  cat(sprintf("m_l=%2d m_s=%2d  formula alpha*=%.4f   grid argmin=%.2f   condition c_l <= c_s + m_s D ? %s\n",
     ml, ms, ast, gr[which.min(rk)], cl <= cs + ms*D))
}
