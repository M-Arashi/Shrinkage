## Which hierarchical rule did the tables actually use?  Compare, on the
## Experiment A design, (C) the coded rule (weight-corrected intensity
## toward the shrunk parent), (U) the uncorrected sibling intensity (7)
## toward the shrunk parent, and (R) intensity (7) toward the raw parent.
source("sim_hlw.R")
hlw_U <- function(tree, SS, df, raw = FALSE) {
  nd <- tree$nodes; K <- nrow(nd); q <- nrow(SS[[1]])
  S_of <- function(j) if (df[j] > 0) SS[[j]] / df[j] else matrix(0, q, q)
  Sig <- vector("list", K); al <- rep(NA, K)
  for (j in order(nd$depth)) {
    S <- S_of(j); m <- df[j]
    if (is.na(nd$parent[j])) { Ft <- diag(sum(diag(S))/q, q); a <- alpha_fixed(S, m, Ft)
      Sig[[j]] <- a*Ft + (1-a)*S; al[j] <- a; next }
    p <- nd$parent[j]; sb <- if (nd$left[p] == j) nd$right[p] else nd$left[p]
    Ft <- if (raw) S_of(p) else Sig[[p]]
    if (m < 2 || df[sb] < 2) { Sig[[j]] <- Sig[[p]]; al[j] <- 1; next }
    a <- alpha_parent(S, m, S_of(sb), df[sb]); Sig[[j]] <- a*Ft + (1-a)*S; al[j] <- a
  }
  list(Sigma = Sig, alpha = al)
}
RT <- c(strong=.8, moderate=.5, flat=.2); RB <- c(strong=.05, moderate=.1, flat=.2)
out <- NULL
for (q in c(6,15)) for (sc in names(RT)) for (rep in 1:15) {
  n <- if (q == 6) 600 else 1000
  tt <- true_tree(4, 4, q, NA, seed = 100 + rep, rho_top = RT[[sc]], rho_bot = RB[[sc]])
  set.seed(7000 + 13*rep + n + q); d <- sim_data(tt, n)
  tree <- list(nodes = tt$nodes, q = q, rows = lapply(split(seq_len(n), factor(d$leaf, levels = seq_len(nrow(tt$nodes)))), as.integer))
  ns <- node_scatter(tree, d$Y); tree <- ns$tree; lv <- which(tt$nodes$isleaf)
  w <- sapply(lv, function(j) length(tree$rows[[j]]))
  L <- function(Sg) sum(w * sapply(lv, function(j) loss_fro(Sg[[j]], tt$Sigma[[j]]))) / sum(w)
  out <- rbind(out, data.frame(q=q, scen=sc, rep=rep,
     C = L(hlw_cov(tree, ns$SS, ns$df, "hier")$Sigma),
     U = L(hlw_U(tree, ns$SS, ns$df)$Sigma),
     R = L(hlw_U(tree, ns$SS, ns$df, raw = TRUE)$Sigma)))
}
print(aggregate(cbind(C, U, R) ~ q + scen, out, mean), digits = 4, row.names = FALSE)
cat("U < C in", sum(out$U < out$C), "of", nrow(out), "\n")
## confirm that C reproduces the published HLW column
A <- read.csv("results/sim_A_rev.csv"); h <- A[A$method == "HLW", c("q","scen","rep","fro")]
m <- merge(out, h); cat("max |C - published HLW| =", max(abs(m$C - m$fro)), "\n")
