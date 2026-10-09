## =====================================================================
##  mvtree.R -- multivariate (multi-output) regression tree.
##
##  Splits are chosen greedily to minimise the pooled within-node trace of
##  the residual scatter, which is the standard multivariate CART criterion
##  (De'ath, 2002).  Implemented directly rather than through rpart because
##  rpart handles a univariate response only, and because the hierarchical
##  shrinkage of hlw.R needs explicit parent-child bookkeeping.
##
##  A tree is a data frame of nodes with columns
##    id, parent, left, right, var, cut, depth, isleaf
##  plus a list `rows` giving the training rows in each node.
## =====================================================================

mv_sse <- function(Y) {
  if (nrow(Y) <= 1) return(0)
  Z <- scale(Y, center = TRUE, scale = FALSE)
  sum(Z * Z)                                   # trace of the scatter matrix
}

mvtree <- function(X, Y, maxdepth = 4L, minbucket = 10L, ncut = 20L,
                   mtry = ncol(X)) {
  X <- as.matrix(X); Y <- as.matrix(Y)
  nodes <- data.frame(id = 1L, parent = NA_integer_, left = NA_integer_,
                      right = NA_integer_, var = NA_integer_, cut = NA_real_,
                      depth = 1L, isleaf = TRUE)
  rows <- list(seq_len(nrow(X)))
  j <- 1L
  while (j <= nrow(nodes)) {
    r <- rows[[j]]
    if (nodes$depth[j] >= maxdepth || length(r) < 2L * minbucket) { j <- j + 1L; next }
    base <- mv_sse(Y[r, , drop = FALSE])
    best <- list(gain = 0, v = NA, c = NA)
    vs <- if (mtry >= ncol(X)) seq_len(ncol(X)) else sort(sample(ncol(X), mtry))
    for (v in vs) {
      xv <- X[r, v]
      qs <- unique(quantile(xv, probs = seq(0.1, 0.9, length.out = ncut),
                            names = FALSE, type = 1))
      for (cc in qs) {
        iL <- r[xv <= cc]; iR <- r[xv > cc]
        if (length(iL) < minbucket || length(iR) < minbucket) next
        g <- base - mv_sse(Y[iL, , drop = FALSE]) - mv_sse(Y[iR, , drop = FALSE])
        if (g > best$gain) best <- list(gain = g, v = v, c = cc)
      }
    }
    if (best$gain <= 0) { j <- j + 1L; next }
    iL <- r[X[r, best$v] <= best$c]; iR <- r[X[r, best$v] > best$c]
    kL <- nrow(nodes) + 1L; kR <- nrow(nodes) + 2L
    nodes$isleaf[j] <- FALSE; nodes$var[j] <- best$v; nodes$cut[j] <- best$c
    nodes$left[j] <- kL; nodes$right[j] <- kR
    nodes <- rbind(nodes, data.frame(
      id = c(kL, kR), parent = c(j, j), left = NA_integer_, right = NA_integer_,
      var = NA_integer_, cut = NA_real_, depth = nodes$depth[j] + 1L,
      isleaf = TRUE))
    rows[[kL]] <- iL; rows[[kR]] <- iR
    j <- j + 1L
  }
  list(nodes = nodes, rows = rows, q = ncol(Y))
}

## Assign new rows to leaves; returns the node index (row of tree$nodes).
mvtree_assign <- function(tree, Xnew) {
  Xnew <- as.matrix(Xnew); nd <- tree$nodes
  out <- integer(nrow(Xnew))
  for (i in seq_len(nrow(Xnew))) {
    j <- 1L
    while (!nd$isleaf[j])
      j <- if (Xnew[i, nd$var[j]] <= nd$cut[j]) nd$left[j] else nd$right[j]
    out[i] <- j
  }
  out
}

## Path from a node up to the root (used for the hierarchical pass).
mvtree_leaves <- function(tree) which(tree$nodes$isleaf)
