## =====================================================================
##  sim_hlw.R -- simulation study.
##
##  Two experiments, because the two questions need different designs.
##
##  Experiment A (oracle partition).  The tree is the TRUE partition, so
##  every leaf has a well-defined true covariance and Frobenius and Stein
##  losses are computable.  This isolates the covariance-estimation
##  question from tree fitting.
##
##  Experiment B (fitted partition).  The tree is grown on split A and the
##  covariances estimated on split B, with evaluation on an independent
##  split C by predictive log-likelihood, which needs no known truth.
##  This is the realistic end-to-end comparison.
##
##  The covariance field is generated DOWN the true tree: each node's
##  covariance perturbs its parent's by an amount controlled by rho.
##  rho = 0 makes every leaf identical (pooling is correct); large rho
##  makes leaves nearly unrelated (leaf-by-leaf shrinkage is correct).
##  A fourth scenario assigns the leaf covariances at RANDOM, breaking the
##  hierarchy the method assumes, and is included to show what the method
##  costs when its assumption fails.
##
##  Output: results/sim_A.csv, results/sim_B.csv
##  Run:    Rscript sim_hlw.R A   |   Rscript sim_hlw.R B
##          (SIM_BUDGET caps run time in seconds)
## =====================================================================

source("mvtree.R"); source("hlw.R")
dir.create("results", showWarnings = FALSE)

## ---------------------------------------------------------------------
##  A balanced binary partition of [0,1]^p as an explicit tree, together
##  with a covariance attached to every node.
## ---------------------------------------------------------------------
## rho_top / rho_bot control how covariance heterogeneity is ORGANISED:
## the perturbation applied at depth d interpolates geometrically between
## rho_top just below the root and rho_bot at the leaves.  rho_top >> rho_bot
## makes siblings similar and distant leaves different, which is the regime
## the hierarchical target is built for; rho_top = rho_bot makes the
## heterogeneity unstructured.
## REVISION (comment 2): `cut` fixes the left-child fraction at every split
## (cut = 0.5 balanced sizes; cut = 0.15 siblings in ratio about 1:5.7), and
## topology = "caterpillar" splits only the right child, so leaves sit at
## different depths and some leaves have an internal sibling subtree.
true_tree <- function(p, depth, q, rho, scramble = FALSE, seed = 1,
                      rho_top = NULL, rho_bot = NULL, cut = NULL,
                      topology = c("balanced", "caterpillar")) {
  topology <- match.arg(topology)
  set.seed(seed)
  nd <- data.frame(id = 1L, parent = NA_integer_, left = NA_integer_,
                   right = NA_integer_, var = NA_integer_, cut = NA_real_,
                   depth = 1L, isleaf = TRUE)
  j <- 1L
  while (j <= nrow(nd)) {
    if (nd$depth[j] >= depth) { j <- j + 1L; next }
    if (topology == "caterpillar" && j > 1L &&
        nd$left[nd$parent[j]] == j) { j <- j + 1L; next }
    kL <- nrow(nd) + 1L; kR <- nrow(nd) + 2L
    nd$isleaf[j] <- FALSE
    nd$var[j] <- ((nd$depth[j] - 1L) %% p) + 1L
    nd$cut[j] <- 0.5
    ## nested cuts: halve the interval at each level of the same variable
    nd$cut[j] <- if (is.null(cut)) 0.5 + (j %% 3 - 1) * 0.15 else cut
    nd$left[j] <- kL; nd$right[j] <- kR
    nd <- rbind(nd, data.frame(id = c(kL, kR), parent = c(j, j),
                               left = NA_integer_, right = NA_integer_,
                               var = NA_integer_, cut = NA_real_,
                               depth = nd$depth[j] + 1L, isleaf = TRUE))
    j <- j + 1L
  }
  K <- nrow(nd)
  A0 <- matrix(rnorm(q * q), q, q)
  Sig <- vector("list", K)
  Sig[[1]] <- crossprod(A0) / q + diag(q) * 0.5
  if (is.null(rho_top)) { rho_top <- rho; rho_bot <- rho }
  for (j in order(nd$depth)) {
    if (is.na(nd$parent[j])) next
    dd <- nd$depth[j] - 1L
    r  <- rho_top * (rho_bot / rho_top)^((dd - 1) / max(depth - 2, 1))
    P <- Sig[[nd$parent[j]]]
    E <- matrix(rnorm(q * q), q, q); E <- crossprod(E) / q
    Sig[[j]] <- (1 - r) * P + r * E + diag(q) * 1e-6
  }
  if (scramble) {                       # break the hierarchy deliberately
    lv <- which(nd$isleaf)
    Sig[lv] <- Sig[sample(lv)]
  }
  MU <- matrix(rnorm(K * q, 0, 2), K, q)
  list(nodes = nd, Sigma = Sig, MU = MU, q = q, p = p)
}

sim_data <- function(tt, n) {
  X <- matrix(runif(n * tt$p), n, tt$p)
  lf <- mvtree_assign(list(nodes = tt$nodes), X)
  Y <- matrix(0, n, tt$q)
  for (j in unique(lf)) {
    i <- which(lf == j)
    Y[i, ] <- matrix(rnorm(length(i) * tt$q), length(i), tt$q) %*%
              chol(tt$Sigma[[j]]) +
              matrix(tt$MU[j, ], length(i), tt$q, byrow = TRUE)
  }
  list(X = X, Y = Y, leaf = lf)
}

## inverse-Wishart posterior mean, target = pooled scatter, prior d.f. nu0
iw_cov <- function(tree, SS, df, nu0) {
  K <- nrow(tree$nodes); q <- nrow(SS[[1]])
  Spool <- SS[[1]] / max(df[1], 1)
  lapply(seq_len(K), function(j)
    (nu0 * Spool + SS[[j]]) / (nu0 + df[j]))
}

METHODS <- c("sample", "pooled", "IW-default", "IW-oracle", "LW-leaf", "HLW",
             ## REVISION additions (comments 1 and 3, and a fairer oracle):
             "IW-oracle-S", "LOOCV-leaf", "LOOCV-hier", "MT", "HLW-agg",
             "HLW-w", "HLW-raw")

fit_all <- function(tree, SS, df, Sig_true = NULL, leaves = NULL, Y = NULL) {
  out <- list()
  out[["sample"]] <- hlw_cov(tree, SS, df, "sample")$Sigma
  out[["pooled"]] <- hlw_cov(tree, SS, df, "pooled")$Sigma
  out[["IW-default"]] <- iw_cov(tree, SS, df, nu0 = nrow(SS[[1]]) + 2)
  if (!is.null(Sig_true)) {
    grid <- exp(seq(log(1), log(2000), length.out = 25))
    rk <- sapply(grid, function(v) {
      L <- iw_cov(tree, SS, df, v)
      sum(sapply(leaves, function(j) loss_fro(L[[j]], Sig_true[[j]])))
    })
    out[["IW-oracle"]] <- iw_cov(tree, SS, df, grid[which.min(rk)])
    ## REVISION: the oracle above is tuned on Frobenius loss; under Stein
    ## loss the fair comparator is tuned on Stein loss.
    rkS <- sapply(grid, function(v) {
      L <- iw_cov(tree, SS, df, v)
      sum(sapply(leaves, function(j) tryCatch(loss_stein(L[[j]], Sig_true[[j]]),
                                             error = function(e) Inf)))
    })
    out[["IW-oracle-S"]] <- iw_cov(tree, SS, df, grid[which.min(rkS)])
  } else {
    out[["IW-oracle"]] <- out[["IW-default"]]
    out[["IW-oracle-S"]] <- out[["IW-default"]]
  }
  s <- hlw_cov(tree, SS, df, "spherical"); out[["LW-leaf"]] <- s$Sigma
  h <- hlw_cov(tree, SS, df, "hier");      out[["HLW"]] <- h$Sigma
  out[["LOOCV-leaf"]] <- loocv_cov(tree, SS, df, Y, "leaf")$Sigma
  out[["LOOCV-hier"]] <- loocv_cov(tree, SS, df, Y, "hier")$Sigma
  out[["MT"]]         <- mt_cov(tree, SS, df)$Sigma
  out[["HLW-agg"]]    <- hlw_cov_beta(tree, SS, df, beta2_agg_all(tree, SS, df))$Sigma
  out[["HLW-w"]]      <- hlw_cov(tree, SS, df, "hier_w")$Sigma
  out[["HLW-raw"]]    <- hlw_cov(tree, SS, df, "hier_raw")$Sigma
  attr(out, "alpha_leaf") <- mean(s$alpha[leaves], na.rm = TRUE)
  attr(out, "alpha_hier") <- mean(h$alpha[leaves], na.rm = TRUE)
  out
}

## ---------------------------------------------------------------------
##  Experiment A
## ---------------------------------------------------------------------
expA <- function() {
  budget <- as.numeric(Sys.getenv("SIM_BUDGET", "1e9")); t0 <- Sys.time()
  path <- Sys.getenv("SIM_A_PATH", "results/sim_A.csv")
  acc <- if (file.exists(path)) list(read.csv(path)) else list()
  seen <- if (length(acc)) unique(with(acc[[1]], paste(q, n, scen, rep))) else character(0)
  ## REVISION: SIM_A_QN="q1:n1,q2:n2" overrides the (q, n) pairs, e.g.
  ## SIM_A_QN="30:200,60:200" gives the singular-leaf regime (Experiment S).
  qn <- Sys.getenv("SIM_A_QN", "6:600,15:1000")
  qn <- do.call(rbind, lapply(strsplit(strsplit(qn, ",")[[1]], ":"), as.numeric))
  grid <- expand.grid(k = seq_len(nrow(qn)),
                      scen = c("strong", "moderate", "flat"),
                      rep = 1:as.integer(Sys.getenv("SIM_A_REPS", "15")),
                      stringsAsFactors = FALSE)
  grid$q <- qn[grid$k, 1]; grid$n <- qn[grid$k, 2]; grid$k <- NULL
  RT <- c(strong = 0.80, moderate = 0.50, flat = 0.20)
  RB <- c(strong = 0.05, moderate = 0.10, flat = 0.20)
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    k <- paste(g$q, g$n, g$scen, g$rep)
    if (k %in% seen) next
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) {
      cat("budget reached\n"); break }
    tt <- true_tree(p = 4, depth = 4, q = g$q, rho = NA, seed = 100 + g$rep,
                    rho_top = RT[[g$scen]], rho_bot = RB[[g$scen]])
    set.seed(7000 + 13 * g$rep + g$n + g$q)
    d <- sim_data(tt, g$n)
    tree <- list(nodes = tt$nodes, rows = split(seq_len(g$n), factor(d$leaf,
                   levels = seq_len(nrow(tt$nodes)))), q = g$q)
    tree$rows <- lapply(tree$rows, as.integer)
    ns <- node_scatter(tree, d$Y); tree <- ns$tree
    lv <- which(tt$nodes$isleaf)
    fits <- fit_all(tree, ns$SS, ns$df, tt$Sigma, lv, d$Y)
    w <- sapply(lv, function(j) length(tree$rows[[j]]))
    rows <- do.call(rbind, lapply(METHODS, function(mm) {
      L <- fits[[mm]]
      fr <- sapply(lv, function(j) loss_fro(L[[j]], tt$Sigma[[j]]))
      st <- sapply(lv, function(j) tryCatch(loss_stein(L[[j]], tt$Sigma[[j]]),
                                            error = function(e) NA_real_))
      data.frame(q = g$q, n = g$n, scen = g$scen, rep = g$rep,
                 method = mm, fro = sum(w * fr) / sum(w),
                 stein = sum(w * st) / sum(w),
                 min_nl = min(w), alpha_leaf = attr(fits, "alpha_leaf"),
                 alpha_hier = attr(fits, "alpha_hier"))
    }))
    acc[[length(acc) + 1]] <- rows
    write.csv(do.call(rbind, acc), path, row.names = FALSE)
    cat("A", k, "\n"); flush.console()
  }
}

## ---------------------------------------------------------------------
##  Experiment B
## ---------------------------------------------------------------------
expB <- function() {
  budget <- as.numeric(Sys.getenv("SIM_BUDGET", "1e9")); t0 <- Sys.time()
  path <- Sys.getenv("SIM_B_PATH", "results/sim_B.csv")
  acc <- if (file.exists(path)) list(read.csv(path)) else list()
  seen <- if (length(acc)) unique(with(acc[[1]], paste(q, n, scen, rep))) else character(0)
  grid <- expand.grid(q = c(6, 15),
                      scen = c("strong", "moderate", "flat"),
                      rep = 1:15, stringsAsFactors = FALSE)
  grid$n <- ifelse(grid$q == 6, 600, 1000)
  RT <- c(strong = 0.80, moderate = 0.50, flat = 0.20)
  RB <- c(strong = 0.05, moderate = 0.10, flat = 0.20)
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    k <- paste(g$q, g$n, g$scen, g$rep)
    if (k %in% seen) next
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) {
      cat("budget reached\n"); break }
    tt <- true_tree(p = 4, depth = 4, q = g$q, rho = NA, seed = 200 + g$rep,
                    rho_top = RT[[g$scen]], rho_bot = RB[[g$scen]])
    set.seed(8000 + 13 * g$rep + g$n + g$q)
    dA <- sim_data(tt, g$n); dB <- sim_data(tt, g$n); dC <- sim_data(tt, 3000)
    tree <- mvtree(dA$X, dA$Y, maxdepth = 4L, minbucket = max(5L, g$q %/% 2L))
    lfB <- mvtree_assign(tree, dB$X); lfC <- mvtree_assign(tree, dC$X)
    tree$rows <- lapply(seq_len(nrow(tree$nodes)),
                        function(j) which(lfB == j))
    ns <- node_scatter(tree, dB$Y); tree <- ns$tree
    lv <- mvtree_leaves(tree)
    MU <- leaf_posterior(tree, dB$Y, kappa = 1)
    fits <- fit_all(tree, ns$SS, ns$df, NULL, lv, dB$Y)
    ok <- lfC %in% lv & !is.na(MU[lfC, 1])
    rows <- do.call(rbind, lapply(METHODS, function(mm)
      data.frame(q = g$q, n = g$n, scen = g$scen, rep = g$rep,
                 method = mm, nleaf = length(lv),
                 min_nl = min(sapply(lv, function(j) length(tree$rows[[j]]))),
                 loglik = pred_loglik(dC$Y[ok, , drop = FALSE], lfC[ok],
                                      MU, fits[[mm]]) / sum(ok),
                 alpha_leaf = attr(fits, "alpha_leaf"),
                 alpha_hier = attr(fits, "alpha_hier"))))
    acc[[length(acc) + 1]] <- rows
    write.csv(do.call(rbind, acc), path, row.names = FALSE)
    cat("B", k, "\n"); flush.console()
  }
}

## ---------------------------------------------------------------------
##  Experiment D (REVISION, comment 2): unbalanced trees and asymmetric
##  sibling sizes.  True partition known, so the oracle intensity of the
##  parent-target theorem can be computed from the truth and compared
##  with its plug-in estimate leaf by leaf.  Two outputs:
##    results/sim_D.csv        size-weighted losses per replicate
##    results/sim_D_leaf.csv   one row per leaf: sibling ratio, oracle and
##                             plug-in intensities, per-leaf losses
## ---------------------------------------------------------------------
expD <- function() {
  budget <- as.numeric(Sys.getenv("SIM_BUDGET", "1e9")); t0 <- Sys.time()
  p1 <- "results/sim_D.csv"; p2 <- "results/sim_D_leaf.csv"
  acc <- if (file.exists(p1)) list(read.csv(p1)) else list()
  accL <- if (file.exists(p2)) list(read.csv(p2)) else list()
  seen <- if (length(acc)) unique(with(acc[[1]], paste(q, topo, scen, rep))) else character(0)
  TOPO <- list("bal-0.50" = list(cut = 0.50, top = "balanced"),
               "bal-0.25" = list(cut = 0.25, top = "balanced"),
               "bal-0.15" = list(cut = 0.15, top = "balanced"),
               "cat-0.50" = list(cut = 0.50, top = "caterpillar"))
  grid <- expand.grid(q = c(6, 15), topo = names(TOPO), scen = c("strong", "flat"),
                      rep = 1:15, stringsAsFactors = FALSE)
  RT <- c(strong = 0.80, flat = 0.20); RB <- c(strong = 0.05, flat = 0.20)
  n <- 2000
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]; k <- paste(g$q, g$topo, g$scen, g$rep)
    if (k %in% seen) next
    if (as.numeric(difftime(Sys.time(), t0, units = "secs")) > budget) {
      cat("budget reached\n"); break }
    tp <- TOPO[[g$topo]]
    tt <- true_tree(p = 4, depth = 4, q = g$q, rho = NA, seed = 500 + g$rep,
                    rho_top = RT[[g$scen]], rho_bot = RB[[g$scen]],
                    cut = tp$cut, topology = tp$top)
    set.seed(9000 + 13 * g$rep + g$q + match(g$topo, names(TOPO)))
    d <- sim_data(tt, n)
    tree <- list(nodes = tt$nodes, q = g$q,
                 rows = lapply(split(seq_len(n), factor(d$leaf,
                          levels = seq_len(nrow(tt$nodes)))), as.integer))
    ns <- node_scatter(tree, d$Y); tree <- ns$tree
    lv <- which(tt$nodes$isleaf); nd <- tree$nodes
    fits <- fit_all(tree, ns$SS, ns$df, tt$Sigma, lv, d$Y)
    w <- sapply(lv, function(j) length(tree$rows[[j]]))
    MM <- c("pooled", "IW-oracle", "LW-leaf", "LOOCV-hier", "MT", "HLW", "HLW-agg", "HLW-w")
    acc[[length(acc) + 1]] <- do.call(rbind, lapply(MM, function(mm) {
      fr <- sapply(lv, function(j) loss_fro(fits[[mm]][[j]], tt$Sigma[[j]]))
      data.frame(q = g$q, topo = g$topo, scen = g$scen, rep = g$rep, method = mm,
                 fro = sum(w * fr) / sum(w), min_nl = min(w))
    }))
    ## leaf-level intensity diagnostics
    S_of <- function(j) if (ns$df[j] > 0) ns$SS[[j]] / ns$df[j] else matrix(0, g$q, g$q)
    for (j in lv) {
      pa <- nd$parent[j]; sb <- if (nd$left[pa] == j) nd$right[pa] else nd$left[pa]
      ml <- ns$df[j]; ms <- ns$df[sb]
      if (ml < 2 || ms < 2) next
      ## sibling truth: d.f.-weighted average over its descendant leaves
      sl <- lv[sapply(lv, function(k) { a <- k; while (!is.na(a) && a != sb) a <- nd$parent[a]; !is.na(a) })]
      Sbar <- Reduce(`+`, lapply(sl, function(k) ns$df[k] * tt$Sigma[[k]])) / ms
      bs   <- sum(sapply(sl, function(k) (ns$df[k] / ms)^2 * beta2_true(tt$Sigma[[k]], ns$df[k])))
      bl   <- beta2_true(tt$Sigma[[j]], ml)
      ast  <- (ml + ms) * bl / (ms * (bl + bs + fro2(tt$Sigma[[j]] - Sbar)))
      ahat <- alpha_parent_raw(S_of(j), ml, S_of(sb), ms)
      lossj <- sapply(c("LW-leaf", "HLW", "pooled", "IW-oracle", "MT"),
                      function(mm) loss_fro(fits[[mm]][[j]], tt$Sigma[[j]]))
      accL[[length(accL) + 1]] <- data.frame(q = g$q, topo = g$topo, scen = g$scen,
        rep = g$rep, leaf = j, m_l = ml, m_s = ms, ratio = ms / ml,
        alpha_star = ast, alpha_hat_raw = ahat,
        fro_LWleaf = lossj[1], fro_HLW = lossj[2], fro_pooled = lossj[3],
        fro_IWor = lossj[4], fro_MT = lossj[5])
    }
    write.csv(do.call(rbind, acc), p1, row.names = FALSE)
    write.csv(do.call(rbind, accL), p2, row.names = FALSE)
    cat("D", k, "\n"); flush.console()
  }
}

if (sys.nframe() == 0L) {
  w <- commandArgs(TRUE)
  if (!length(w) || "A" %in% w) expA()
  if ("B" %in% w) expB()
  if ("D" %in% w) expD()
}
