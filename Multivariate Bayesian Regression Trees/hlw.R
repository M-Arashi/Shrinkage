## =====================================================================
##  hlw.R -- Hierarchical Ledoit-Wolf shrinkage of leaf covariances in
##           multi-output Bayesian regression trees.
##
##  Reference implementation for
##    "Hierarchically Targeted Linear Shrinkage of Leaf Covariances in
##     Multivariate Bayesian Regression Trees"
##    (S. Seifollahi and M. Arashi)
##
##  Model.  y_i in R^q, i = 1..n.  A tree partitions the covariate space
##  into leaves; within leaf l,
##        y_i = mu_l + e_i,     e_i ~ N_q(0, Sigma_l).
##  The conjugate leaf prior is mu_l | Sigma_l ~ N_q(m0, Sigma_l / kappa),
##  so the leaf posterior needs Sigma_l.  With n_l < q the within-leaf
##  sample covariance is singular and the posterior is undefined; linear
##  shrinkage repairs this.
##
##  Notation follows the paper:
##    m_l   = n_l - 1, the within-leaf degrees of freedom
##    S_l   = within-leaf sample covariance (m_l d.f.)
##    beta2 = E||S_l - Sigma_l||_F^2, the estimation variance
##    Delta2 = ||Sigma_l - F||_F^2, the target bias
##    alpha = shrinkage intensity toward the target F
##
##  Requires: base R only.
## =====================================================================

fro2 <- function(M) sum(M * M)

## ---------------------------------------------------------------------
##  Unbiased estimators of tr(Sigma^2) and (tr Sigma)^2 from a sample
##  covariance S with m degrees of freedom (Gaussian data).
##
##    E[tr(S^2)]  = {(m+1) tr(Sigma^2) + (tr Sigma)^2} / m
##    E[(tr S)^2] = (tr Sigma)^2 + 2 tr(Sigma^2) / m
##
##  Solving the two-by-two system gives the estimators below; they are
##  exactly unbiased for every m >= 2 and every q, including q > m.
## ---------------------------------------------------------------------
unbiased_traces <- function(S, m) {
  t1  <- sum(diag(S))
  t2  <- fro2(S)                       # tr(S^2) for symmetric S
  ## solve  [ (m+1)/m , 1/m ; 2/m , 1 ] %*% (tr(Sig^2), (tr Sig)^2) = (t2, t1^2)
  det <- ((m + 1) / m) * 1 - (1 / m) * (2 / m)
  a2  <- (t2 * 1 - (1 / m) * t1^2) / det          # tr(Sigma^2)
  a1sq <- (((m + 1) / m) * t1^2 - (2 / m) * t2) / det   # (tr Sigma)^2
  list(tr_Sig2 = a2, tr_Sig_sq = a1sq)
}

## E||S - Sigma||_F^2 = {(tr Sigma)^2 + tr(Sigma^2)} / m ; unbiased plug-in
beta2_hat <- function(S, m) {
  u <- unbiased_traces(S, m)
  max((u$tr_Sig_sq + u$tr_Sig2) / m, .Machine$double.eps)
}

## ---------------------------------------------------------------------
##  Oracle intensity, FIXED target F (Proposition 1):
##      alpha* = beta^2 / (beta^2 + ||Sigma - F||_F^2)
##  Estimated by replacing beta^2 with beta2_hat and
##  beta^2 + ||Sigma - F||^2 = E||S - F||^2 with its unbiased ||S - F||^2.
## ---------------------------------------------------------------------
alpha_fixed <- function(S, m, F) {
  d <- fro2(S - F)
  if (d <= 0) return(1)
  min(1, max(0, beta2_hat(S, m) / d))
}

## ---------------------------------------------------------------------
##  Oracle intensity, PARENT target (Theorem 1).  With sibling leaves
##  l and s and pooled parent S_p = (m_l S_l + m_s S_s)/m_p,
##
##      alpha*_l = m_p beta_l^2 / { m_s E||S_l - S_s||_F^2 },
##
##  which lies in (0, 1] automatically and equals 1 exactly when the two
##  siblings share a covariance.  ||S_l - S_s||_F^2 is unbiased for the
##  denominator expectation, so no separate estimate of the bias is needed.
## ---------------------------------------------------------------------
alpha_parent <- function(S_l, m_l, S_s, m_s) {
  m_p <- m_l + m_s
  d   <- fro2(S_l - S_s)
  if (d <= 0) return(1)
  min(1, max(0, m_p * beta2_hat(S_l, m_l) / (m_s * d)))
}

## ---------------------------------------------------------------------
##  General oracle intensity for a target F that is affine in the node
##  sample covariances (Theorem 1).  If F places total weight w on the
##  node's own S, then
##
##      alpha* = (1 - w) beta^2 / E|| S - F ||_F^2 ,
##
##  and ||S - F||_F^2 is itself unbiased for the denominator, so the only
##  quantity needing estimation is beta^2.  Setting w = 0 recovers the
##  fixed-target case and w = m_l/m_p the raw-parent case.
## ---------------------------------------------------------------------
alpha_general <- function(S, m, F, w) {
  d <- fro2(S - F)
  if (d <= 0 || w >= 1) return(1)
  min(1, max(0, (1 - w) * beta2_hat(S, m) / d))
}

## ---------------------------------------------------------------------
##  Node scatter matrices.
##
##  Residuals are taken about the LEAF means, so a node's scatter measures
##  WITHIN-LEAF dispersion and is therefore comparable across the whole
##  hierarchy: a parent's scatter pools its descendant leaves' residuals
##  rather than absorbing the between-leaf mean differences.  This is what
##  makes the parent a legitimate shrinkage target for its children.
##
##  Returns SS (scatter, not divided) and df (degrees of freedom) per node,
##  and fills in the row index sets of internal nodes.
## ---------------------------------------------------------------------
node_scatter <- function(tree, Y) {
  nd <- tree$nodes; K <- nrow(nd); q <- ncol(Y)
  SS <- vector("list", K); df <- integer(K); rows <- tree$rows
  for (j in order(nd$depth, decreasing = TRUE)) {
    if (nd$isleaf[j]) {
      r <- rows[[j]]
      if (length(r) >= 2L) {
        Z <- scale(Y[r, , drop = FALSE], center = TRUE, scale = FALSE)
        SS[[j]] <- crossprod(Z); df[j] <- length(r) - 1L
      } else {
        SS[[j]] <- matrix(0, q, q); df[j] <- 0L
      }
    } else {
      kids <- c(nd$left[j], nd$right[j])
      SS[[j]] <- SS[[kids[1]]] + SS[[kids[2]]]
      df[j]   <- df[kids[1]] + df[kids[2]]
      rows[[j]] <- sort(c(rows[[kids[1]]], rows[[kids[2]]]))
    }
  }
  tree$rows <- rows
  list(tree = tree, SS = SS, df = df)
}

## ---------------------------------------------------------------------
##  Hierarchical Ledoit-Wolf estimates for every node.
##
##  Root: shrink S_root toward the spherical target (tr S / q) I, using the
##  fixed-target intensity of Proposition 1.
##  Every other node: shrink S_j toward its PARENT'S ALREADY-SHRUNK
##  estimate, using the sibling-based intensity of Theorem 1.
##
##  method = "spherical" applies the fixed spherical target at every node
##  (the Ledoit-Wolf estimator applied leaf by leaf, ignoring the tree),
##  and is the comparator used in the paper.
## ---------------------------------------------------------------------
## REVISION (bug fix).  The first version of this file computed the "hier"
## intensity with the weight-corrected numerator (1 - w) beta^2 that the
## paper's Remark on the recursive target reports as the WORSE variant, while
## the paper states that the intensity is the sibling-based formula of the
## parent-target theorem.  "hier" now implements what the paper states; the
## old rule is kept as "hier_w", and "hier_raw" shrinks toward the raw parent
## scatter S_p with the same intensity.  All three are reported in the paper.
hlw_cov <- function(tree, SS, df,
                    method = c("hier", "spherical", "sample", "pooled",
                               "hier_w", "hier_raw")) {
  method <- match.arg(method)
  nd <- tree$nodes; K <- nrow(nd); q <- nrow(SS[[1]])
  Sig <- vector("list", K); alpha <- rep(NA_real_, K)
  wgt <- rep(0, K)          # weight of node j's own scatter in Sigma-hat_j
  S_of <- function(j) if (df[j] > 0) SS[[j]] / df[j] else matrix(0, q, q)

  if (method == "sample")
    return(list(Sigma = lapply(seq_len(K), S_of), alpha = alpha))
  if (method == "pooled")
    return(list(Sigma = rep(list(S_of(1L)), K), alpha = alpha))

  for (j in order(nd$depth)) {                     # root first
    S <- S_of(j); m <- df[j]
    root <- is.na(nd$parent[j])
    if (method == "spherical" || root) {
      if (m < 2) {
        Sig[[j]] <- if (root) diag(q) else Sig[[nd$parent[j]]]
        alpha[j] <- 1; next
      }
      Ft <- diag(sum(diag(S)) / q, q)
      a  <- alpha_fixed(S, m, Ft)
      Sig[[j]] <- a * Ft + (1 - a) * S; alpha[j] <- a; wgt[j] <- 1 - a
    } else if (method == "hier_w") {
      p  <- nd$parent[j]
      Ft <- Sig[[p]]
      if (m < 2) { Sig[[j]] <- Ft; alpha[j] <- 1; next }
      ## weight this node's own scatter carries inside the target, obtained
      ## by the downward recursion  w_j = alpha_p w_p + (1-alpha_p) m_j/m_p
      w <- wgt[p] * alpha[p] + (1 - alpha[p]) * (if (df[p] > 0) df[j]/df[p] else 0)
      a <- alpha_general(S, m, Ft, w)
      Sig[[j]] <- a * Ft + (1 - a) * S; alpha[j] <- a
      wgt[j] <- a * w + (1 - a)
    } else {
      ## "hier" (recursive target) and "hier_raw" (raw parent target), both
      ## with the sibling-based intensity of the parent-target theorem
      p  <- nd$parent[j]
      sb <- if (nd$left[p] == j) nd$right[p] else nd$left[p]
      Ft <- if (method == "hier_raw") S_of(p) else Sig[[p]]
      if (m < 2 || df[sb] < 2) { Sig[[j]] <- Sig[[p]]; alpha[j] <- 1; next }
      a <- alpha_parent(S, m, S_of(sb), df[sb])
      Sig[[j]] <- a * Ft + (1 - a) * S; alpha[j] <- a
    }
  }
  list(Sigma = Sig, alpha = alpha)
}

## ---------------------------------------------------------------------
##  Conjugate multivariate leaf posterior mean.
##      mu_l | Sigma_l ~ N_q(m0, Sigma_l / kappa)
##      posterior mean = (n_l ybar_l + kappa m0) / (n_l + kappa)
##  The covariance cancels from the posterior mean, so Sigma_l matters for
##  the predictive spread, the log-likelihood and any Mahalanobis-type
##  criterion, which is what the paper evaluates.
## ---------------------------------------------------------------------
leaf_posterior <- function(tree, Y, kappa = 1, m0 = NULL) {
  q <- ncol(Y); K <- nrow(tree$nodes)
  if (is.null(m0)) m0 <- colMeans(Y)
  MU <- matrix(NA_real_, K, q)
  for (j in seq_len(K)) {
    r <- tree$rows[[j]]
    if (!length(r)) next
    MU[j, ] <- (length(r) * colMeans(Y[r, , drop = FALSE]) + kappa * m0) /
               (length(r) + kappa)
  }
  MU
}

## ---------------------------------------------------------------------
##  Predictive log-likelihood of new observations under the fitted leaf
##  means and covariances.  This is the criterion the shrinkage is for.
## ---------------------------------------------------------------------
pred_loglik <- function(Ynew, leaf_new, MU, Sigma, ridge = 1e-8) {
  q <- ncol(Ynew); tot <- 0
  for (j in unique(leaf_new)) {
    idx <- which(leaf_new == j)
    S <- Sigma[[j]]; S <- (S + t(S)) / 2 + diag(ridge, q)
    ch <- tryCatch(chol(S), error = function(e) NULL)
    if (is.null(ch)) return(-Inf)
    ld <- 2 * sum(log(diag(ch)))
    R  <- sweep(Ynew[idx, , drop = FALSE], 2, MU[j, ], "-")
    Q  <- backsolve(ch, t(R), transpose = TRUE)
    tot <- tot - 0.5 * (length(idx) * (q * log(2 * pi) + ld) + sum(Q * Q))
  }
  tot
}

## Frobenius and Stein losses against a known truth (simulation only)
loss_fro   <- function(Shat, Strue) fro2(Shat - Strue)
loss_stein <- function(Shat, Strue) {
  M <- solve(Strue, Shat)
  sum(diag(M)) - determinant(M, logarithm = TRUE)$modulus[1] - nrow(Shat)
}

## =====================================================================
##  REVISION ADDITIONS (reviewer comments 1-3)
## =====================================================================

## ---------------------------------------------------------------------
##  Leaf-centred residuals.  Row i of the result is y_i - ybar_{leaf(i)},
##  rescaled by sqrt(n_l/(n_l-1)) so that E[r_i r_i'] = Sigma_{leaf(i)}
##  under (A1).  Used by the leave-one-out cross-validation baseline.
## ---------------------------------------------------------------------
leaf_residuals <- function(tree, Y) {
  nd <- tree$nodes; R <- matrix(0, nrow(Y), ncol(Y)); lf <- integer(nrow(Y))
  for (j in which(nd$isleaf)) {
    r <- tree$rows[[j]]; if (!length(r)) next
    nl <- length(r)
    Z <- scale(Y[r, , drop = FALSE], center = TRUE, scale = FALSE)
    R[r, ] <- if (nl > 1) Z * sqrt(nl / (nl - 1)) else Z
    lf[r] <- j
  }
  list(R = R, leaf = lf)
}

## ---------------------------------------------------------------------
##  Comment 1.  Exactly unbiased estimation-variance at an INTERNAL node.
##  S_j pools independent leaf scatters, so with Sbar_j = E[S_j],
##      beta_j^2 = E||S_j - Sbar_j||^2 = sum_k (m_k/m_j)^2 beta_k^2 ,
##  and summing the leaf-level unbiased estimates of Lemma (traces) gives
##  an unbiased estimator whatever the heterogeneity among the descendant
##  leaves.  beta2_hat(S_j, m_j) is unbiased only when they share Sigma.
## ---------------------------------------------------------------------
beta2_agg_all <- function(tree, SS, df) {
  nd <- tree$nodes; K <- nrow(nd); b <- rep(NA_real_, K)
  for (j in order(nd$depth, decreasing = TRUE)) {
    if (nd$isleaf[j]) {
      b[j] <- if (df[j] >= 2) beta2_hat(SS[[j]] / df[j], df[j]) else NA_real_
    } else {
      kids <- c(nd$left[j], nd$right[j])
      if (df[j] < 2) { b[j] <- NA_real_; next }
      v <- 0
      for (k in kids) if (df[k] >= 2 && !is.na(b[k])) v <- v + (df[k] / df[j])^2 * b[k]
      b[j] <- max(v, .Machine$double.eps)
    }
  }
  b
}

## Hierarchical rule ("hier") with a user-supplied beta^2 per node (agg variant):
## identical to hlw_cov(..., "hier") except that beta_j^2 in the numerator of
## the sibling intensity is supplied (e.g. the exactly unbiased aggregate).
hlw_cov_beta <- function(tree, SS, df, beta2) {
  nd <- tree$nodes; K <- nrow(nd); q <- nrow(SS[[1]])
  Sig <- vector("list", K); alpha <- rep(NA_real_, K)
  S_of <- function(j) if (df[j] > 0) SS[[j]] / df[j] else matrix(0, q, q)
  for (j in order(nd$depth)) {
    S <- S_of(j); m <- df[j]
    if (is.na(nd$parent[j])) {
      Ft <- diag(sum(diag(S)) / q, q); a <- alpha_fixed(S, m, Ft)
      Sig[[j]] <- a * Ft + (1 - a) * S; alpha[j] <- a; next
    }
    p <- nd$parent[j]; sb <- if (nd$left[p] == j) nd$right[p] else nd$left[p]
    Ft <- Sig[[p]]
    if (m < 2 || df[sb] < 2 || is.na(beta2[j])) { Sig[[j]] <- Ft; alpha[j] <- 1; next }
    d <- fro2(S - S_of(sb))
    a <- if (d > 0) min(1, max(0, (m + df[sb]) * beta2[j] / (df[sb] * d))) else 1
    Sig[[j]] <- a * Ft + (1 - a) * S; alpha[j] <- a
  }
  list(Sigma = Sig, alpha = alpha)
}

## ---------------------------------------------------------------------
##  Comment 2.  UNCLIPPED plug-in intensity for the raw parent target, and
##  the oracle value of Theorem (parent) computed from the truth.  Used to
##  study the stability of the intensity estimator under asymmetric
##  sibling sizes.  Corollary (unit range) concerns the oracle; the plug-in
##  can exceed one and is then truncated.
## ---------------------------------------------------------------------
alpha_parent_raw <- function(S_l, m_l, S_s, m_s) {
  d <- fro2(S_l - S_s); if (d <= 0) return(Inf)
  (m_l + m_s) * beta2_hat(S_l, m_l) / (m_s * d)
}
beta2_true <- function(Sig, m) (sum(diag(Sig))^2 + fro2(Sig)) / m

## ---------------------------------------------------------------------
##  Comment 3(a).  Leave-one-out cross-validated intensity (in the spirit
##  of Tong et al., 2018).  For a node with leaf-centred residual rows
##  r_1..r_n (rescaled as in leaf_residuals) and a target F_i that may
##  depend on the left-out row,
##      CV(a) = sum_i || r_i r_i' - (1-a) S_(-i) - a F_i ||_F^2 ,
##  quadratic in a, minimised at
##      a_cv = sum_i <D_i, F_i - S_(-i)> / sum_i ||F_i - S_(-i)||^2 ,
##  D_i = r_i r_i' - S_(-i), truncated to [0,1].
## ---------------------------------------------------------------------
alpha_loocv <- function(Rj, F = NULL) {
  n <- nrow(Rj); q <- ncol(Rj); if (n < 3) return(1)
  W <- crossprod(Rj); num <- 0; den <- 0
  for (i in seq_len(n)) {
    ri <- Rj[i, ]; Xi <- tcrossprod(ri)
    Smi <- (W - Xi) / (n - 1)
    Fi <- if (is.null(F)) diag(sum(diag(Smi)) / q, q) else F
    G <- Fi - Smi
    num <- num + sum((Xi - Smi) * G); den <- den + sum(G * G)
  }
  if (den <= 0) return(1)
  min(1, max(0, num / den))
}

loocv_cov <- function(tree, SS, df, Y, method = c("leaf", "hier")) {
  method <- match.arg(method)
  nd <- tree$nodes; K <- nrow(nd); q <- nrow(SS[[1]])
  lr <- leaf_residuals(tree, Y)
  Sig <- vector("list", K); alpha <- rep(NA_real_, K)
  S_of <- function(j) if (df[j] > 0) SS[[j]] / df[j] else matrix(0, q, q)
  for (j in order(nd$depth)) {
    S <- S_of(j); rows <- tree$rows[[j]]
    root <- is.na(nd$parent[j])
    if (length(rows) < 3 || df[j] < 2) {
      Sig[[j]] <- if (root) diag(q) else Sig[[nd$parent[j]]]; alpha[j] <- 1; next
    }
    Rj <- lr$R[rows, , drop = FALSE]
    if (method == "leaf" || root) {
      a <- alpha_loocv(Rj, NULL); Ft <- diag(sum(diag(S)) / q, q)
    } else {
      Ft <- Sig[[nd$parent[j]]]; a <- alpha_loocv(Rj, Ft)
    }
    Sig[[j]] <- a * Ft + (1 - a) * S; alpha[j] <- a
  }
  list(Sigma = Sig, alpha = alpha)
}

## ---------------------------------------------------------------------
##  Comment 3(b).  Multi-target linear shrinkage with tree targets.
##  With targets F_1..F_K the risk of S - sum_k a_k (S - F_k) is
##      E||S - Sigma||^2 - 2 a'b + a'A a,
##      A_kl = E<S - F_k, S - F_l>,  b_k = E<S - Sigma, S - F_k>.
##  A is estimated by the observed Gram matrix (each entry unbiased for its
##  expectation).  b is estimated by the unbiased trace machinery:
##    raw ancestor a with node j's data carrying weight w = m_j/m_a:
##        b_k = (1 - w) beta_j^2 ;
##    spherical target tr(S) I / q:
##        b_k = beta_j^2 - 2 tr(Sigma^2) / (m_j q).
##  Coefficients are found by minimising a'A a - 2 a'b subject to a >= 0
##  and sum(a) <= 1 (convex combination), by exhaustive active-set search
##  (K <= 4).
## ---------------------------------------------------------------------
qp_simplex <- function(A, b) {
  K <- length(b); best <- list(a = rep(0, K), f = 0)
  for (s in 1:(2^K - 1)) {
    S <- which(bitwAnd(s, 2^(0:(K - 1))) > 0)
    AS <- A[S, S, drop = FALSE] + diag(1e-10 * max(1, max(abs(diag(A)))), length(S))
    sol <- tryCatch(solve(AS, b[S]), error = function(e) NULL)
    cands <- list()
    if (!is.null(sol) && all(sol >= 0) && sum(sol) <= 1) cands[[1]] <- sol
    inv1 <- tryCatch(solve(AS, rep(1, length(S))), error = function(e) NULL)
    if (!is.null(sol) && !is.null(inv1)) {
      lam <- (1 - sum(sol)) / sum(inv1); s2 <- sol + lam * inv1
      if (all(s2 >= 0)) cands[[length(cands) + 1]] <- s2
    }
    for (aS in cands) {
      a <- rep(0, K); a[S] <- aS
      f <- drop(t(a) %*% A %*% a) - 2 * sum(a * b)
      if (f < best$f) best <- list(a = a, f = f)
    }
  }
  best$a
}

mt_cov <- function(tree, SS, df) {
  nd <- tree$nodes; K <- nrow(nd); q <- nrow(SS[[1]])
  S_of <- function(j) if (df[j] > 0) SS[[j]] / df[j] else matrix(0, q, q)
  Sig <- vector("list", K); coef <- vector("list", K)
  for (j in seq_len(K)) {
    S <- S_of(j); m <- df[j]
    anc <- integer(0); a <- nd$parent[j]
    while (!is.na(a)) { anc <- c(anc, a); a <- nd$parent[a] }
    anc <- head(anc, 2); root <- 1L                       # parent, grandparent
    anc <- unique(c(anc, root)); anc <- setdiff(anc, j)
    if (m < 2) { Sig[[j]] <- if (length(anc)) S_of(anc[1]) else diag(q); next }
    u  <- unbiased_traces(S, m); b2 <- max((u$tr_Sig_sq + u$tr_Sig2) / m, 1e-12)
    Fl <- lapply(anc, S_of); w <- df[j] / df[anc]
    Fl[[length(Fl) + 1]] <- diag(sum(diag(S)) / q, q)
    bb <- c((1 - w) * b2, b2 - 2 * max(u$tr_Sig2, 0) / (m * q))
    D  <- lapply(Fl, function(F) S - F); Kt <- length(D)
    A  <- matrix(0, Kt, Kt)
    for (k in 1:Kt) for (l in k:Kt) A[k, l] <- A[l, k] <- sum(D[[k]] * D[[l]])
    aa <- qp_simplex(A, bb)
    E <- S; for (k in 1:Kt) E <- E - aa[k] * D[[k]]
    Sig[[j]] <- E; coef[[j]] <- aa
  }
  list(Sigma = Sig, coef = coef)
}
