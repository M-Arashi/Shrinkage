## =====================================================================
##  real_hlw.R -- real-data analysis.
##
##  MASS::gilgais  n = 365 soil samples along a line transect; q = 9
##    responses (pH, electrical conductivity and chloride, each at depths
##    0, 30 and 80 cm).  The single covariate is position along the
##    transect, so the tree segments the transect and the leaves are small
##    relative to q -- the regime the shrinkage is for.
##  MASS::Cars93   n = 93; q = 5 correlated performance responses with 6
##    physical covariates.
##
##  Trees are grown on split A, covariances estimated on split B, and
##  predictive log-likelihood evaluated on split C.
##  Output: results/real_main.csv
## =====================================================================
suppressPackageStartupMessages(library(MASS))
source("mvtree.R"); source("hlw.R"); source("sim_hlw.R")
dir.create("results", showWarnings = FALSE)

get_data <- function(nm) {
  if (nm == "gilgais") {
    d <- MASS::gilgais
    list(Y = scale(as.matrix(d)), X = matrix(seq_len(nrow(d)) / nrow(d), ncol = 1))
  } else {
    d <- na.omit(MASS::Cars93[, c("MPG.city","MPG.highway","Horsepower","RPM",
      "Fuel.tank.capacity","EngineSize","Weight","Length","Width","Wheelbase",
      "Turn.circle","Price")])
    list(Y = scale(as.matrix(d[, 1:5])), X = as.matrix(d[, 6:12]))
  }
}

one <- function(dat, depth, minb, seed) {
  set.seed(seed); n <- nrow(dat$Y); ix <- sample(n)
  nA <- floor(.4*n); nB <- floor(.4*n)
  iA <- ix[1:nA]; iB <- ix[nA+(1:nB)]; iC <- ix[-(1:(nA+nB))]
  tr <- mvtree(dat$X[iA,,drop=FALSE], dat$Y[iA,,drop=FALSE], depth, minb)
  lfB <- mvtree_assign(tr, dat$X[iB,,drop=FALSE])
  lfC <- mvtree_assign(tr, dat$X[iC,,drop=FALSE])
  tr$rows <- lapply(seq_len(nrow(tr$nodes)), function(j) which(lfB == j))
  ns <- node_scatter(tr, dat$Y[iB,,drop=FALSE]); tr <- ns$tree
  lv <- mvtree_leaves(tr)
  if (min(sapply(lv, function(j) length(tr$rows[[j]]))) < 2) return(NULL)
  MU <- leaf_posterior(tr, dat$Y[iB,,drop=FALSE], kappa = 1)
  fits <- fit_all(tr, ns$SS, ns$df, NULL, lv, dat$Y[iB,,drop=FALSE])
  ok <- lfC %in% lv & !is.na(MU[lfC,1])
  data.frame(method = METHODS, nleaf = length(lv), q = ncol(dat$Y),
    min_nl = min(sapply(lv, function(j) length(tr$rows[[j]]))),
    loglik = sapply(METHODS, function(m)
      pred_loglik(dat$Y[iC,,drop=FALSE][ok,,drop=FALSE], lfC[ok], MU, fits[[m]])/sum(ok)),
    alpha_leaf = attr(fits,"alpha_leaf"), alpha_hier = attr(fits,"alpha_hier"))
}

acc <- list()
for (nm in c("gilgais","Cars93")) {
  dat <- get_data(nm)
  for (rep in 1:60) {
    o <- one(dat, if (nm=="gilgais") 4L else 3L, if (nm=="gilgais") 8L else 6L, 900+rep)
    if (is.null(o)) next
    o$data <- nm; o$rep <- rep; acc[[length(acc)+1]] <- o
  }
  cat("done", nm, "\n")
}
write.csv(do.call(rbind, acc), "results/real_main.csv", row.names = FALSE)
