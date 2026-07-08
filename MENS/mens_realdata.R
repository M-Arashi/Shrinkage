################################################################################
## mens_realdata.R -- Real-data minimum-variance application (S&P 500).
##
## DATA: daily close prices for S&P 500 constituents, 2013-02-08 to 2018-02-07,
## public dataset "all_stocks_5yr.csv" (Kaggle S&P500, mirrored at
## https://raw.githubusercontent.com/plotly/datasets/master/all_stocks_5yr.csv).
## Real historical market data; no simulation.
##
## EXERCISE: rolling out-of-sample global minimum-variance (GMV) backtest.
## Estimation window of `win` trading days; portfolio held for `hold` days;
## rolled forward. High-dimensional regime: p (assets) comparable to win.
## Compares MENS vs Ledoit-Wolf LINEAR shrinkage (the strongest competitor).
################################################################################
source("mens_realdata_core.R")
set.seed(1)

## ----------------------------------------------------------------- load & clean
raw <- read.csv("sp500_5yr.csv", stringsAsFactors=FALSE)
raw$date <- as.Date(raw$date)
dates <- sort(unique(raw$date)); nd <- length(dates)
## keep tickers with complete history
cnt  <- table(raw$Name); full <- names(cnt)[cnt==nd]
raw  <- raw[raw$Name %in% full, ]
## wide close-price panel: rows=dates, cols=tickers
P <- reshape(raw[,c("date","Name","close")], idvar="date", timevar="Name",
             direction="wide")
P <- P[order(P$date), ]
pdates <- P$date; P$date <- NULL
colnames(P) <- sub("^close\\.", "", colnames(P))
P <- as.matrix(P)
## log returns
R <- diff(log(P))                     # (nd-1) x p
rdates <- pdates[-1]
cat(sprintf("panel: %d assets, %d daily returns (%s to %s)\n",
            ncol(R), nrow(R), format(min(rdates)), format(max(rdates))))

## --------------------------------------------------------- backtest parameters
p_universe <- 200        # assets (fixed liquid subset by volume)
win  <- 252              # ~1yr estimation window  (high-dim: p/n ~ 0.79)
hold <- 21               # ~1 month holding
## pick the p_universe most-traded names (by median dollar volume) for stability
liq <- raw
liq$dv <- liq$close*liq$volume
med_dv <- tapply(liq$dv, liq$Name, median)
sel <- names(sort(med_dv, decreasing=TRUE))[1:p_universe]
sel <- intersect(sel, colnames(R))
Rsel <- R[, sel]
cat(sprintf("universe: %d assets; window=%d (p/n=%.2f); hold=%d\n",
            ncol(Rsel), win, ncol(Rsel)/win, hold))

## ------------------------------------------------------------------- backtest
methods <- c("LW","MENS")
starts <- seq(win+1, nrow(Rsel)-hold, by=hold)
oos_ret <- lapply(methods, function(m) numeric(0)); names(oos_ret) <- methods
oos_dates <- as.Date(character(0))
turn <- setNames(numeric(length(methods)), methods); nturn <- 0
condno <- setNames(numeric(0), character(0)); condno_list <- list(LW=c(),MENS=c())
mineig_list <- list(LW=c(),MENS=c())
wprev <- list(LW=NULL,MENS=NULL)

for (s in starts){
  tr <- Rsel[(s-win):(s-1), , drop=FALSE]      # estimation window
  te <- Rsel[s:(s+hold-1), , drop=FALSE]        # out-of-sample holding
  ## estimate covariance for each method
  covs <- list(
    LW   = to_cov(lw_lin_cor(tr), tr),
    MENS = to_cov(mens_cor(tr),  tr)
  )
  for (m in methods){
    Sig <- covs[[m]]
    w <- gmv_weights(Sig)
    ## realized daily portfolio returns over holding period
    pr <- as.numeric(te %*% w)
    oos_ret[[m]] <- c(oos_ret[[m]], pr)
    ## conditioning diagnostics of the correlation estimate
    C <- cov2cor_safe(Sig); ev <- eigen(C,symmetric=TRUE,only.values=TRUE)$values
    condno_list[[m]] <- c(condno_list[[m]], max(ev)/max(min(ev),1e-12))
    mineig_list[[m]] <- c(mineig_list[[m]], min(ev))
    ## turnover vs previous rebalance
    if(!is.null(wprev[[m]])) turn[m] <- turn[m] + sum(abs(w - wprev[[m]]))
    wprev[[m]] <- w
  }
  oos_dates <- c(oos_dates, rdates[s:(s+hold-1)])
  nturn <- nturn + 1
}

## ------------------------------------------------------------------- metrics
ann <- 252
summ <- data.frame(Method=methods, AnnVol=NA, AnnRet=NA, Sharpe=NA,
                   MedCond=NA, MedMinEig=NA, AvgTurnover=NA)
for (i in seq_along(methods)){
  m <- methods[i]; r <- oos_ret[[m]]
  summ$AnnVol[i]    <- sd(r)*sqrt(ann)
  summ$AnnRet[i]    <- mean(r)*ann
  summ$Sharpe[i]    <- (mean(r)*ann)/(sd(r)*sqrt(ann))
  summ$MedCond[i]   <- median(condno_list[[m]])
  summ$MedMinEig[i] <- median(mineig_list[[m]])
  summ$AvgTurnover[i] <- turn[m]/max(nturn-1,1)
}
print(summ, digits=4)

saveRDS(list(summ=summ, oos_ret=oos_ret, oos_dates=oos_dates,
             condno=condno_list, mineig=mineig_list,
             win=win, hold=hold, p=ncol(Rsel),
             span=range(rdates)), "realdata_results.rds")
cat("saved realdata_results.rds\n")
