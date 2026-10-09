## REVISION: Experiment S (singular leaves): table for the manuscript.
d <- read.csv("results/sim_S.csv")
M <- c("pooled", "IW", "LW-leaf", "LOOCV-hier", "MT", "HLW")
d$method[d$method == "IW-oracle"] <- "IW_F"; d$method[d$method == "IW-oracle-S"] <- "IW_S"
sc <- c("strong", "moderate", "flat")
row <- function(q, s, loss) {
  x <- d[d$q == q & d$scen == s, ]
  iw <- if (loss == "fro") "IW_F" else "IW_S"
  v <- sapply(c("pooled", iw, "LW-leaf", "LOOCV-hier", "MT", "HLW"),
              function(m) mean(x[x$method == m, loss]))
  b <- which.min(v)
  f <- sprintf(if (loss == "fro") "%.3f" else "%.3f", v)
  f[b] <- paste0("\\textbf{", f[b], "}")
  mn <- median(x$min_nl[x$method == "HLW"])
  paste(q, "&", s, "&", mn, "&", paste(f, collapse = " & "), "\\\\")
}
L <- c("\\begin{table}[t]", "\\centering\\small\\color{blue}",
 "\\caption{Experiment S: singular leaves, $n = 200$ on the eight-leaf partition of Experiment~A, so that the median leaf holds $25$ to $27$ observations and $q > m_\\ell$ on $68$ per cent of leaves at $q = 30$ and on every leaf at $q = 60$. Leaf-size-weighted Frobenius loss (upper block) and Stein loss (lower block), mean over fifteen replicates. Min.~leaf is the median over replicates of the smallest leaf size. The IW column is IW-oracle in the upper block and IW-oracle-S in the lower. Bold marks the smallest entry in each row.}",
 "\\label{tab:sing}",
 "\\begin{tabular}{llrrrrrrr}", "\\toprule",
 "$q$ & hierarchy & min.\\ leaf & pooled & IW (oracle) & LW-leaf & LOOCV-hier & MT & HLW\\\\", "\\midrule",
 "\\multicolumn{9}{l}{\\emph{Frobenius loss}}\\\\")
for (q in c(30, 60)) for (s in sc) L <- c(L, row(q, s, "fro"))
L <- c(L, "\\midrule", "\\multicolumn{9}{l}{\\emph{Stein loss}}\\\\")
for (q in c(30, 60)) for (s in sc) L <- c(L, row(q, s, "stein"))
L <- c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(L, "../paper/tab_sing.tex")
## leaf-level singularity share: leaves are Binomial-sized; report from the data generator
