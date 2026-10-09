## make_tables_rev.R -- LaTeX fragments for the revision (all new material in blue)
dir.create("../paper", showWarnings = FALSE)
f4 <- function(x) formatC(x, format = "f", digits = 4)
B  <- function(x) paste0("\\textbf{", x, "}")
wide <- function(d, v, id) { d$method <- gsub("-", "_", d$method)
  w <- reshape(d[, c(id, "method", v)], idvar = id, timevar = "method", direction = "wide")
  names(w) <- sub(paste0(v, "."), "", names(w), fixed = TRUE); w }
ord <- function(d) d[order(d$q, match(d$scen, c("strong", "moderate", "flat"))), ]
rowfmt <- function(v, best = c("min", "max"), sign = FALSE) {
  best <- match.arg(best); k <- if (best == "min") which.min(v) else which.max(v)
  s <- f4(v); if (sign) s <- paste0("$", s, "$"); s[k] <- B(s[k]); s }

## ---- Table: Stein loss with the Stein-tuned oracle (Experiment A) ----
A <- read.csv("results/sim_A_rev.csv")
S <- ord(aggregate(cbind(pooled, IW_oracle, IW_oracle_S, LW_leaf, HLW) ~ q + scen,
                   wide(A, "stein", c("q", "scen", "rep")), mean))
L <- c("\\begin{table}[t]", "\\centering\\small",
"\\caption{Experiment A: leaf-size-weighted Stein loss, mean over fifteen replicates. \\rev{IW-oracle tunes the prior degrees of freedom on Frobenius loss and IW-oracle-S on Stein loss; the latter is the fair unattainable comparator under this loss. Bold marks the smallest entry in each row.}}",
"\\label{tab:stein}", "\\begin{tabular}{llrrrrr}", "\\toprule",
"$q$ & hierarchy & pooled & IW-oracle & \\rev{IW-oracle-S} & LW-leaf & HLW\\\\", "\\midrule")
for (i in seq_len(nrow(S))) { v <- unlist(S[i, 3:7]); s <- rowfmt(v); s[3] <- paste0("\\rev{", s[3], "}")
  L <- c(L, paste0(S$q[i], " & ", S$scen[i], " & ", paste(s, collapse = " & "), "\\\\")) }
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "../paper/tab_stein_rev.tex")

## ---- Table: multi-target and LOOCV baselines (Experiment A) ----
Fw <- wide(A, "fro", c("q", "scen", "rep")); Sw <- wide(A, "stein", c("q", "scen", "rep"))
cols <- c("IW_oracle", "LW_leaf", "LOOCV_leaf", "LOOCV_hier", "MT", "HLW")
Fa <- ord(aggregate(as.formula(paste("cbind(", paste(cols, collapse = ","), ") ~ q + scen")), Fw, mean))
Sa <- ord(aggregate(as.formula(paste("cbind(", paste(sub("IW_oracle", "IW_oracle_S", cols), collapse = ","), ") ~ q + scen")), Sw, mean))
L <- c("\\begin{table}[t]", "\\centering\\small\\color{blue}",
"\\caption{Experiment A, baselines added in revision: leaf-size-weighted Frobenius loss (upper block) and Stein loss (lower block), mean over fifteen replicates. LOOCV-leaf and LOOCV-hier choose the intensity by leave-one-out cross-validation toward the spherical and the recursive parent target respectively; MT is the multi-target rule of Proposition~\\ref{prop:mt}. The IW column is IW-oracle in the upper block and IW-oracle-S in the lower. Bold marks the smallest entry in each row.}",
"\\label{tab:mt}", "\\begin{tabular}{llrrrrrr}", "\\toprule",
"$q$ & hierarchy & IW (oracle) & LW-leaf & LOOCV-leaf & LOOCV-hier & MT & HLW\\\\", "\\midrule",
"\\multicolumn{8}{l}{\\emph{Frobenius loss}}\\\\")
for (i in seq_len(nrow(Fa))) L <- c(L, paste0(Fa$q[i], " & ", Fa$scen[i], " & ", paste(rowfmt(unlist(Fa[i, -(1:2)])), collapse = " & "), "\\\\"))
L <- c(L, "\\midrule", "\\multicolumn{8}{l}{\\emph{Stein loss}}\\\\")
for (i in seq_len(nrow(Sa))) L <- c(L, paste0(Sa$q[i], " & ", Sa$scen[i], " & ", paste(rowfmt(unlist(Sa[i, -(1:2)])), collapse = " & "), "\\\\"))
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "../paper/tab_mt.tex")
cat("Exp A Frobenius wins over 90:  HLW<LOOCV_hier", sum(Fw$HLW < Fw$LOOCV_hier), " HLW<MT", sum(Fw$HLW < Fw$MT),
    " MT<IW_oracle", sum(Fw$MT < Fw$IW_oracle), " LOOCV_hier<IW_oracle", sum(Fw$LOOCV_hier < Fw$IW_oracle),
    " HLW_agg vs HLW max |diff|", signif(max(abs(Fw$HLW_agg - Fw$HLW)), 3), "\n")
cat("Exp A Stein wins: HLW<IW_oracle_S", sum(Sw$HLW < Sw$IW_oracle_S), " MT<IW_oracle_S", sum(Sw$MT < Sw$IW_oracle_S), "\n")
print(aggregate(cbind(HLW < IW_oracle_S, MT < IW_oracle_S, HLW < LOOCV_hier, HLW < MT) ~ q + scen, Sw, sum))

## ---- Table: Experiment B with the new baselines ----
Bd <- read.csv("results/sim_B_rev.csv")
Bw <- wide(Bd, "loglik", c("q", "scen", "rep"))
Ba <- ord(aggregate(cbind(sample, pooled, IW_default, LW_leaf, LOOCV_hier, MT, HLW) ~ q + scen, Bw, mean))
L <- c("\\begin{table}[t]", "\\centering\\small",
"\\caption{Experiment B: out-of-sample predictive log-likelihood per observation with a fitted tree, mean over fifteen replicates. Larger is better; bold marks the largest entry in each row. \\rev{LOOCV-hier and MT were added in revision.}}",
"\\label{tab:simB}", "\\resizebox{\\textwidth}{!}{\\begin{tabular}{llrrrrrrr}", "\\toprule",
"$q$ & hierarchy & sample & pooled & IW-default & LW-leaf & \\rev{LOOCV-hier} & \\rev{MT} & HLW\\\\", "\\midrule")
for (i in seq_len(nrow(Ba))) { s <- rowfmt(unlist(Ba[i, -(1:2)]), "max", sign = TRUE); s[5:6] <- paste0("\\rev{", s[5:6], "}")
  L <- c(L, paste0(Ba$q[i], " & ", Ba$scen[i], " & ", paste(s, collapse = " & "), "\\\\")) }
writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "../paper/tab_simB_rev.tex")
cat("Exp B: HLW>LW", sum(Bw$HLW > Bw$LW_leaf), " MT>LW", sum(Bw$MT > Bw$LW_leaf), " MT>HLW", sum(Bw$MT > Bw$HLW),
    " LOOCVh>HLW", sum(Bw$LOOCV_hier > Bw$HLW), " LOOCVh>LW", sum(Bw$LOOCV_hier > Bw$LW_leaf), "\n")

## ---- Tables: Experiment D ----
D <- read.csv("results/sim_D.csv"); Dw <- wide(D, "fro", c("q", "topo", "scen", "rep"))
mn <- aggregate(min_nl ~ q + topo + scen, D[D$method == "HLW", ], median)
Da <- aggregate(cbind(pooled, IW_oracle, LW_leaf, LOOCV_hier, MT, HLW) ~ q + topo + scen, Dw, mean)
Dn <- aggregate(cbind(win = HLW < LW_leaf) ~ q + topo + scen, Dw, sum)
Da <- merge(merge(Da, Dn), mn)
Da <- Da[order(Da$q, match(Da$scen, c("strong", "flat")), match(Da$topo, c("bal-0.50", "bal-0.25", "bal-0.15", "cat-0.50"))), ]
lab <- c("bal-0.50" = "balanced, 1:1", "bal-0.25" = "balanced, 1:3", "bal-0.15" = "balanced, 1:5.7", "cat-0.50" = "caterpillar")
L <- c("\\begin{table}[t]", "\\centering\\small\\color{blue}",
"\\caption{Experiment D: unbalanced partitions, $n = 2000$, leaf-size-weighted Frobenius loss, mean over fifteen replicates. The ratio is the sibling-size ratio imposed at every split; the caterpillar splits only the right child, so leaves sit at depths two to four. Min.~leaf is the median over replicates of the smallest leaf size. The last column counts the replicates (of fifteen) in which HLW beats LW-leaf. Bold marks the smallest loss in each row.}",
"\\label{tab:topo}", "\\resizebox{\\textwidth}{!}{\\begin{tabular}{llrrrrrrrrr}", "\\toprule",
"$q$ & hierarchy & partition & min.\\ leaf & pooled & IW-oracle & LW-leaf & LOOCV-hier & MT & HLW & HLW$<$LW\\\\", "\\midrule")
for (i in seq_len(nrow(Da))) L <- c(L, paste0(Da$q[i], " & ", Da$scen[i], " & ", lab[Da$topo[i]], " & ", Da$min_nl[i], " & ",
  paste(rowfmt(unlist(Da[i, c("pooled", "IW_oracle", "LW_leaf", "LOOCV_hier", "MT", "HLW")])), collapse = " & "), " & ", Da$win[i], "\\\\"))
writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), "../paper/tab_topo.tex")

Lf <- read.csv("results/sim_D_leaf.csv")
Lf$bin <- cut(log2(Lf$ratio), c(-Inf, -2, -0.5, 0.5, 2, Inf),
              labels = c("$<1/4$", "$[1/4, 0.7)$", "$[0.7, 1.4]$", "$(1.4, 4]$", "$>4$"))
Lf$ah <- pmin(Lf$alpha_hat_raw, 1); Lf$as <- pmin(Lf$alpha_star, 1)
G <- do.call(rbind, lapply(split(Lf, list(Lf$bin, Lf$q), drop = TRUE), function(z) data.frame(
  q = z$q[1], bin = as.character(z$bin[1]), n = nrow(z), as = mean(z$as), gt1 = mean(z$alpha_star > 1),
  ah = mean(z$ah), clip = mean(z$alpha_hat_raw > 1), rmse = sqrt(mean((z$ah - z$as)^2)),
  win = mean(z$fro_HLW < z$fro_LWleaf), win_mt = mean(z$fro_MT < z$fro_HLW))))
G <- G[order(G$q, match(G$bin, levels(Lf$bin))), ]
L <- c("\\begin{table}[t]", "\\centering\\small\\color{blue}",
"\\caption{Experiment D, leaf by leaf: the parent-target intensity against the sibling-to-leaf degrees-of-freedom ratio $m_s/m_\\ell$, pooled over partitions and hierarchy regimes. $\\bar\\alpha^\\star$ and $\\bar{\\hat\\alpha}$ are means of the oracle of Theorem~\\ref{thm:parent} and of its plug-in estimate, both truncated at one; $P(\\alpha^\\star>1)$ and $P(\\hat\\alpha>1)$ are the proportions of leaves on which the untruncated values exceed one; RMSE compares the truncated values. The last two columns give the proportion of leaves on which HLW beats LW-leaf and on which MT beats HLW.}",
"\\label{tab:intensity}", "\\begin{tabular}{rlrrrrrrrr}", "\\toprule",
"$q$ & $m_s/m_\\ell$ & leaves & $\\bar\\alpha^\\star$ & $P(\\alpha^\\star>1)$ & $\\bar{\\hat\\alpha}$ & $P(\\hat\\alpha>1)$ & RMSE & HLW$<$LW & MT$<$HLW\\\\", "\\midrule")
for (i in seq_len(nrow(G))) L <- c(L, sprintf("%d & %s & %d & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f\\\\",
  G$q[i], G$bin[i], G$n[i], G$as[i], G$gt1[i], G$ah[i], G$clip[i], G$rmse[i], G$win[i], G$win_mt[i]))
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "../paper/tab_intensity.tex")
print(G, digits = 3, row.names = FALSE)
print(Da[, c("q","scen","topo","min_nl","IW_oracle","LW_leaf","LOOCV_hier","MT","HLW","win")], digits = 4, row.names = FALSE)

## ---- real data ----
R <- read.csv("results/real_main.csv"); Rw <- wide(R, "loglik", c("data", "rep"))
cmp <- function(a, b, dd = NULL) { z <- if (is.null(dd)) Rw else Rw[Rw$data == dd, ]; sum(z[[a]] > z[[b]]) }
for (pr in list(c("HLW","LW_leaf"), c("HLW","pooled"), c("HLW","IW_default"), c("MT","LW_leaf"), c("MT","HLW"), c("LOOCV_hier","HLW"), c("LOOCV_hier","LW_leaf"), c("MT","IW_default"), c("LOOCV_hier","IW_default")))
  cat(sprintf("%-11s > %-10s %3d/118  gilgais %2d/60  Cars93 %2d/58\n", pr[1], pr[2], cmp(pr[1], pr[2]), cmp(pr[1], pr[2], "gilgais"), cmp(pr[1], pr[2], "Cars93")))

## ---- Table 1 (Experiment A, Frobenius) with the corrected HLW column ----
Fa1 <- ord(aggregate(cbind(sample, pooled, IW_default, IW_oracle, LW_leaf, HLW) ~ q + scen, Fw, mean))
L <- c("\\begin{table}[t]", "\\centering\\small",
"\\caption{Experiment A: leaf-size-weighted Frobenius loss under the true partition, mean over fifteen replicates. IW-oracle tunes its prior degrees of freedom on the true loss and is not attainable in practice. \\rev{The HLW column has been recomputed with the intensity stated in Section~\\ref{sec:estimation}; see Remark~\\ref{rem:gap}. Bold marks the smallest entry in each row.}}",
"\\label{tab:simA}", "\\begin{tabular}{llrrrrrr}", "\\toprule",
"$q$ & hierarchy & sample & pooled & IW-default & IW-oracle & LW-leaf & HLW\\\\", "\\midrule")
for (i in seq_len(nrow(Fa1))) { s <- rowfmt(unlist(Fa1[i, -(1:2)])); s[6] <- paste0("\\rev{", s[6], "}")
  L <- c(L, paste0(Fa1$q[i], " & ", Fa1$scen[i], " & ", paste(s, collapse = " & "), "\\\\")) }
writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), "../paper/tab_simA_rev.tex")
cat("Exp A HLW vs variants: HLW<HLW_w", sum(Fw$HLW < Fw$HLW_w), " HLW<HLW_raw", sum(Fw$HLW < Fw$HLW_raw),
    " HLW<LW", sum(Fw$HLW < Fw$LW_leaf), " HLW<pooled", sum(Fw$HLW < Fw$pooled), "\n")
print(ord(aggregate(cbind(HLW, HLW_w, HLW_raw) ~ q + scen, Fw, mean)), digits = 4, row.names = FALSE)
Bw2 <- wide(read.csv("results/sim_B_rev.csv"), "loglik", c("q","scen","rep")); cat("Exp B HLW>HLW_w", sum(Bw2$HLW > Bw2$HLW_w), "\n")
