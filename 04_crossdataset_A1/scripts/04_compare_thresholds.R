# A1 step 4: (1) glmTreat(|log2FC|>1) vs post-hoc filter (QL FDR<0.05 & |logFC|>1); (2) butyrate vs TSA residual
S <- commandArgs(trailingOnly=TRUE)[1]; O <- file.path(S,"out")
W <- readRDS(file.path(O,"wang_DE.rds")); T <- readRDS(file.path(O,"wang_treat.rds"))
cat("(1) Same contrasts, two ways of imposing a 2-fold criterion (both FDR<0.05)\n")
cat(sprintf("%-11s %-5s %8s %8s %8s %8s\n","contrast","dir","filter","treat","both","filter_only"))
for (k in c("Propionate","Butyrate","TSA")) {
  ql <- W$res[[k]]; tr <- T[[paste0(k,"_lfc1")]]
  stopifnot(identical(rownames(tr), ql$ensembl))
  for (d in c("up","down")) {
    s <- if (d=="up") 1 else -1
    f <- ql$FDR<0.05 & s*ql$logFC>1
    t <- tr$FDR<0.05 & s*tr$logFC>0
    cat(sprintf("%-11s %-5s %8d %8d %8d %8d\n",k,d,sum(f),sum(t),sum(f&t),sum(f&!t)))
    if (any(t&!f)) cat("   !! treat-only genes:",sum(t&!f),"\n")
  }
  if (k=="Butyrate") { ff <- ql$FDR<0.05 & abs(ql$logFC)>1; tt <- tr$FDR<0.05
    cat(sprintf("   filter-only genes: median |logFC| %.2f (range %.2f-%.2f); treat genes median |logFC| %.2f\n",
      median(abs(ql$logFC[ff&!tt])), min(abs(ql$logFC[ff&!tt])), max(abs(ql$logFC[ff&!tt])), median(abs(ql$logFC[tt])))) }
}
cat("\n(2) Butyrate primary set (glmTreat |log2FC|>1, FDR<0.05) against the TSA response\n")
b <- T$Butyrate_lfc1; t <- W$res$TSA
sb <- b$FDR<0.05
same <- sb & t$FDR<0.05 & sign(t$logFC)==sign(b$logFC)
opp  <- sb & t$FDR<0.05 & sign(t$logFC)!=sign(b$logFC)
ns   <- sb & t$FDR>=0.05
cat(sprintf("butyrate genes %d | TSA significant same direction %d (%.1f%%) | TSA opposite %d | TSA not significant %d (%.1f%%)\n",
  sum(sb), sum(same), 100*mean(same[sb]), sum(opp), sum(ns), 100*mean(ns[sb])))
r <- cor(W$res$Butyrate$logFC, W$res$TSA$logFC); rs <- cor(W$res$Butyrate$logFC, W$res$TSA$logFC, method="spearman")
fit <- lm(W$res$Butyrate$logFC ~ W$res$TSA$logFC)
cat(sprintf("all tested genes: Pearson r %.3f | Spearman rho %.3f | slope %.2f | butyrate variance NOT explained by TSA (1-R^2) %.1f%%\n",
  r, rs, coef(fit)[2], 100*(1-summary(fit)$r.squared)))
