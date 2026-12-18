# A1 step 2b: effect-size-aware signatures (edgeR glmTreat, H0: |log2FC| <= lfc)
suppressMessages({ library(edgeR) })
S <- commandArgs(trailingOnly = TRUE)[1]; D <- file.path(S,"data"); O <- file.path(S,"out")
H <- readRDS(file.path(O,"harmonized.rds")); W <- readRDS(file.path(O,"wang_DE.rds"))
cnt <- read.delim(gzfile(file.path(D,"GSE248578_counts.tsv.gz")), check.names=FALSE)
rownames(cnt) <- sub("\\..*$","",cnt$gene_id); cnt$gene_id <- NULL
y <- DGEList(cnt[W$universe_ensembl, ], samples=W$samples)
y <- calcNormFactors(y); y <- estimateDisp(y, W$design); fit <- glmQLFit(y, W$design, robust=TRUE)
cf <- c(Propionate="trtPropionate_LPS", Butyrate="trtButyrate_LPS", TSA="trtTrichostatin_LPS", Acetate="trtAcetate_LPS")
out <- list()
cat(sprintf("%-11s %-10s %6s %6s\n","contrast","threshold","up","down"))
for (lfc in c(1, 2)) for (k in names(cf)) {
  tt <- topTags(glmTreat(fit, coef=cf[k], lfc=lfc), n=Inf, sort.by="none")$table
  tt$entrez <- H$wang_map$entrez[match(rownames(tt), H$wang_map$ensembl)]
  sig <- tt$FDR < 0.05
  out[[paste(k,lfc,sep="_lfc")]] <- tt
  cat(sprintf("%-11s %-10s %6d %6d\n", k, paste0("|lfc|>",lfc), sum(sig&tt$logFC>0), sum(sig&tt$logFC<0)))
}
saveRDS(out, file.path(O,"wang_treat.rds"))
# How much of the butyrate signature is the generic HDAC-inhibitor (TSA) response?
b <- W$res$Butyrate; t <- W$res$TSA
sb <- b$FDR<0.05; st <- t$FDR<0.05
cat("\nFDR<0.05 sets: butyrate", sum(sb), "| TSA", sum(st), "| both", sum(sb&st),
    "| same sign among both:", round(mean(sign(b$logFC[sb&st])==sign(t$logFC[sb&st]))*100,1), "%\n")
cat("Correlation of logFC (all tested genes): butyrate~TSA r =", round(cor(b$logFC,t$logFC),3),
    "| propionate~TSA r =", round(cor(W$res$Propionate$logFC,t$logFC),3),
    "| butyrate~propionate r =", round(cor(b$logFC,W$res$Propionate$logFC),3), "\n")
