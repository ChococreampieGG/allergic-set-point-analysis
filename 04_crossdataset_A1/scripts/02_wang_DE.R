# A1 step 2: GSE248578 (Wang et al. 2024 Cell Rep) donor-blocked differential expression
# Design: 3 donors x 6 conditions, paired. Model: ~ donor + treatment (edgeR quasi-likelihood).
# Primary contrasts: {Acetate, Propionate, Butyrate} + LPS vs NaCl + LPS. TSA + LPS = pipeline positive control only.
suppressMessages({ library(edgeR); library(limma) })
args <- commandArgs(trailingOnly = TRUE)
S <- if (length(args)) args[1] else "."
D <- file.path(S, "data"); O <- file.path(S, "out")
H <- readRDS(file.path(O, "harmonized.rds"))
set.seed(20261117)

cnt <- read.delim(gzfile(file.path(D, "GSE248578_counts.tsv.gz")), check.names = FALSE)
rownames(cnt) <- sub("\\..*$", "", cnt$gene_id); cnt$gene_id <- NULL
stopifnot(ncol(cnt) == 18, !anyDuplicated(rownames(cnt)))
smp <- data.frame(id = colnames(cnt))
smp$donor <- factor(sub("^.*_([0-9])$", "D\\1", smp$id))
smp$trt <- sub("_[0-9]$", "", smp$id)
smp$trt <- factor(smp$trt, levels = c("NaCL_LPS", "NaCL", "Trichostatin_LPS",
                                      "Acetate_LPS", "Propionate_LPS", "Butyrate_LPS"))
stopifnot(!anyNA(smp$trt), all(table(smp$donor, smp$trt) == 1))   # fully paired 3 x 6

y <- DGEList(cnt, samples = smp)
design <- model.matrix(~ donor + trt, data = smp)        # reference level = NaCl + LPS
keep <- filterByExpr(y, design = design)                  # same filter family as the authors
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)                                   # TMM
y <- estimateDisp(y, design)
fit <- glmQLFit(y, design, robust = TRUE)

contr <- c(Acetate = "trtAcetate_LPS", Propionate = "trtPropionate_LPS",
           Butyrate = "trtButyrate_LPS", TSA = "trtTrichostatin_LPS", LPS = "trtNaCL")
res <- lapply(contr, function(cf) {
  tt <- topTags(glmQLFTest(fit, coef = cf), n = Inf, sort.by = "none")$table
  tt$ensembl <- rownames(tt)
  tt$entrez <- H$wang_map$entrez[match(tt$ensembl, H$wang_map$ensembl)]
  tt
})
# coefficient for trtNaCL = (NaCl alone) - (NaCl + LPS); flip so 'LPS' reads as LPS response
res$LPS$logFC <- -res$LPS$logFC

saveRDS(list(res = res, universe_ensembl = rownames(y), universe_entrez =
               unique(na.omit(H$wang_map$entrez[match(rownames(y), H$wang_map$ensembl)])),
             design = design, samples = smp), file.path(O, "wang_DE.rds"))
for (k in names(res)) write.csv(res[[k]], file.path(O, paste0("wang_DE_", k, "_vs_NaClLPS.csv")), row.names = FALSE)

cat("Genes tested after filterByExpr:", nrow(y), "of", nrow(cnt),
    "| with Entrez:", sum(!is.na(H$wang_map$entrez[match(rownames(y), H$wang_map$ensembl)])), "\n")
cat("Common BCV:", round(sqrt(y$common.dispersion), 3), "\n\n")
cat(sprintf("%-11s %7s %7s %7s | Entrez-mapped up/down\n", "contrast", "up", "down", "total"))
for (k in names(res)) {
  r <- res[[k]]; sig <- r$FDR < 0.05
  cat(sprintf("%-11s %7d %7d %7d | %d / %d\n", k, sum(sig & r$logFC > 0), sum(sig & r$logFC < 0), sum(sig),
              length(unique(na.omit(r$entrez[sig & r$logFC > 0]))), length(unique(na.omit(r$entrez[sig & r$logFC < 0])))))
}
# Sanity: genes named by the authors (CFLAR, IL10 lost with butyrate/propionate)
chk <- c(CFLAR = "8837", IL10 = "3586", IL1B = "3553", NLRP3 = "114548")
cat("\nSanity genes (logFC, FDR) vs NaCl+LPS:\n")
for (g in names(chk)) {
  line <- sapply(c("Butyrate", "Propionate", "Acetate", "TSA"), function(k) {
    r <- res[[k]][which(res[[k]]$entrez == chk[g])[1], ]
    if (is.na(r$logFC)) "NA" else sprintf("%s %+.2f (%.1e)", k, r$logFC, r$FDR)
  })
  cat(sprintf("  %-6s %s\n", g, paste(line, collapse = " | ")))
}
