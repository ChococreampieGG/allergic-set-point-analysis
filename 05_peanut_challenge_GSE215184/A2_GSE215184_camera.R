# A2: independent peanut-challenge whole-blood cohort (Rijavec et al., GEO GSE215184)
# Tests whether SCFA-responsive gene sets (A1 output) shift inversely in blood during the reaction.
# Design: paired limma-voom (~ patient + time) per contrast; gene sets tested with camera (inter.gene.cor = 0.01).
# Needs outputs of A1 steps 00-02b in <S>/out (harmonized.rds, wang_DE.rds, wang_treat.rds).
# Input files in <S>/data:
#   GSE215184_ANFX_human_readCounts.txt   GEO supplementary count file (92 human samples; gene symbols)
#   GSE215184_sample_metadata.csv         sample, stage, patient  (from the GEO series matrix; included in the repository)
#   rna_immune_cell.tsv                   Human Protein Atlas immune cell RNA (for the cell-composition sensitivity analyses)
#   rijavec_29genes_logFC_DBPCFC.csv      Table 4 of Rijavec et al. 2022 (29 genes; logFC after challenge vs before), for the pipeline check
# Usage: Rscript A2_GSE215184_camera.R ~/A1
suppressMessages({ library(edgeR); library(limma); library(org.Hs.eg.db); library(AnnotationDbi) })
S <- commandArgs(trailingOnly = TRUE)[1]; D <- file.path(S, "data"); O <- file.path(S, "out")
set.seed(20261123)
uq <- function(x) unique(x[!is.na(x)])

# ---------------- samples: PEANUT cohort only (CORTICO and ANFX emergency-department samples not used) ----------------
meta <- read.csv(file.path(D, "GSE215184_sample_metadata.csv"), stringsAsFactors = FALSE)
meta <- meta[grepl("^PEANUT", meta$stage), ]                         # 32 samples, 11 patients
stopifnot(nrow(meta) == 32, length(unique(meta$patient)) == 11)
meta$time <- c(PEANUT1 = "pre", PEANUT2 = "reaction", PEANUT3 = "excluded", PEANUT4 = "post")[meta$stage]
x <- read.delim(file.path(D, "GSE215184_ANFX_human_readCounts.txt"), check.names = FALSE, stringsAsFactors = FALSE)
cnt <- as.matrix(x[, meta$sample]); rownames(cnt) <- x[[1]]

# ---------------- symbol -> Entrez (same rule as A1 step 1: official symbol, then unambiguous alias) ----------------
sym <- AnnotationDbi::toTable(org.Hs.egSYMBOL); ali <- AnnotationDbi::toTable(org.Hs.egALIAS2EG)
an <- table(ali$alias_symbol); au <- ali[ali$alias_symbol %in% names(an)[an == 1], ]
eg <- sym$gene_id[match(rownames(cnt), sym$symbol)]
mi <- is.na(eg); eg[mi] <- au$gene_id[match(rownames(cnt)[mi], au$alias_symbol)]
ok <- !is.na(eg)
# where several rows map to one Entrez ID, keep the row with the highest total count
o <- order(-rowSums(cnt)); keep <- o[ok[o] & !duplicated(eg[o])]
cnt <- cnt[keep, ]; rownames(cnt) <- eg[keep]
y <- DGEList(cnt)
kp <- filterByExpr(y, group = factor(meta$stage))                   # across all 32 samples
y <- calcNormFactors(y[kp, , keep.lib.sizes = FALSE])
blood <- rownames(y)
cat("Blood universe (filterByExpr, Entrez):", length(blood), "(manuscript: 16,593)\n")

# ---------------- gene sets from A1 ----------------
H <- readRDS(file.path(O, "harmonized.rds")); W <- readRDS(file.path(O, "wang_DE.rds")); Tr <- readRDS(file.path(O, "wang_treat.rds"))
treat_set <- function(k, dir) { t <- Tr[[paste0(k, "_lfc1")]]; s <- if (dir == "up") t$logFC > 0 else t$logFC < 0; uq(t$entrez[t$FDR < 0.05 & s]) }
sets <- list(
  "MastCell|Butyrate|down"   = list(u = "MastCell",   g = uq(H$fk_dn$entrez), fam = "primary"),
  "MastCell|Butyrate|up"     = list(u = "MastCell",   g = uq(H$fk_up$entrez), fam = "primary"),
  "Macrophage|Butyrate|down" = list(u = "Macrophage", g = treat_set("Butyrate", "down"),   fam = "exploratory"),
  "Macrophage|Butyrate|up"   = list(u = "Macrophage", g = treat_set("Butyrate", "up"),     fam = "exploratory"),
  "Macrophage|Propionate|down" = list(u = "Macrophage", g = treat_set("Propionate", "down"), fam = "exploratory"),
  "Macrophage|Propionate|up"   = list(u = "Macrophage", g = treat_set("Propionate", "up"),   fam = "exploratory"))
U <- list(MastCell = intersect(blood, uq(H$fk_univ_tab$entrez)), Macrophage = intersect(blood, uq(W$universe_entrez)))
cat("Background: mast cell", length(U$MastCell), "(manuscript 10,400) | macrophage", length(U$Macrophage), "(manuscript 12,478)\n")

# ---------------- Human Protein Atlas marker genes (composition sensitivity analyses) ----------------
hpa <- read.delim(file.path(D, "rna_immune_cell.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
hpa <- hpa[hpa[["Immune cell"]] != "total PBMC", ]
hw <- reshape(hpa[, c("Gene", "Immune cell", "nTPM")], idvar = "Gene", timevar = "Immune cell", direction = "wide")
rownames(hw) <- hw$Gene; hw$Gene <- NULL; colnames(hw) <- sub("^nTPM\\.", "", colnames(hw))
gname <- setNames(hpa[["Gene name"]][!duplicated(hpa$Gene)], hpa$Gene[!duplicated(hpa$Gene)])
# marker = nTPM >= 1 and at least four-fold higher than in EVERY other immune cell type
markers <- function(ct) { v <- hw[[ct]]; mx <- apply(as.matrix(hw[, setdiff(colnames(hw), ct)]), 1, max)
  unname(gname[rownames(hw)[!is.na(v) & v >= 1 & v >= 4 * mx]]) }
sym_ent <- function(s) uq(sym$gene_id[match(s, sym$symbol)])
mk <- list(basophil = markers("basophil"), neutrophil = markers("neutrophil"))
cat("HPA marker genes: basophil", length(mk$basophil), "(Entrez", length(sym_ent(mk$basophil)), ") | neutrophil", length(mk$neutrophil), "(Entrez", length(sym_ent(mk$neutrophil)), ") | manuscript: 268 and 248\n")

zscore_score <- function(v, ent) { m <- intersect(ent, rownames(v$E)); z <- t(scale(t(v$E[m, , drop = FALSE]))); colMeans(z) }
canon <- c("HDC", "CPA3", "MS4A2", "FCER1A", "GATA2", "CLC", "ENPP3", "CCR3", "SIGLEC8", "CEBPA")


# ---------------- contrasts ----------------
run_contrast <- function(post, label) {
  pts <- intersect(meta$patient[meta$time == "pre"], meta$patient[meta$time == post])
  m <- meta[meta$patient %in% pts & meta$time %in% c("pre", post), ]
  m$time <- factor(m$time, levels = c("pre", post)); m$patient <- factor(m$patient)
  yy <- y[, m$sample]; yy <- calcNormFactors(yy)
  des <- model.matrix(~ patient + time, m); coef <- paste0("time", post)
  v <- voom(yy, des, plot = FALSE); fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = coef, number = Inf, sort.by = "none")
  list(label = label, n = length(pts), m = m, v = v, des = des, coef = coef, tt = tt)
}
cons <- list(reaction = run_contrast("reaction", "reaction vs pre-challenge"),
             post     = run_contrast("post",     "2-4 h after reaction vs pre-challenge"))
cat("Pairs: reaction", cons$reaction$n, "| 2-4 h", cons$post$n, "\n")

cam <- function(con, g, univ, cor = 0.01, drop = NULL, des = con$des, vv = con$v) {
  u <- univ; if (!is.null(drop)) u <- setdiff(u, drop)
  idx <- list(set = which(u %in% g)); vs <- vv[u, ]
  r <- camera(vs, idx, design = des, contrast = ncol(des), inter.gene.cor = cor)   # contrast = last column (time effect)
  data.frame(n_set = length(idx$set), Direction = r$Direction, PValue = r$PValue)
}

res <- list()
for (cn in names(cons)) for (sn in names(sets)) {
  s <- sets[[sn]]; con <- cons[[cn]]
  r <- cam(con, s$g, U[[s$u]]); r$contrast <- cn; r$set <- sn; r$family <- s$fam; res[[length(res) + 1]] <- r
}
res <- do.call(rbind, res)
for (f in unique(res$family)) res$FDR[res$family == f] <- p.adjust(res$PValue[res$family == f], "BH")
# a result supports the prespecified hypothesis only if FDR < 0.05 AND the direction is inverse to the SCFA response
res$expected_direction <- ifelse(grepl("\\|down$", res$set), "Up", "Down")
res$supports_hypothesis <- res$FDR < 0.05 & res$Direction == res$expected_direction
write.csv(res, file.path(O, "A2_camera_primary_exploratory.csv"), row.names = FALSE)
cat("\n== Primary (4 tests) and exploratory (8 tests) ==\n"); print(res[, c("family","contrast","set","n_set","Direction","PValue","FDR","supports_hypothesis")], row.names = FALSE)

# ---------------- sensitivity analyses ----------------
sens <- list()
for (cn in names(cons)) for (sn in names(sets)) {
  s <- sets[[sn]]; con <- cons[[cn]]; u <- U[[s$u]]
  # (a) inter-gene correlation estimated from the data
  a <- cam(con, s$g, u, cor = NA); a$analysis <- "inter-gene correlation estimated"
  # (b) remove basophil- and neutrophil-enriched genes (HPA markers) from the test sets
  mk_ent <- union(sym_ent(mk$basophil), sym_ent(mk$neutrophil))
  b <- cam(con, setdiff(s$g, mk_ent), u); b$analysis <- "marker genes removed from set"
  # (c) basophil + neutrophil composition scores as covariates (HPA-defined markers)
  sc <- cbind(bas = zscore_score(con$v, sym_ent(mk$basophil)), neu = zscore_score(con$v, sym_ent(mk$neutrophil)))
  d1 <- cbind(con$des, sc[colnames(con$v$E), ]); d1 <- d1[, c(setdiff(colnames(d1), con$coef), con$coef)]
  c1 <- cam(con, s$g, u, des = d1); c1$analysis <- "covariates: HPA-defined basophil + neutrophil scores"
  # (d) post hoc: canonical basophil score (10 genes) + neutrophil score
  sc2 <- cbind(bas = zscore_score(con$v, sym_ent(canon)), neu = sc[, "neu"])
  d2 <- cbind(con$des, sc2[colnames(con$v$E), ]); d2 <- d2[, c(setdiff(colnames(d2), con$coef), con$coef)]
  c2 <- cam(con, s$g, u, des = d2); c2$analysis <- "covariates (post hoc): canonical basophil score + neutrophil score"
  for (z in list(a, b, c1, c2)) { z$contrast <- cn; z$set <- sn; sens[[length(sens) + 1]] <- z }
}
sens <- do.call(rbind, sens)
write.csv(sens, file.path(O, "A2_camera_sensitivity.csv"), row.names = FALSE)

# ---------------- canonical basophil score: paired change and paired t test ----------------
cat("\n== Canonical basophil score, change vs pre-challenge (paired t test) ==\n")
chk <- list()
for (cn in names(cons)) { con <- cons[[cn]]; v <- con$v; m <- con$m
  b <- zscore_score(v, sym_ent(canon)); pre <- b[m$sample[m$time == "pre"]]; po <- b[m$sample[m$time != "pre"]]
  pre <- pre[order(m$patient[match(names(pre), m$sample)])]; po <- po[order(m$patient[match(names(po), m$sample)])]
  tt <- t.test(po, pre, paired = TRUE)
  cat(sprintf("%-9s n=%d  mean change %.2f  P = %.3g\n", cn, length(pre), mean(po - pre), tt$p.value))
  chk[[cn]] <- data.frame(contrast = cn, n = length(pre), mean_change = mean(po - pre), P = tt$p.value) }
write.csv(do.call(rbind, chk), file.path(O, "A2_canonical_basophil_score.csv"), row.names = FALSE)

# ---------------- pipeline check against the original report (Rijavec et al. 2022, Table 4) ----------------
# Table 4 lists 29 genes dysregulated in all three study groups of the original article; its logFC_DBPCFC column
# (after challenge versus before) is stored in data/rijavec_29genes_logFC_DBPCFC.csv. We compare signs and logFC with ours.
f29 <- file.path(D, "rijavec_29genes_logFC_DBPCFC.csv")
if (file.exists(f29)) {
  ref <- read.csv(f29, stringsAsFactors = FALSE); ref$entrez <- sym$gene_id[match(ref$gene, sym$symbol)]
  cat("\n== Pipeline check: 29 genes of Table 4 (original report) ==\n")
  chk2 <- list()
  for (cn in names(cons)) { tt <- cons[[cn]]$tt; r <- tt[match(ref$entrez, rownames(tt)), ]
    ok2 <- !is.na(r$logFC); rr <- cor(r$logFC[ok2], ref$logFC_DBPCFC[ok2])
    cat(sprintf("%-9s genes found %d/29 | same sign %d | Pearson r = %.2f\n", cn, sum(ok2), sum(sign(r$logFC[ok2]) == sign(ref$logFC_DBPCFC[ok2])), rr))
    chk2[[cn]] <- data.frame(contrast = cn, found = sum(ok2), same_sign = sum(sign(r$logFC[ok2]) == sign(ref$logFC_DBPCFC[ok2])), pearson_r = rr) }
  write.csv(do.call(rbind, chk2), file.path(O, "A2_pipeline_check_29genes.csv"), row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(O, "A2_sessionInfo.txt"))
