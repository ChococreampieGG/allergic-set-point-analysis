# A1 step 6: over-representation of independent SCFA-responsive signatures in Zhang 2024 threshold sets
# Primary (18 tests, BH within 18): {macrophage butyrate up/down, propionate up/down (glmTreat lfc=1, FDR<0.05),
#                                    mast-cell butyrate up/down (Folkerts Table S1)} x {E3, E4, E5}
# Comparator (6 tests, BH within 6): macrophage TSA up/down x {E3, E4, E5}
# Sensitivity: (A) post-hoc filter sets; (B) denominator N = 22,067 (NOT a common-universe test);
#              (C) expression-matched permutation, 10,000 draws
suppressMessages({ library(edgeR); library(org.Hs.eg.db); library(AnnotationDbi) })
S <- commandArgs(trailingOnly = TRUE)[1]; D <- file.path(S, "data"); O <- file.path(S, "out")
H <- readRDS(file.path(O, "harmonized.rds")); W <- readRDS(file.path(O, "wang_DE.rds")); Tr <- readRDS(file.path(O, "wang_treat.rds"))
NPERM <- 10000; set.seed(20261123)
sym <- AnnotationDbi::toTable(org.Hs.egSYMBOL); e2s <- function(e) sym$symbol[match(e, sym$gene_id)]
uq <- function(x) unique(x[!is.na(x)])

# ---------------- universes ----------------
U <- list(Macrophage = uq(W$universe_entrez), MastCell = uq(H$fk_univ_tab$entrez))
Z <- lapply(H$zh, function(m) uq(m$entrez))

# ---------------- SCFA signatures ----------------
treat_set <- function(k, dir) { t <- Tr[[paste0(k, "_lfc1")]]; s <- if (dir == "up") t$logFC > 0 else t$logFC < 0; uq(t$entrez[t$FDR < 0.05 & s]) }
filt_set  <- function(k, dir) { q <- W$res[[k]]; s <- if (dir == "up") q$logFC > 1 else q$logFC < -1; uq(q$entrez[q$FDR < 0.05 & s]) }
sets <- list(
  "Macrophage|Butyrate|up"   = list(u = "Macrophage", g = treat_set("Butyrate", "up")),
  "Macrophage|Butyrate|down" = list(u = "Macrophage", g = treat_set("Butyrate", "down")),
  "Macrophage|Propionate|up"   = list(u = "Macrophage", g = treat_set("Propionate", "up")),
  "Macrophage|Propionate|down" = list(u = "Macrophage", g = treat_set("Propionate", "down")),
  "MastCell|Butyrate|up"   = list(u = "MastCell", g = uq(H$fk_up$entrez)),
  "MastCell|Butyrate|down" = list(u = "MastCell", g = uq(H$fk_dn$entrez)))
tsa <- list("Macrophage|TSA|up" = list(u = "Macrophage", g = treat_set("TSA", "up")),
            "Macrophage|TSA|down" = list(u = "Macrophage", g = treat_set("TSA", "down")))
filt <- list("Macrophage|Butyrate|up" = filt_set("Butyrate", "up"), "Macrophage|Butyrate|down" = filt_set("Butyrate", "down"),
             "Macrophage|Propionate|up" = filt_set("Propionate", "up"), "Macrophage|Propionate|down" = filt_set("Propionate", "down"))

# ---------------- baseline expression for matching ----------------
cnt <- read.delim(gzfile(file.path(D, "GSE248578_counts.tsv.gz")), check.names = FALSE)
rownames(cnt) <- sub("\\..*$", "", cnt$gene_id); cnt$gene_id <- NULL
y <- calcNormFactors(DGEList(cnt[W$universe_ensembl, ]))
lc <- cpm(y, log = TRUE)[, grepl("^NaCL_LPS_", colnames(y))]          # reference condition
mac_expr <- tapply(rowMeans(lc), H$wang_map$entrez[match(rownames(lc), H$wang_map$ensembl)], mean)
rp <- read.delim(gzfile(file.path(D, "GSE279725_rpkm.txt.gz")), check.names = FALSE, quote = "")
rp$symbol <- sub("\\|.*$", "", rp[["Annotation/Divergence"]]); fp <- grep("FPKM$", colnames(rp), value = TRUE)
rp$entrez <- H$fk_univ_tab$entrez[match(rp$symbol, H$fk_univ_tab$input)]
mc_expr <- tapply(log2(rowMeans(rp[, fp[grepl("0H", fp)]]) + 1), rp$entrez, mean)   # vehicle
EXPR <- list(Macrophage = mac_expr[U$Macrophage], MastCell = mc_expr[U$MastCell])
stopifnot(!anyNA(EXPR$Macrophage), !anyNA(EXPR$MastCell))

# ---------------- core test ----------------
ora <- function(g, zset, univ) {
  g <- intersect(g, univ); zz <- intersect(zset, univ); N <- length(univ); n <- length(g); K <- length(zz)
  ov <- intersect(g, zz); x <- length(ov)
  m <- matrix(c(x, n - x, K - x, N - n - K + x), 2)
  f1 <- fisher.test(m, alternative = "greater"); f2 <- fisher.test(m)       # one-sided P; two-sided 95% CI
  data.frame(x = x, n = n, K = K, N = N, expected = n * K / N, fold = x / (n * K / N),
             OR = unname(f2$estimate), OR_lo95 = f2$conf.int[1], OR_hi95 = f2$conf.int[2], P = f1$p.value,
             overlap_genes = paste(sort(e2s(ov)), collapse = ";"), stringsAsFactors = FALSE)
}
perm_p <- function(g, zset, univ, expr) {
  g <- intersect(g, univ); zin <- univ %in% zset
  bins <- cut(expr[univ], breaks = unique(quantile(expr[univ], 0:10 / 10)), include.lowest = TRUE)
  need <- table(bins[univ %in% g]); idx <- split(seq_along(univ), bins)
  xobs <- sum(g %in% zset)
  null <- vapply(seq_len(NPERM), function(i) {
    s <- unlist(lapply(names(need), function(b) if (need[[b]] > 0) idx[[b]][sample.int(length(idx[[b]]), need[[b]])]))
    sum(zin[s]) }, numeric(1))
  c(perm_mean = mean(null), perm_P = (1 + sum(null >= xobs)) / (NPERM + 1))
}
run <- function(L, family, perm = FALSE) {
  out <- list()
  for (nm in names(L)) for (zn in names(Z)) {
    p <- strsplit(nm, "|", fixed = TRUE)[[1]]; u <- L[[nm]]$u
    r <- ora(L[[nm]]$g, Z[[zn]], U[[u]])
    if (perm) { pp <- perm_p(L[[nm]]$g, Z[[zn]], U[[u]], EXPR[[u]]); r$perm_expected <- pp[1]; r$perm_P <- pp[2] }
    out[[length(out) + 1]] <- cbind(data.frame(family = family, cell = p[1], treatment = p[2], direction = p[3], zhang_set = zn), r)
  }
  d <- do.call(rbind, out); d$FDR_BH <- p.adjust(d$P, "BH")
  if (perm) d$perm_FDR_BH <- p.adjust(d$perm_P, "BH")
  d
}

prim <- run(sets, "Primary (BH within 18)", perm = TRUE)
comp <- run(tsa, "TSA comparator (BH within 6)", perm = TRUE)
sA <- run(lapply(filt, function(g) list(u = "Macrophage", g = g)), "Sensitivity A: post-hoc filter sets (BH within 12)")
# (B) denominator sensitivity: N = 22,067, K = all mapped Zhang genes, no expression-universe restriction
sB <- do.call(rbind, lapply(names(sets), function(nm) do.call(rbind, lapply(names(Z), function(zn) {
  p <- strsplit(nm, "|", fixed = TRUE)[[1]]; g <- sets[[nm]]$g; zz <- Z[[zn]]; N <- 22067
  x <- length(intersect(g, zz)); n <- length(g); K <- length(zz); m <- matrix(c(x, n - x, K - x, N - n - K + x), 2)
  data.frame(family = "Sensitivity B: denominator N=22,067 (not a common-universe test)", cell = p[1], treatment = p[2],
             direction = p[3], zhang_set = zn, x = x, n = n, K = K, N = N, expected = n * K / N, fold = x / (n * K / N),
             OR = unname(fisher.test(m)$estimate), P = fisher.test(m, alternative = "greater")$p.value) }))))
sB$FDR_BH <- p.adjust(sB$P, "BH")

saveRDS(list(prim = prim, comp = comp, sA = sA, sB = sB), file.path(O, "enrichment.rds"))
write.csv(prim, file.path(O, "A1_primary_18.csv"), row.names = FALSE)
write.csv(comp, file.path(O, "A1_TSA_comparator_6.csv"), row.names = FALSE)
write.csv(sA, file.path(O, "A1_sensA_filter.csv"), row.names = FALSE)
write.csv(sB, file.path(O, "A1_sensB_N22067.csv"), row.names = FALSE)

show <- function(d, extra = NULL) {
  k <- d[, c("cell", "treatment", "direction", "zhang_set", "x", "n", "K", "N")]
  k$expected <- round(d$expected, 1); k$OR <- signif(d$OR, 3); k$P <- signif(d$P, 3); k$FDR <- signif(d$FDR_BH, 3)
  for (e in extra) k[[e]] <- signif(d[[e]], 3)
  print(k, row.names = FALSE)
}
options(width = 200)
cat("=== PRIMARY ===\n"); show(prim, c("perm_P", "perm_FDR_BH"))
cat("\n=== TSA COMPARATOR ===\n"); show(comp, c("perm_P", "perm_FDR_BH"))
cat("\n=== SENS A ===\n"); show(sA)
cat("\n=== SENS B ===\n"); show(sB)
cat("\nAcetate (excluded): FDR<0.05 DEG =", sum(W$res$Acetate$FDR < 0.05), "| glmTreat lfc=1 =", sum(Tr$Acetate_lfc1$FDR < 0.05), "\n")
