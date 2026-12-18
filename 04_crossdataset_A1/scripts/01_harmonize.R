# A1 step 1: gene identifier harmonization and per-dataset universes
# Common key: Entrez Gene ID via org.Hs.eg.db (3.18.0, Entrez source 2023-09-11)
suppressMessages({ library(org.Hs.eg.db); library(AnnotationDbi) })
args <- commandArgs(trailingOnly = TRUE)
S <- if (length(args)) args[1] else "."
D <- file.path(S, "data"); O <- file.path(S, "out"); dir.create(O, showWarnings = FALSE)

# ---- symbol -> Entrez: official symbol first, then unambiguous alias ----
sym_map <- AnnotationDbi::toTable(org.Hs.egSYMBOL)        # gene_id, symbol
ali_map <- AnnotationDbi::toTable(org.Hs.egALIAS2EG)      # gene_id, alias_symbol
ali_n   <- table(ali_map$alias_symbol)
ali_uni <- ali_map[ali_map$alias_symbol %in% names(ali_n)[ali_n == 1], ]

fix_rnames <- function(x) {
  # Zhang tables carry R make.names() artefacts: '-' became '.' (ZSWIM8.AS1, DNAAF4.CCPG1).
  # GenBank clone names (AC068580.4, Z84466.1) legitimately contain '.', keep them.
  clone <- grepl("^[A-Z]{1,2}[0-9]{5,6}\\.[0-9]+$", x)
  ifelse(clone, x, gsub(".", "-", x, fixed = TRUE))
}
map_symbols <- function(x) {
  x <- trimws(x)
  eg <- sym_map$gene_id[match(x, sym_map$symbol)]
  how <- ifelse(is.na(eg), NA, "symbol")
  miss <- is.na(eg)
  eg[miss]  <- ali_uni$gene_id[match(x[miss], ali_uni$alias_symbol)]
  how[miss & !is.na(eg)] <- "alias"
  data.frame(input = x, entrez = eg, how = how, stringsAsFactors = FALSE)
}
rd <- function(f) readLines(file.path(D, f))

# ---- Zhang 2024 sets ----
zh <- list()
for (s in c("E3", "E4", "E5")) {
  raw <- rd(paste0("zhang_", s, ".txt"))
  m <- map_symbols(fix_rnames(raw)); m$raw <- raw
  zh[[s]] <- m
  write.csv(m, file.path(O, paste0("map_zhang_", s, ".csv")), row.names = FALSE)
}

# ---- Folkerts 2025 (GSE279725): DEG table S1 + universe from GEO RPKM ----
fk_up <- map_symbols(rd("folkerts_up.txt")); fk_dn <- map_symbols(rd("folkerts_down.txt"))
rp <- read.delim(gzfile(file.path(D, "GSE279725_rpkm.txt.gz")), check.names = FALSE, quote = "")
colnames(rp)[1] <- "id"
rp$symbol <- sub("\\|.*$", "", rp[["Annotation/Divergence"]])
fp <- grep("FPKM$", colnames(rp), value = TRUE)          # D2_0H, D5_0H, D2_24H, D5_24H
stopifnot(length(fp) == 4)
veh <- rowMeans(rp[, fp[grepl("0H", fp)]]); but <- rowMeans(rp[, fp[grepl("24H", fp)]])
# paper rule: "an average RPKM value higher than 1 in at least one condition"
rp$expressed <- veh > 1 | but > 1
fk_univ_tab <- map_symbols(unique(rp$symbol[rp$expressed]))

# ---- Wang 2024 (GSE248578): Ensembl -> Entrez ----
cnt <- read.delim(gzfile(file.path(D, "GSE248578_counts.tsv.gz")), check.names = FALSE)
ens <- sub("\\..*$", "", cnt$gene_id)
e2e <- AnnotationDbi::toTable(org.Hs.egENSEMBL2EG)        # gene_id, ensembl_id
ens_n <- table(e2e$ensembl_id)
e2e_uni <- e2e[e2e$ensembl_id %in% names(ens_n)[ens_n == 1], ]
wang_map <- data.frame(ensembl = ens, entrez = e2e_uni$gene_id[match(ens, e2e_uni$ensembl_id)])
saveRDS(list(zh = zh, fk_up = fk_up, fk_dn = fk_dn, fk_univ_tab = fk_univ_tab,
             rp_expressed_symbols = unique(rp$symbol[rp$expressed]),
             wang_map = wang_map, sym_map = sym_map),
        file.path(O, "harmonized.rds"))

# ---- report ----
rep1 <- function(lab, m) cat(sprintf("%-22s input %5d | mapped %5d (symbol %5d, alias %3d) | unmapped %4d\n",
  lab, nrow(m), sum(!is.na(m$entrez)), sum(m$how %in% "symbol"), sum(m$how %in% "alias"), sum(is.na(m$entrez))))
cat("== Identifier mapping ==\n")
for (s in names(zh)) rep1(paste("Zhang", s), zh[[s]])
rep1("Folkerts up", fk_up); rep1("Folkerts down", fk_dn)
rep1("Folkerts universe", fk_univ_tab)
cat(sprintf("%-22s input %5d | mapped %5d | unmapped %5d\n", "Wang (all Ensembl)",
            nrow(wang_map), sum(!is.na(wang_map$entrez)), sum(is.na(wang_map$entrez))))
cat("\nUnmapped Zhang E3:", paste(zh$E3$raw[is.na(zh$E3$entrez)], collapse = ", "), "\n")
cat("Alias-mapped Zhang E3:", paste(zh$E3$raw[zh$E3$how %in% "alias"], collapse = ", "), "\n")
cat("\n== Folkerts universe ==\n")
cat("RPKM rows:", nrow(rp), "| expressed (mean RPKM>1 in vehicle or butyrate):", sum(rp$expressed),
    "| unique expressed symbols:", length(unique(rp$symbol[rp$expressed])), "\n")
deg_sym <- c(rd("folkerts_up.txt"), rd("folkerts_down.txt"))
cat("Folkerts DEGs (Table S1) found among RPKM symbols:", sum(deg_sym %in% rp$symbol), "/", length(deg_sym),
    "| among EXPRESSED symbols:", sum(deg_sym %in% rp$symbol[rp$expressed]), "\n")
cat("Receptor membership: ", sapply(c("FFAR2","FFAR3","HCAR2"), function(g)
  paste0(g, "[E3:", g %in% zh$E3$input, " E4:", g %in% zh$E4$input, " E5:", g %in% zh$E5$input, "]")), "\n")
