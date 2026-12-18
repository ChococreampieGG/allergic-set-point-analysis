# A1 step 3: per-universe sizes (N) and Zhang set sizes within each universe (K). No overlaps with SCFA sets are computed here.
S <- commandArgs(trailingOnly=TRUE)[1]; O <- file.path(S,"out")
H <- readRDS(file.path(O,"harmonized.rds")); W <- readRDS(file.path(O,"wang_DE.rds"))
U <- list(Macrophage_GSE248578 = W$universe_entrez,
          MastCell_GSE279725   = unique(na.omit(H$fk_univ_tab$entrez)))
Z <- lapply(H$zh, function(m) unique(na.omit(m$entrez)))
cat(sprintf("%-22s %7s | %-17s %-17s %-17s\n","universe","N","E3 (258 mapped)","E4 (933)","E5 (1268)"))
for (u in names(U)) cat(sprintf("%-22s %7d | %5d (%4.1f%%)     %5d (%4.1f%%)     %5d (%4.1f%%)\n", u, length(U[[u]]),
  sum(Z$E3 %in% U[[u]]), 100*mean(Z$E3 %in% U[[u]]), sum(Z$E4 %in% U[[u]]), 100*mean(Z$E4 %in% U[[u]]),
  sum(Z$E5 %in% U[[u]]), 100*mean(Z$E5 %in% U[[u]])))
cat("Both universes:", length(intersect(U[[1]],U[[2]])), "\n")
