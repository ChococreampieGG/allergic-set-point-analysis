# A1 step 0: extract gene lists from the two supplementary Excel files into <S>/data
# Needs: install.packages("readxl")
# Expected files in <S>/data:
#   1-s2.0-S0091674924000769-mmc4.xlsx   (Zhang et al. 2024 JACI, Supplementary Table 4: sheets "Table E3"..."Table E7")
#   eji6001-sup-0002-tables1.xlsx        (Folkerts et al. 2025 Eur J Immunol, Table S1)
#   GSE248578_counts.tsv.gz  (GEO GSE248578_RNA_seq_counts.tsv.gz, renamed)
#   GSE279725_rpkm.txt.gz    (GEO GSE279725_D1_D2_0h_24h_rpkm.txt.gz, renamed)
suppressMessages(library(readxl))
S <- commandArgs(trailingOnly = TRUE)[1]; D <- file.path(S, "data")
zx <- file.path(D, "1-s2.0-S0091674924000769-mmc4.xlsx")
col2 <- function(sheet) { v <- as.character(read_excel(zx, sheet = sheet, col_names = FALSE, .name_repair = "minimal")[[1]]); trimws(v[!is.na(v) & v != ""]) }
first_gene <- function(v, header) v[(which(v == header)[1] + 1):length(v)]   # rows after the column header (readxl drops the empty leading column, so genes are in column 1)
E3 <- first_gene(col2("Table E3"), "Transcript")
E4 <- col2("Table E4")[-1]; E5 <- col2("Table E5")[-1]
stopifnot(length(E3) == 285, length(E4) == 1024, length(E5) == 1398)
for (s in c("E3", "E4", "E5")) writeLines(get(s), file.path(D, paste0("zhang_", s, ".txt")))
fk <- read_excel(file.path(D, "eji6001-sup-0002-tables1.xlsx"), col_names = FALSE, .name_repair = "minimal")
fk <- fk[!is.na(suppressWarnings(as.numeric(fk[[6]]))), ]            # data rows: numeric Log2 FC in column 6
fc <- as.numeric(fk[[6]]); g <- trimws(as.character(fk[[1]]))
stopifnot(length(g) == 1469, !anyDuplicated(g))
writeLines(g[fc > 0], file.path(D, "folkerts_up.txt")); writeLines(g[fc < 0], file.path(D, "folkerts_down.txt"))
cat("Zhang E3/E4/E5:", length(E3), length(E4), length(E5), "| Folkerts up/down:", sum(fc > 0), sum(fc < 0), "\n")
