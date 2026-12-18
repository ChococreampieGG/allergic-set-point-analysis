A1 analysis — how to rerun in RStudio (macOS)

1) Install packages once (R console):
   install.packages(c("BiocManager", "readxl"))
   BiocManager::install(c("edgeR", "limma", "org.Hs.eg.db"))

2) Make a project folder, e.g. ~/A1, with a subfolder "data" containing:
   1-s2.0-S0091674924000769-mmc4.xlsx   Zhang et al. 2024 JACI, Supplementary Table 4
   eji6001-sup-0002-tables1.xlsx        Folkerts et al. 2025 Eur J Immunol, Table S1
   GSE248578_counts.tsv.gz              GEO file GSE248578_RNA_seq_counts.tsv.gz, renamed
   GSE279725_rpkm.txt.gz                GEO file GSE279725_D1_D2_0h_24h_rpkm.txt.gz, renamed

3) Run the scripts in order, in the Terminal tab of RStudio (each takes the project folder as its only argument):
   Rscript 00_prepare_inputs.R  ~/A1
   Rscript 01_harmonize.R       ~/A1
   Rscript 02_wang_DE.R         ~/A1
   Rscript 02b_wang_treat.R     ~/A1
   Rscript 03_universe_K.R      ~/A1      (optional: universe sizes)
   Rscript 04_compare_thresholds.R ~/A1   (optional: glmTreat vs filter; butyrate vs TSA)
   Rscript 05_folkerts_check.R  ~/A1      (optional: 551 vs 605 check)
   Rscript 06_enrichment.R      ~/A1      (main result; about 1 minute, 10,000 permutations)
   Rscript 08_figure.R          ~/A1      (Supplementary Figure; needs install.packages("ggplot2"))

Results are written to ~/A1/out (A1_primary_18.csv, A1_TSA_comparator_6.csv, A1_sensA_filter.csv, A1_sensB_N22067.csv).
Fixed random seed (20261123): rerunning gives identical permutation P-values.
Tested end-to-end with R 4.3.3, edgeR 4.0.16, limma 3.58.1, org.Hs.eg.db 3.18.0, readxl 1.4.3.
A newer org.Hs.eg.db can map a few renamed genes differently; numbers may shift by one or two genes.
