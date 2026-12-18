# Analysis code for "The Allergic Set Point"

Code, gene panels and small source-data tables for the public-data analyses in

> Song D, Kim M, Kim JY. *The Allergic Set Point: Repositioning the Allergen Dose-Response Curve through Microbiota-Derived Short-Chain Fatty Acids.* Manuscript submitted to *International Archives of Allergy and Immunology* (2026).

All analyses use publicly available data. No new data were generated. Large input files are not stored here; the table below says where to download each one.

## Which script produces which result

| Manuscript item | Folder | Main script(s) | Public input |
|---|---|---|---|
| Fig. 3 (SCFA receptor positioning in human tissue single-cell data) | `01_census_receptors/` | `allergic_setpoint_day4_pipeline_v5.R` (sections 0-11), then `Figure3_final.R` | CZ CELLxGENE Discover Census, build 2025-11-08 |
| Fig. 4 (receptor expression in sorted immune cells) | `02_hpa_immune_cells/` | `Figure3b_HPA_v3.R` | Human Protein Atlas immune cell data: `rna_immune_cell.tsv`, `rna_immune_cell_sample.tsv` |
| GWAS Catalog and Open Targets analysis of the receptor genes | `03_gwas_opentargets/` | `Analysis4_GWAS_v2.R` | GWAS Catalog full associations file (`gwas-catalog-download-associations-alt-full.tsv`); Open Targets Platform GraphQL API |
| Supplementary Table S1, Supplementary Fig. S1 (SCFA-responsive gene sets vs. threshold-associated gene sets) | `04_crossdataset_A1/` | `scripts/00_...` to `scripts/06_...`, `scripts/08_figure.R` | GEO GSE248578, GEO GSE279725, Zhang et al. 2024 (JACI) Supplementary Table 4, Folkerts et al. 2025 (Eur J Immunol) Table S1 |
| Supplementary Table S2 (whole blood during peanut challenge) | `05_peanut_challenge_GSE215184/` | `A2_GSE215184_camera.R` | GEO GSE215184 count file; outputs of folder 04 |

Each script has a header that explains its inputs and outputs.

## Run order

1. **Folder 01.** Run the pipeline in sections, not all at once. Section 2 (extraction) takes several hours. Then run `Figure3_final.R`, which needs the `.rds` files written by the pipeline. `gene_panel.csv` is the gene panel used (4 core genes and the expression-matched null genes). `Figure3_source_data.csv` holds the values plotted in Fig. 3.
2. **Folder 02.** Put `rna_immune_cell.tsv` and `rna_immune_cell_sample.tsv` in the same folder as the script, set the working directory to the script's folder, and run it.
3. **Folder 03.** Put the GWAS Catalog file in the same folder, set the working directory to the script's folder, and run it. Part B needs internet access.
4. **Folder 04.** Follow `scripts/README_A1.txt`. In short: make a project folder with a `data/` subfolder holding the four input files named there, then run `Rscript scripts/00_prepare_inputs.R <folder>` through `06_enrichment.R` and `08_figure.R` in order.
5. **Folder 05.** Needs the `out/` folder produced by steps 00-02b of folder 04. Add these to the same `data/` folder: the GEO count file `GSE215184_ANFX_human_readCounts.txt`, the Human Protein Atlas file `rna_immune_cell.tsv`, and the two small files in `05_peanut_challenge_GSE215184/data/`. Then run `Rscript A2_GSE215184_camera.R <folder>`.

## Random seeds

| Purpose | Seed | Script |
|---|---|---|
| Selection of expression-matched null genes (Census) | 20261013 | `allergic_setpoint_day4_pipeline_v5.R` |
| Resampling of collections (Census) | 20261014 | `allergic_setpoint_day4_pipeline_v5.R` |
| Macrophage differential expression | 20261117 | `scripts/02_wang_DE.R` |
| Expression-matched permutation tests (10,000 draws) | 20261123 | `scripts/06_enrichment.R` |

## Software

- Census analysis: R with `cellxgene.census` and `tiledbsoma`; Census build 2025-11-08 (schema 2.4.0). Record `sessionInfo()` when you run it.
- Folders 04 and 05: R 4.3.3, edgeR 4.0.16, limma 3.58.1, org.Hs.eg.db 3.18.0, readxl 1.4.3. A newer org.Hs.eg.db can map a few renamed genes differently.

## Notes on reproducibility

- The Census pipeline header records that the first 68 of the 71 human tissue groups were extracted with an earlier version of the extraction code (tissue-level saving, `merge`-based accumulation) and the remaining three (eye, blood, brain) with section 2 of the script in this folder. The aggregation logic is the same and the output structure is identical. Re-extracting all tissues with section 2 reproduces the full set with a single code version.
- Comments inside several scripts are written in Korean.
- `05_peanut_challenge_GSE215184/data/GSE215184_sample_metadata.csv` was taken from the GEO series matrix of GSE215184. `rijavec_29genes_logFC_DBPCFC.csv` transcribes the logFC column (after challenge versus before) of Table 4 in Rijavec et al. 2022, *Front Immunol*, and is used only for the pipeline check.

## Files not included

Raw and intermediate files are not stored (`.rds` extraction batches, the 745 MB GWAS Catalog download, Human Protein Atlas tables, GEO count files). Download them from the sources in the table above.

## License

Code: MIT (see `LICENSE`). The public datasets keep their own licenses.
