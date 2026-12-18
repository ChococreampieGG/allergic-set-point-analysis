# =====================================================================
# Figure 3b (v3) : SCFA receptor expression across sorted human immune cells
# Source : Human Protein Atlas - Immune Cell (Blood Atlas)
#
# v2 대비 변경
#   (1) T-reg를 네 패널 모두에 강제 포함 (상위 N 필터와 무관하게 고정 행)
#   (2) facet 순서를 FFAR2 > FFAR3 > HCAR2 > FOXP3 로 강제하고 콘솔에서 검증
#   (3) mean 뿐 아니라 median / n / range 출력 (이상치 때문에 평균만 쓰면 위험)
#   (4) 패널마다 x축 범위가 다름을 그림 안에 명시
#
# 필요 파일 (같은 폴더)
#   rna_immune_cell.tsv         <- rna_immune_cell.tsv.zip
#   rna_immune_cell_sample.tsv  <- rna_immune_cell_sample.tsv.zip
#
# 실행 전: Session -> Set Working Directory -> To Source File Location
# =====================================================================

library(ggplot2)

ENSG <- c(FFAR2 = "ENSG00000126262",
          FFAR3 = "ENSG00000185897",
          HCAR2 = "ENSG00000182782",
          FOXP3 = "ENSG00000049768")
GENE_ORDER   <- c("FFAR2", "FFAR3", "HCAR2", "FOXP3")  # FOXP3(대조군)를 마지막에
FORCE_CELLS  <- c("T-reg")      # 값이 0이어도 네 패널에 반드시 표시
TOP_N        <- 8

stopifnot(all(GENE_ORDER %in% names(ENSG)))

pick <- function(nm, pat) { x <- grep(pat, nm, value = TRUE)
                            if (length(x)) x[1] else NA_character_ }

# ---- 0. 파일 확인 ----------------------------------------------------
if (!file.exists("rna_immune_cell.tsv")) {
  cat("[없음] rna_immune_cell.tsv\n현재 폴더:", getwd(), "\n"); print(list.files())
  stop("파일을 찾지 못했습니다.")
}

# ---- 1. 요약 파일 ----------------------------------------------------
sr <- read.delim("rna_immune_cell.tsv", sep = "\t", header = TRUE,
                 check.names = FALSE, stringsAsFactors = FALSE)
c_gene <- pick(names(sr), "^Gene$|^ENSG.ID$")
c_cell <- pick(names(sr), "^Immune.cell$|^Immune cell$|^Cell.type$")
c_val  <- pick(names(sr), "^nTPM$"); if (is.na(c_val)) c_val <- pick(names(sr), "^pTPM$")
stopifnot(!is.na(c_gene), !is.na(c_cell), !is.na(c_val))
cat("요약 파일 사용 열:", c_gene, "/", c_cell, "/", c_val, "\n")

sum_df <- data.frame(ensg = sr[[c_gene]], cell_type = sr[[c_cell]],
                     value = suppressWarnings(as.numeric(sr[[c_val]])),
                     stringsAsFactors = FALSE)
sum_df <- sum_df[sum_df$ensg %in% ENSG & !is.na(sum_df$value), ]
sum_df$gene <- names(ENSG)[match(sum_df$ensg, ENSG)]
sum_df <- sum_df[!grepl("PBMC", sum_df$cell_type, ignore.case = TRUE), ]
if (!nrow(sum_df)) stop("대상 유전자를 찾지 못했습니다.")

# 강제 표시 세포가 실제로 존재하는지 확인 (철자 불일치 조기 발견)
present <- unique(sum_df$cell_type)
bad <- setdiff(FORCE_CELLS, present)
if (length(bad)) {
  cat("\n[경고] FORCE_CELLS 중 데이터에 없는 이름:", paste(bad, collapse = ", "), "\n")
  cat("데이터의 cell type 목록:\n"); print(sort(present))
  stop("FORCE_CELLS 철자를 위 목록에 맞춰 고치세요.")
}

# ---- 2. 순위 --------------------------------------------------------
sum_df$rank <- NA_integer_
for (g in unique(sum_df$gene)) {
  i <- which(sum_df$gene == g)
  sum_df$rank[i] <- rank(-sum_df$value[i], ties.method = "min")
}
sum_df <- sum_df[order(match(sum_df$gene, GENE_ORDER), sum_df$rank), ]

cat("\n================ 유전자별 상위 6개 ================\n")
for (g in GENE_ORDER) {
  s <- sum_df[sum_df$gene == g, ]
  cat("\n", g, " (", c_val, ")\n", sep = "")
  print(head(s[, c("cell_type", "value", "rank")], 6), row.names = FALSE)
}

cat("\n========== 대조군 위치: FORCE_CELLS 의 유전자별 값/순위 ==========\n")
fc <- sum_df[sum_df$cell_type %in% FORCE_CELLS, ]
print(fc[order(match(fc$gene, GENE_ORDER)),
         c("gene", "cell_type", "value", "rank")], row.names = FALSE)

write.csv(sum_df[, c("gene","ensg","cell_type","value","rank")],
          "Fig3b_input.csv", row.names = FALSE)

# ---- 3. 개체별 값 ----------------------------------------------------
don_df <- NULL
if (file.exists("rna_immune_cell_sample.tsv")) {
  dr <- read.delim("rna_immune_cell_sample.tsv", sep = "\t", header = TRUE,
                   check.names = FALSE, stringsAsFactors = FALSE)
  d_gene <- pick(names(dr), "^ENSG.ID$|^Gene$")
  d_cell <- pick(names(dr), "^Immune.cell$|^Immune cell$|^Cell.type$")
  d_val  <- pick(names(dr), "^nTPM$"); if (is.na(d_val)) d_val <- pick(names(dr), "^pTPM$")

  if (!any(is.na(c(d_gene, d_cell, d_val)))) {
    cat("\nsample 파일 사용 열:", d_gene, "/", d_cell, "/", d_val, "\n")
    don_df <- data.frame(ensg = dr[[d_gene]], cell_type = dr[[d_cell]],
                         value = suppressWarnings(as.numeric(dr[[d_val]])),
                         stringsAsFactors = FALSE)
    don_df <- don_df[don_df$ensg %in% ENSG & !is.na(don_df$value), ]
    don_df$gene <- names(ENSG)[match(don_df$ensg, ENSG)]
    don_df <- don_df[!grepl("PBMC", don_df$cell_type, ignore.case = TRUE), ]
    write.csv(don_df[, c("gene","cell_type","value")],
              "Fig3b_donor.csv", row.names = FALSE)

    cat("\n===== 본문에 쓸 수치: 상위 3개 + 대조군의 개체별 통계 =====\n")
    cat("(평균만 쓰지 말 것. median과 range를 같이 보고할 것)\n\n")
    for (g in GENE_ORDER) {
      s <- sum_df[sum_df$gene == g, ]
      cells <- unique(c(head(s$cell_type, 3), FORCE_CELLS))
      cat("--", g, "--\n")
      for (ct in cells) {
        d <- don_df$value[don_df$gene == g & don_df$cell_type == ct]
        if (!length(d)) { cat(sprintf("  %-24s 개체 데이터 없음\n", ct)); next }
        cat(sprintf("  %-24s n=%d  mean=%6.1f  median=%6.1f  range=%.1f-%.1f\n",
                    ct, length(d), mean(d), median(d), min(d), max(d)))
      }
      cat("\n")
    }
  } else cat("\n[건너뜀] sample 파일 열 인식 실패\n")
} else cat("\n[알림] rna_immune_cell_sample.tsv 없음 — 막대만 그립니다.\n")

# ---- 4. 작도 ---------------------------------------------------------
plot_df <- do.call(rbind, lapply(GENE_ORDER, function(g) {
  s <- sum_df[sum_df$gene == g, ]
  keep <- union(head(s$cell_type, TOP_N), FORCE_CELLS)   # 대조군 고정 포함
  s[s$cell_type %in% keep, ]
}))
plot_df$lab  <- paste(plot_df$gene, plot_df$cell_type, sep = "__")
plot_df$gene <- factor(plot_df$gene, levels = GENE_ORDER)

# 검증: 순서와 대조군 포함 여부를 눈으로 확인
cat("\n[검증] facet 순서:", paste(levels(plot_df$gene), collapse = " > "), "\n")
cat("[검증] 패널별 T-reg 포함:\n")
print(table(plot_df$gene, plot_df$cell_type %in% FORCE_CELLS)[, "TRUE", drop = FALSE])

p <- ggplot(plot_df, aes(x = reorder(lab, value), y = value)) +
  geom_col(width = 0.65, fill = "grey35") +
  coord_flip() +
  scale_x_discrete(labels = function(x) sub("^.*__", "", x)) +
  facet_wrap(~ gene, scales = "free", ncol = 2, drop = FALSE) +
  labs(x = NULL,
       y = paste0(c_val, " (Human Protein Atlas, sorted immune cells)"),
       caption = "Note: x-axis scale differs between panels. Open circles = individual donors.") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", color = NA),
        strip.text = element_text(face = "bold.italic"),
        plot.caption = element_text(hjust = 0, size = 7, color = "grey30"))

if (!is.null(don_df)) {
  pts <- merge(don_df, unique(plot_df[, c("gene","cell_type","lab")]),
               by = c("gene","cell_type"))
  pts$gene <- factor(pts$gene, levels = GENE_ORDER)
  if (nrow(pts)) p <- p + geom_point(data = pts, aes(x = lab, y = value),
                                     shape = 21, fill = "white",
                                     size = 1.5, stroke = 0.4)
}

print(p)
ggsave("Figure3b.pdf", p, width = 7.2, height = 5.6)
cat("\n완료: Fig3b_input.csv / Fig3b_donor.csv / Figure3b.pdf\n")
