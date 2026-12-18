# =====================================================================
# Figure 3 (최종본) : SCFA 수용체 위치 히트맵  -- 인체, CELLxGENE Census
#
# 이 스크립트는 단독으로 실행됩니다 (Census 연결 불필요, 약 10~20초).
#   R 콘솔 / RStudio :  source("~/allergic_setpoint_day4/Figure3_final.R")
#   터미널            :  Rscript ~/allergic_setpoint_day4/Figure3_final.R
#
# 필요한 파일 (모두 ~/allergic_setpoint_day4 안에 이미 있음)
#   session1_objects.rds  : F, cl, all_cls   (그림의 값 계산)
#   enrich_result.rds     : EN               (z-enrichment)
#   bootstrap_result.rds  : out              (collection 단위 resampling 결과)
#   depth_all.rds, detect_all.rds            (점검용 QC 출력에만 사용. 없으면 QC만 건너뜀)
#
# 출력 (같은 폴더)
#   Figure3_final.pdf (벡터), Figure3_final.png (600 dpi), Figure3_source_data.csv
#
# v5 SECTION 8과의 차이 (값 계산은 동일, 아래만 추가/변경)
#   1) 밴드: Gate -> Amplifier(effector + myeloid/APC 통합) -> Brake -> Other
#   2) keratinocyte 행 추가 (Gate). 필터 후 17 blocks라 enrichment는 n/e, pooled 검출률만 표시
#   3) 구획 편중 칸에 dagger 표시 (mast-FFAR3, non-classical monocyte-FFAR3)
#   4) bootstrap에서 z>2가 95% 이상 유지된 칸에 굵은 테두리
#   5) 제목에 Census 빌드 날짜, PDF + PNG(600 dpi), 원본 수치 CSV
# =====================================================================

## ---------------- 설정 ----------------
OUT      <- normalizePath(Sys.getenv("FIG3_DIR", unset = "~/allergic_setpoint_day4"), mustWork = FALSE)
SAVE_DIR <- normalizePath(Sys.getenv("FIG3_SAVE", unset = OUT), mustWork = FALSE)
CENSUS_BUILD   <- "2025-11-08"   # 원고 Methods의 빌드와 같아야 함
MIN_B          <- 20             # z 계산에 필요한 informative block 수 (파이프라인과 동일)
MIN_DET        <- 0.5            # 이 값(%) 미만이면 z>0이어도 해석하지 않음 (회색)
ROBUST         <- 0.95           # bootstrap에서 z>2가 유지된 비율의 기준 (굵은 테두리)
ZMAX <- 12; ZMIN <- -3
TREG_FOXP3_MIN <- 5              # Treg 행 pooled 검출률에 쓸 조직의 FOXP3 검출률(%) 하한 (v5와 동일)
KERAT_SOURCE   <- "filtered"     # "filtered": 그림 파이프라인(688 blocks) 기준 / "unfiltered": 원고 본문 수치(30.6%) 계산 방식
cg <- c("FFAR2", "FFAR3", "HCAR2", "FOXP3")

## 구획 편중 칸 (원고 Section 4.1 / Methods의 점검 결과). 이 칸에만 dagger 표시
SKEW <- data.frame(key  = c("MAST", "non-classical monocyte"),
                   gene = c("FFAR3", "FFAR3"), stringsAsFactors = FALSE)

## 행 정의. key는 cl$cls의 클래스명(또는 아래 MEMBERS의 합산 행)
ROWS <- data.frame(
  key   = c("ENTEROCYTE", "intestine goblet cell", "basal cell", "KERAT",
            "MAST", "ILC", "NEUT",
            "classical monocyte", "non-classical monocyte", "monocyte", "macrophage", "DC",
            "Treg",
            "adipocyte", "microglial cell", "oligodendrocyte"),
  label = c("enterocyte", "intestine goblet cell", "basal cell", "keratinocyte",
            "mast cell", "ILC (pooled)", "neutrophil",
            "classical monocyte", "non-classical monocyte", "monocyte", "macrophage", "dendritic cell",
            "regulatory T cell",
            "adipocyte", "microglial cell", "oligodendrocyte"),
  group = c(rep("Gate", 4), rep("Amplifier", 8), "Brake", rep("Other", 3)),
  sub   = c(rep("", 4), rep("effector cells", 3), rep("myeloid / APC", 5), "", rep("", 3)),
  stringsAsFactors = FALSE)
MEMBERS <- list(KERAT = c("keratinocyte", "suprabasal keratinocyte"))   # 모낭 keratinocyte는 제외 (원고 점검과 동일)
members_of <- function(k) if (k %in% names(MEMBERS)) MEMBERS[[k]] else k

## ---------------- 입력 읽기 + 안전장치 ----------------
chk_file <- function(f) if (!file.exists(file.path(OUT, f))) stop(sprintf("파일이 없습니다: %s\n  (폴더: %s)", f, OUT), call. = FALSE)
for (f in c("session1_objects.rds", "enrich_result.rds", "bootstrap_result.rds")) chk_file(f)
dir.create(SAVE_DIR, showWarnings = FALSE, recursive = TRUE)

S <- readRDS(file.path(OUT, "session1_objects.rds"))
for (nm in c("F", "cl", "all_cls")) if (is.null(S[[nm]])) stop(sprintf("session1_objects.rds에 '%s'가 없습니다", nm), call. = FALSE)
F <- S$F; cl <- S$cl; all_cls <- S$all_cls
for (nm in c("cls", "block", "n_cells")) if (!nm %in% names(cl)) stop(sprintf("cl에 '%s' 열이 없습니다", nm), call. = FALSE)
if (!all(cg %in% colnames(F))) stop("F에 핵심 유전자 열이 없습니다: ", paste(setdiff(cg, colnames(F)), collapse = ", "), call. = FALSE)
if (nrow(F) != nrow(cl)) stop("F와 cl의 행 수가 다릅니다 (서로 다른 세션 객체)", call. = FALSE)

EN <- readRDS(file.path(OUT, "enrich_result.rds"))$EN
if (!all(cg %in% names(EN))) stop("enrich_result.rds의 EN에 핵심 유전자가 없습니다", call. = FALSE)
for (g in cg) if (!all(c("cls", "z") %in% names(EN[[g]]$all))) stop("EN$all에 cls/z 열이 없습니다: ", g, call. = FALSE)

BS <- readRDS(file.path(OUT, "bootstrap_result.rds"))$out
if (!all(c("gene", "cls", "frac_z_gt2") %in% names(BS))) stop("bootstrap_result.rds의 out에 gene/cls/frac_z_gt2 열이 없습니다", call. = FALSE)

miss_cls <- setdiff(unlist(lapply(ROWS$key, members_of)), all_cls)
if (length(miss_cls)) stop("데이터에 없는 클래스: ", paste(miss_cls, collapse = ", "), call. = FALSE)

nr <- nrow(ROWS); nc <- length(cg)

## ---------------- 값 계산 (v5 SECTION 8과 동일한 방식) ----------------
pool_det <- function(sel) { w <- cl$n_cells[sel]; sapply(cg, function(g) 100 * sum(F[sel, g] * w) / sum(w)) }
Dm <- matrix(NA_real_, nr, nc, dimnames = list(ROWS$key, cg))
for (i in seq_len(nr)) Dm[i, ] <- pool_det(cl$cls %in% members_of(ROWS$key[i]))
nblk <- setNames(sapply(ROWS$key, function(k) length(unique(cl$block[cl$cls %in% members_of(k)]))), ROWS$key)

## Treg 행: FOXP3 검출률이 TREG_FOXP3_MIN% 미만인 조직(주석 오염)은 pooled 검출률에서 제외 (v5와 동일)
s_tr <- cl$cls == "Treg"; tis_tr <- sub("^.*\r", "", cl$block[s_tr]); w_tr <- cl$n_cells[s_tr]
fo_tr <- tapply(F[s_tr, "FOXP3"] * w_tr, tis_tr, sum) / tapply(w_tr, tis_tr, sum) * 100
ok_tr <- tis_tr %in% names(fo_tr)[fo_tr >= TREG_FOXP3_MIN]
if (any(ok_tr)) Dm["Treg", ] <- sapply(cg, function(g) 100 * sum(F[s_tr, g][ok_tr] * w_tr[ok_tr]) / sum(w_tr[ok_tr]))

Zm <- matrix(NA_real_, nr, nc, dimnames = list(ROWS$key, cg))
for (g in cg) { a <- EN[[g]]$all; Zm[, g] <- a$z[match(ROWS$key, a$cls)] }
Zm["KERAT", ] <- NA_real_        # keratinocyte는 필터 후 블록 수가 MIN_B 미만이라 z를 계산하지 않음
if (nblk["KERAT"] >= MIN_B) stop(sprintf("keratinocyte가 필터 후 %d blocks로 %d 이상입니다. 이 경우 z를 파이프라인에서 계산해야 합니다 (KERAT 행을 n/e로 두면 안 됨)", nblk["KERAT"], MIN_B), call. = FALSE)

## (선택) 필터 전 계산: 원고 본문의 keratinocyte 수치(30.6%, 83,395 cells, 10 collections)의 출처
has_dd <- file.exists(file.path(OUT, "depth_all.rds")) && file.exists(file.path(OUT, "detect_all.rds"))
if (has_dd) { depth_all <- readRDS(file.path(OUT, "depth_all.rds")); detect_all <- readRDS(file.path(OUT, "detect_all.rds")) }
kerat_unfiltered <- function() {
  dd <- depth_all[grepl("keratinocyte", depth_all$cell_type) & !grepl("follicular|progenitor|precursor", depth_all$cell_type) &
                    depth_all$collection_doi != "", ]
  det <- sapply(cg, function(g) { tt <- detect_all[toupper(detect_all$gene) == g & detect_all$block_key %in% dd$block_key, ]
                                  100 * sum(tt$n_expressing) / sum(dd$n_cells) })
  list(det = det, blocks = length(unique(dd$block_key)), cells = sum(dd$n_cells), coll = length(unique(dd$collection_doi)))
}
KU <- if (has_dd) kerat_unfiltered() else NULL
if (KERAT_SOURCE == "unfiltered") {
  if (is.null(KU)) stop("KERAT_SOURCE='unfiltered'에는 depth_all.rds와 detect_all.rds가 필요합니다", call. = FALSE)
  Dm["KERAT", ] <- KU$det; nblk["KERAT"] <- KU$blocks
} else if (KERAT_SOURCE != "filtered") stop("KERAT_SOURCE는 'filtered' 또는 'unfiltered'", call. = FALSE)

## bootstrap으로 검증된 칸 (frac_z_gt2 >= ROBUST)
Bfrac <- matrix(NA_real_, nr, nc, dimnames = list(ROWS$key, cg))
for (r in seq_len(nrow(BS))) {
  i <- match(BS$cls[r], ROWS$key); j <- match(BS$gene[r], cg)
  if (is.na(i) || is.na(j)) { warning(sprintf("bootstrap 결과 중 그림에 없는 조합: %s x %s", BS$gene[r], BS$cls[r])); next }
  Bfrac[i, j] <- BS$frac_z_gt2[r]
}
## 구획 편중 칸
Sk <- matrix(FALSE, nr, nc, dimnames = list(ROWS$key, cg))
for (r in seq_len(nrow(SKEW))) {
  i <- match(SKEW$key[r], ROWS$key); j <- match(SKEW$gene[r], cg)
  if (is.na(i) || is.na(j)) stop("SKEW 목록에 그림에 없는 조합이 있습니다", call. = FALSE)
  Sk[i, j] <- TRUE
}

## ---------------- 칸 스타일 ----------------
fmt_det <- function(d) if (!is.finite(d)) "" else if (d < 0.1) "<0.1" else if (d < 10) sprintf("%.1f", d) else sprintf("%.0f", d)
col_of <- function(z) {
  zz <- max(min(z, ZMAX), ZMIN)
  rgbm <- if (zz >= 0) colorRamp(c("white", "#B2182B"))(zz / ZMAX) else colorRamp(c("white", "#2166AC"))(zz / ZMIN)
  list(fill = rgb(rgbm[1], rgbm[2], rgbm[3], maxColorValue = 255),
       txt = if (abs(zz / (if (zz >= 0) ZMAX else ZMIN)) > 0.55) "white" else "black")
}
DET_ONLY <- "KERAT"   # z를 계산하지 않고 pooled 검출률만 보여주는 행
cell_style <- function(key, z, d) {
  if (!is.finite(z)) {
    if (key %in% DET_ONLY && is.finite(d)) return(list(fill = "grey93", txt = "grey20", lab = fmt_det(d), interp = FALSE))
    return(list(fill = "grey93", txt = "grey45", lab = "n/e", interp = FALSE))
  }
  if (z > 0 && is.finite(d) && d < MIN_DET) return(list(fill = "grey78", txt = "grey25", lab = fmt_det(d), interp = FALSE))
  cc <- col_of(z); cc$lab <- fmt_det(d); cc$interp <- TRUE; cc
}
STY <- vector("list", nr * nc); dim(STY) <- c(nr, nc)
for (i in seq_len(nr)) for (j in seq_len(nc)) STY[[i, j]] <- cell_style(ROWS$key[i], Zm[i, j], Dm[i, j])
interp <- matrix(sapply(STY, function(s) s$interp), nr, nc)
BOLD <- !is.na(Bfrac) & Bfrac >= ROBUST
if (any(BOLD & !interp)) warning("bootstrap 기준을 통과했지만 해석 불가(회색/n/e)인 칸이 있어 테두리를 생략합니다")
BOLD <- BOLD & interp
if (any(Sk & !interp)) warning("구획 편중 표시 대상이 해석 불가(회색/n/e) 칸입니다. SKEW 목록을 확인하세요")
Sk <- Sk & interp

## ---------------- 작도 ----------------
draw_dagger <- function(x, y, col, L = 0.34, lwd = 1.6) {   # 폰트에 의존하지 않도록 선으로 그린 dagger (y: 기호의 중심)
  segments(x, y - L / 2, x, y + L / 2, col = col, lwd = lwd, lend = 1)                       # 세로 막대
  segments(x - L * 0.30, y - L * 0.22, x + L * 0.30, y - L * 0.22, col = col, lwd = lwd, lend = 1)   # 위쪽 가로 막대 (중앙보다 위)
}
XL  <- -3.9                       # 왼쪽 라벨 영역 시작
YB  <- nr + 1.6                   # 컬러바 위치
YL  <- nr + 3.7                   # 범례 첫 줄
DY  <- 0.62                       # 범례 줄 간격
YMAX <- YL + 4 * DY + 0.5
fig_h <- 0.316 * (YMAX + 1.1); fig_w <- 7.2

plot_fig3 <- function() {
  par(mar = c(1, 1, 3.2, 1), xpd = NA)
  plot.new(); plot.window(xlim = c(XL + 0.1, nc + 1.9), ylim = c(YMAX, -1.1))
  text(seq_len(nc), -0.6, cg, font = 2, cex = 0.9)
  text(1:nc, -0.15, c("", "", "", "(positive control)"), cex = 0.55, col = "grey30")
  text(nc + 1.1, -0.6, "blocks", cex = 0.75, font = 2, adj = 0.5)
  text(nc + 1.1, -0.15, "(class present)", cex = 0.55, col = "grey30")
  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      cc <- STY[[i, j]]
      rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, col = cc$fill, border = "white", lwd = 1.5)
      text(j, i, cc$lab, col = cc$txt, cex = 0.8)
    }
    text(0.42, i, ROWS$label[i], adj = 1, cex = 0.85)
    text(nc + 1.1, i, nblk[ROWS$key[i]], cex = 0.75, col = "grey30")
  }
  ## 굵은 테두리와 dagger는 모든 칸을 그린 뒤에 얹음 (이웃 칸이 덮어쓰지 않도록)
  for (i in seq_len(nr)) for (j in seq_len(nc)) {
    if (BOLD[i, j]) rect(j - 0.47, i - 0.47, j + 0.47, i + 0.47, col = NA, border = "black", lwd = 2.2)
    if (Sk[i, j])   draw_dagger(j + 0.31, i - 0.14, col = STY[[i, j]]$txt)
  }
  ## 그룹 구분선, Amplifier 내부 점선, 그룹명
  grp <- ROWS$group
  for (b in which(grp[-1] != grp[-nr])) segments(XL, b + 0.5, nc + 1.6, b + 0.5, col = "grey60", lwd = 0.8)
  sb <- ROWS$sub; amp <- which(grp == "Amplifier")
  for (b in amp[-length(amp)]) if (sb[b] != sb[b + 1]) segments(XL, b + 0.5, nc + 1.6, b + 0.5, col = "grey70", lwd = 0.8, lty = 3)
  for (g in unique(grp)) { ii <- which(grp == g); text(XL, mean(ii), g, adj = 0, font = 2, cex = 0.75, col = "grey20") }
  for (s in setdiff(unique(sb[amp]), "")) { ii <- which(sb == s); text(XL, mean(ii), s, adj = 0, font = 3, cex = 0.55, col = "grey40") }
  ## 컬러바
  xs <- seq(1, nc, length.out = 41); zv <- seq(ZMIN, ZMAX, length.out = 41)
  for (k in seq_along(zv)) rect(xs[k] - 0.05, YB, xs[k] + 0.05 + 0.08, YB + 0.35, col = col_of(zv[k])$fill, border = NA)
  text(xs[1], YB + 0.8, ZMIN, cex = 0.7); text(xs[length(xs)], YB + 0.8, paste0(">=", ZMAX), cex = 0.7)
  text(xs[1] + (0 - ZMIN) / (ZMAX - ZMIN) * (xs[length(xs)] - xs[1]), YB + 0.8, "0", cex = 0.7)
  text(mean(xs), YB + 1.3, "z-enrichment vs expression-matched null genes (fill) | pooled detection, % of cells (text)", cex = 0.65)
  ## 범례
  xsw <- c(XL, XL + 0.4); xt <- XL + 0.5; cx <- 0.62     # 범례는 왼쪽 정렬 (오른쪽 잘림 방지)
  y1 <- YL; y2 <- YL + DY; y3 <- YL + 2 * DY; y4 <- YL + 3 * DY; y5 <- YL + 4 * DY
  rect(xsw[1], y1 - 0.18, xsw[2], y1 + 0.18, col = "grey78", border = "white")
  text(xt, y1, sprintf("z > 0 but pooled detection < %.1f%% (not interpreted)", MIN_DET), adj = 0, cex = cx)
  rect(xsw[1], y2 - 0.18, xsw[2], y2 + 0.18, col = "grey93", border = "white")
  text(xt, y2, sprintf("n/e: not evaluable (class in < %d informative blocks); keratinocyte: pooled detection only", MIN_B), adj = 0, cex = cx)
  rect(xsw[1] + 0.03, y3 - 0.15, xsw[2] - 0.03, y3 + 0.15, col = "white", border = "black", lwd = 2.2)
  text(xt, y3, sprintf("bold outline: z > 2 in >= %.0f%% of 200 collection-level resamplings (%d combinations tested)", 100 * ROBUST, nrow(BS)), adj = 0, cex = cx)
  draw_dagger(mean(xsw), y4, col = "black", L = 0.4)
  text(xt, y4, "positive cells concentrated in one tissue compartment (see legend)", adj = 0, cex = cx)
  segments(xsw[1], y5, xsw[2], y5, col = "grey60", lwd = 1, lty = 3)
  text(xt, y5, "dotted line: effector cells above, myeloid / antigen-presenting cells below, within the Amplifier", adj = 0, cex = cx)
  title(main = sprintf("SCFA receptor positioning in human tissue (CELLxGENE Census, build %s)", CENSUS_BUILD), cex.main = 0.9, line = 1.4)
}

pdf(file.path(SAVE_DIR, "Figure3_final.pdf"), width = fig_w, height = fig_h); plot_fig3(); invisible(dev.off())
png(file.path(SAVE_DIR, "Figure3_final.png"), width = fig_w, height = fig_h, units = "in", res = 600); plot_fig3(); invisible(dev.off())

## ---------------- 원본 수치 CSV ----------------
src <- do.call(rbind, lapply(seq_len(nr), function(i) data.frame(
  row = ROWS$label[i], group = ROWS$group[i], gene = cg, z = round(Zm[i, ], 2), pooled_detection_pct = round(Dm[i, ], 3),
  blocks = nblk[ROWS$key[i]],
  status = ifelse(!is.finite(Zm[i, ]), "n/e", ifelse(interp[i, ], "interpreted", "z>0, detection<0.5%")),
  boot_frac_z_gt2 = Bfrac[i, ], boot_outlined = BOLD[i, ], compartment_flag = Sk[i, ], row.names = NULL)))
write.csv(src, file.path(SAVE_DIR, "Figure3_source_data.csv"), row.names = FALSE)

## ---------------- 점검 출력 ----------------
cat("\n==== Figure 3 저장 완료 ====\n")
cat("  ", file.path(SAVE_DIR, "Figure3_final.pdf"), "\n  ", file.path(SAVE_DIR, "Figure3_final.png"), "\n  ", file.path(SAVE_DIR, "Figure3_source_data.csv"), "\n", sep = "")
cat(sprintf("\n행 %d개 x 열 %d개 | 굵은 테두리 %d칸 | dagger %d칸\n", nr, nc, sum(BOLD), sum(Sk)))
cat(sprintf("keratinocyte 행: 기준=%s, blocks=%d, pooled 검출률(%%) = %s\n", KERAT_SOURCE, nblk["KERAT"], paste(sprintf("%s %.2f", cg, Dm["KERAT", ]), collapse = " | ")))
if (!is.null(KU)) cat(sprintf("  [참고] 필터 전(원고 본문 방식): %d blocks, %s cells, %d collections, HCAR2 %.2f%%\n", KU$blocks, format(KU$cells, big.mark = ","), KU$coll, KU$det["HCAR2"]))
fp <- cl$cls %in% members_of("KERAT")
cat(sprintf("  [참고] 필터 후(그림 기준): %d blocks, %s cells, %d collections, HCAR2 %.2f%%\n", length(unique(cl$block[fp])), format(sum(cl$n_cells[fp]), big.mark = ","),
            length(unique(sub("\r.*$", "", cl$block[fp]))), pool_det(fp)["HCAR2"]))
cat("\n[굵은 테두리 칸]\n"); print(src[src$boot_outlined, c("row", "gene", "z", "pooled_detection_pct", "boot_frac_z_gt2")], row.names = FALSE)
cat("\n[bootstrap을 수행했지만 기준 미달인 칸]\n"); print(src[!is.na(src$boot_frac_z_gt2) & !src$boot_outlined, c("row", "gene", "z", "pooled_detection_pct", "boot_frac_z_gt2")], row.names = FALSE)
if (has_dd) {   # dagger 칸의 양성 세포가 어느 조직에서 오는지 (그림과 같은 블록 풀에서 계산)
  lab2cls <- S$lab2cls
  depth_all$cls <- ifelse(depth_all$cell_type %in% names(lab2cls), unname(lab2cls[depth_all$cell_type]), depth_all$cell_type)
  depth_all$ck <- paste(depth_all$collection_doi, depth_all$tissue, depth_all$cls, sep = "\r")
  dk <- depth_all[depth_all$ck %in% cl$ck, ]
  cat("\n[dagger 칸: 양성 세포의 조직별 비율 (%), 그림과 같은 688-block 풀]\n")
  for (r in seq_len(nrow(SKEW))) {
    rows <- dk[dk$cls == SKEW$key[r], ]
    tt <- detect_all[toupper(detect_all$gene) == SKEW$gene[r] & detect_all$block_key %in% rows$block_key, c("block_key", "n_expressing")]
    m <- merge(rows[, c("block_key", "tissue")], tt, by = "block_key"); a <- sort(tapply(m$n_expressing, m$tissue, sum), decreasing = TRUE)
    cat(sprintf("  %s x %s (양성 %d): %s\n", SKEW$key[r], SKEW$gene[r], sum(a), paste(sprintf("%s %.1f", names(head(a, 3)), 100 * head(a, 3) / sum(a)), collapse = " | ")))
  }
} else cat("\n(depth_all.rds / detect_all.rds가 없어 dagger 칸의 조직 비율 점검은 건너뜀)\n")
cat("\n[참고] z 행렬:\n"); print(round(Zm, 2)); cat("\n[참고] pooled 검출률(%):\n"); print(round(Dm, 3))
invisible(NULL)
