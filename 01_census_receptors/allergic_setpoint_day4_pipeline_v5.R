# ######################################################################
# Allergic set point — CELLxGENE Census 재분석 파이프라인 (Day 4)
# 생성: 2026-10-15 (v5: Figure Treg 행에 FOXP3 조직 기준, 10-g 인체 지배 조직 점검) | Census 빌드 2025-11-08 (schema 2.4.0) | seed 20261013 / 20261014
#
# [사용법]  파일 전체를 한 번에 실행하지 말고 섹션 단위로 실행하세요.
#   - 섹션 2(추출)는 수 시간이 걸립니다. 이미 끝난 조직은 자동으로 건너뜁니다(이어하기).
#   - 세션을 새로 열었다면: 섹션 0 -> 섹션 11(복원)만 실행하면 분석을 이어갈 수 있습니다.
# [결과 폴더]  OUT = ~/allergic_setpoint_day4
#   block__*.rds / batch__*.rds : 조직별 추출 결과     depth_all.rds / detect_all.rds : 인체 합본
#   gene_panel.csv / gene_panel_mouse.csv : 유전자 패널   a2v2_result.rds, enrich_result.rds,
#   bootstrap_result.rds, sensitivity.rds : 분석 결과     Figure3_candidate.pdf/.png : 그림
# [코드 이력]  인체 71개 조직 중 앞 68개는 이전 버전 추출 코드(조직 단위 저장, merge 기반 누적)로,
#   나머지 3개(eye, blood, brain)와 마우스는 이 파일의 섹션 2(배치 저장)로 추출했습니다.
#   두 버전의 집계 로직은 동일하며 출력 구조도 같습니다(합친 뒤 완결성 100% 확인).
#   최종 제출 전 재현성을 위해 인체 전체를 섹션 2로 다시 추출하는 것을 권장합니다.
# ######################################################################

# ======================================================================
# [SECTION 0] 설정
# 결과 폴더, Census 연결
# ======================================================================
## 0-a. 패키지 설치 (최초 1회만. 이미 설치했다면 건너뛰세요)
# install.packages("tiledbsoma", repos = c("https://tiledb-inc.r-universe.dev", "https://cloud.r-project.org"))
# install.packages("cellxgene.census", repos = c("https://chanzuckerberg.r-universe.dev", "https://cloud.r-project.org"))
## 0-b. 설정과 Census 연결 (빌드를 2025-11-08로 고정, 실패 시 stable로 열고 빌드 날짜를 출력)
library(cellxgene.census)
OUT <- normalizePath("~/allergic_setpoint_day4", mustWork = FALSE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
census <- tryCatch(open_soma(census_version = "2025-11-08"),
                   error = function(e) { message("지정 빌드를 열지 못해 stable로 엽니다"); open_soma() })
print(as.data.frame(census$get("census_info")$get("summary")$read()$concat()))   # census_build_date 확인
sc <- as.data.frame(census$get("census_info")$get("summary_cell_counts")$read()$concat())


# ======================================================================
# [SECTION 1] 인체 유전자 패널
# 이미 gene_panel.csv가 있으면 읽기만 함(재생성 금지)
# ======================================================================
if (file.exists(file.path(OUT, "gene_panel.csv"))) {
  panel <- read.csv(file.path(OUT, "gene_panel.csv"), stringsAsFactors = FALSE)
  CORE <- c("FFAR2","FFAR3","HCAR2","FOXP3")
  cat("기존 gene_panel.csv 사용:", nrow(panel), "개 (재생성하지 않음 - 결과 재현성 유지)\n")
} else {
  human <- census$get("census_data")$get("homo_sapiens")
  var <- as.data.frame(human$ms$get("RNA")$var$read()$concat())
  var$det <- var$nnz / var$n_measured_obs
  CORE <- c("FFAR2","FFAR3","HCAR2","FOXP3")
  dup_syms <- unique(var$feature_name[duplicated(var$feature_name)])
  core_df <- var[var$feature_name %in% CORE, c("soma_joinid","feature_id","feature_name","nnz","n_measured_obs","det")]
  r_f3 <- core_df$det[core_df$feature_name == "FFAR3"]
  r_h2 <- core_df$det[core_df$feature_name == "HCAR2"]
  set.seed(20261013)
  pool <- var[!var$feature_name %in% CORE & !var$feature_name %in% dup_syms & var$n_measured_obs > 1e6, ]
  pick <- function(center, n = 100, tol = 0.20) {
    cand <- pool[pool$det >= center*(1-tol) & pool$det <= center*(1+tol), ]
    k <- min(n, nrow(cand)); cand[sample(nrow(cand), k), ]
  }
  null_f3 <- pick(r_f3); null_f3$group <- "null_FFAR3"
  null_h2 <- pick(r_h2); null_h2$group <- "null_HCAR2"
  core_df$group <- "core"
  cols <- c("soma_joinid","feature_id","feature_name","nnz","n_measured_obs","det","group")
  panel <- rbind(core_df[, cols], null_f3[, cols], null_h2[, cols])
  panel <- panel[!duplicated(panel$feature_id), ]
  write.csv(panel, file.path(OUT, "gene_panel.csv"), row.names = FALSE)
}
print(table(panel$group))


# ======================================================================
# [SECTION 2] 추출 (인체/마우스)
# RUN_ORGS로 organism 선택. 수 시간 소요. 이어하기 지원
# ======================================================================
# ============================================================
# 추출 — 배치 저장 버전 (normal, 이어하기 지원)
# 선행: census, sc, OUT, panel(+CORE) / 마우스는 panel_mouse
# ============================================================
DISEASES <- c("normal")
RUN_ORGS <- c("homo_sapiens")      # 인체. 마우스는 c("mus_musculus")로 바꿔 실행 (panel_mouse 필요)
MAX_CELLS_PER_BATCH <- 2e6

ds <- as.data.frame(census$get("census_info")$get("datasets")$read()$concat())
ds <- ds[, c("dataset_id","collection_id","collection_doi","collection_name")]
ds$collection_doi <- ifelse(is.na(ds$collection_doi), "", as.character(ds$collection_doi))
ds$dataset_id <- as.character(ds$dataset_id)

OBS_COLS <- c("soma_joinid","dataset_id","tissue","tissue_general","cell_type",
              "disease","assay","suspension_type","nnz","raw_sum")
BASE <- sprintf("is_primary_data == TRUE & disease %%in%% c('%s')",
                paste(DISEASES, collapse = "','"))

to_mat <- function(x) if (inherits(x,"matrixZeroBasedView")) x$get_one_based_matrix() else x
slug <- function(s) gsub("_+$","", gsub("[^a-z0-9]+","_", tolower(s)))

make_batches <- function(ds_tab, max_cells) {
  u <- aggregate(n ~ collection_doi, data = ds_tab, FUN = sum)
  u <- u[order(u$collection_doi), ]
  u$batch <- cumsum(u$n) %/% max_cells
  ds_tab$batch <- u$batch[match(ds_tab$collection_doi, u$collection_doi)]
  ds_tab
}

depth_of <- function(obs_b, tg, ORG) {
  k <- c("collection_doi","tissue","cell_type")
  d  <- aggregate(cbind(nnz, raw_sum) ~ collection_doi + tissue + cell_type, data = obs_b, FUN = median)
  names(d)[4:5] <- c("median_nnz","median_raw_sum")
  nc <- aggregate(soma_joinid ~ collection_doi + tissue + cell_type, data = obs_b, FUN = length)
  names(nc)[4] <- "n_cells"
  nd <- aggregate(dataset_id ~ collection_doi + tissue + cell_type, data = obs_b,
                  FUN = function(z) length(unique(z)))
  names(nd)[4] <- "n_datasets"
  d <- merge(merge(d, nc, by = k), nd, by = k)
  d$tissue_general <- tg; d$organism <- ORG
  d
}

detect_of <- function(obs_b, m, depth, genes) {
  keys_all <- paste(depth$collection_doi, depth$tissue, depth$cell_type, sep = "\r")
  cntm <- matrix(0, nrow = length(keys_all), ncol = length(genes),
                 dimnames = list(keys_all, genes))
  if (!is.null(m) && prod(dim(m)) > 0) {
    if (!all(rownames(m) %in% as.character(obs_b$soma_joinid))) m <- Matrix::t(m)
    g <- obs_b$key[match(rownames(m), as.character(obs_b$soma_joinid))]
    G <- Matrix::fac2sparse(factor(g))
    cnt <- as.matrix(G %*% (m != 0))
    gi <- intersect(colnames(cnt), genes)
    ri <- match(rownames(cnt), keys_all)
    ok <- !is.na(ri)
    if (length(gi) > 0 && any(ok)) cntm[ri[ok], gi] <- cnt[ok, gi, drop = FALSE]
  }
  n <- nrow(depth)
  data.frame(collection_doi = rep(depth$collection_doi, times = length(genes)),
             tissue         = rep(depth$tissue,         times = length(genes)),
             cell_type      = rep(depth$cell_type,      times = length(genes)),
             gene           = rep(genes, each = n),
             n_expressing   = as.vector(cntm),
             organism       = depth$organism[1],
             stringsAsFactors = FALSE)
}

for (ORG in RUN_ORGS) {
  exp_o <- census$get("census_data")$get(ORG)
  var_o <- as.data.frame(exp_o$ms$get("RNA")$var$read()$concat())

  pn <- if (ORG == "mus_musculus") panel_mouse else panel
  map <- pn[, c("feature_id","feature_name")]
  map <- map[map$feature_id %in% var_o$feature_id, ]
  map <- map[!duplicated(map$feature_id), ]
  GENES_ORG <- map$feature_name
  core_o <- pn$feature_name[pn$group == "core"]
  cat(sprintf("\n### %s : 패널 %d개 중 %d개 매칭 | 핵심 4종: %s\n",
              ORG, nrow(pn), nrow(map),
              paste(intersect(core_o, map$feature_name), collapse = ", ")))
  gene_filter <- paste0("feature_id %in% c('", paste(map$feature_id, collapse = "','"), "')")

  sc_o <- sc[sc$organism == ORG & sc$category == "tissue_general", ]
  TGS <- aggregate(unique_cell_count ~ label, data = sc_o, FUN = sum)
  TGS <- TGS$label[order(TGS$unique_cell_count)]

  for (i in seq_along(TGS)) {
    tg <- TGS[i]
    f_out <- file.path(OUT, paste0("block__", ORG, "__", slug(tg), ".rds"))
    if (file.exists(f_out)) { cat(sprintf("[%s %d/%d] %s : 건너뜀\n", ORG, i, length(TGS), tg)); next }
    t0 <- Sys.time()

    res <- try({
      vf_tg <- sprintf("%s & tissue_general == '%s'", BASE, tg)

      ## 1) dataset_id 한 열만 읽어 조직 구성 파악 (가벼움)
      d0 <- as.data.frame(exp_o$obs$read(value_filter = vf_tg, column_names = "dataset_id")$concat())
      n_total <- nrow(d0)
      if (n_total == 0) {
        saveRDS(list(depth = NULL, detect = NULL), f_out)
        cat(sprintf("[%s %d/%d] %s : 0 cells\n", ORG, i, length(TGS), tg)); next
      }
      dcnt <- as.data.frame(table(as.character(d0$dataset_id)), stringsAsFactors = FALSE)
      names(dcnt) <- c("dataset_id","n")
      rm(d0)
      dcnt <- merge(dcnt, ds[, c("dataset_id","collection_doi")], by = "dataset_id", all.x = TRUE)
      dcnt$collection_doi[is.na(dcnt$collection_doi)] <- ""
      dcnt <- make_batches(dcnt, MAX_CELLS_PER_BATCH)
      bids <- sort(unique(dcnt$batch))

      ## 2) collection(doi) 단위 배치 처리 + 배치별 저장
      parts <- list()
      for (b in bids) {
        f_b <- file.path(OUT, sprintf("batch__%s__%s__%04d.rds", ORG, slug(tg), b))
        if (file.exists(f_b)) {
          parts[[length(parts) + 1]] <- readRDS(f_b)
          cat(sprintf("   배치 %d/%d : 이전 저장분 사용\n", match(b, bids), length(bids))); next
        }
        tb <- Sys.time()
        dids <- dcnt$dataset_id[dcnt$batch == b]
        vf <- sprintf("%s & dataset_id %%in%% c('%s')", vf_tg, paste(dids, collapse = "','"))

        obs_b <- as.data.frame(exp_o$obs$read(value_filter = vf, column_names = OBS_COLS)$concat())
        obs_b$dataset_id <- as.character(obs_b$dataset_id)
        obs_b <- merge(obs_b, ds, by = "dataset_id", all.x = TRUE)
        obs_b$collection_doi[is.na(obs_b$collection_doi)] <- ""
        obs_b$cell_type <- as.character(obs_b$cell_type)
        obs_b$tissue    <- as.character(obs_b$tissue)
        obs_b$key <- paste(obs_b$collection_doi, obs_b$tissue, obs_b$cell_type, sep = "\r")

        dp <- depth_of(obs_b, tg, ORG)

        q <- exp_o$axis_query(
          measurement_name = "RNA",
          obs_query = tiledbsoma::SOMAAxisQuery$new(value_filter = vf),
          var_query = tiledbsoma::SOMAAxisQuery$new(value_filter = gene_filter))
        m <- to_mat(q$to_sparse_matrix("X", "raw",
                     obs_index = "soma_joinid", var_index = "feature_name"))
        rm(q)

        dt <- detect_of(obs_b, m, dp, GENES_ORG)
        part <- list(depth = dp, detect = dt)
        saveRDS(part, f_b)
        parts[[length(parts) + 1]] <- part
        cat(sprintf("   배치 %d/%d : %s cells, %d groups, %.1f분\n", match(b, bids), length(bids),
                    format(nrow(obs_b), big.mark = ","), nrow(dp),
                    as.numeric(difftime(Sys.time(), tb, units = "mins"))))
        rm(list = intersect(c("obs_b","m","dp","dt","part"), ls())); gc()
      }

      ## 3) 배치 합쳐 조직 파일로 저장 (구조는 이전 block__ 파일과 동일)
      depth_t  <- do.call(rbind, lapply(parts, function(p) p$depth))
      detect_t <- do.call(rbind, lapply(parts, function(p) p$detect))
      saveRDS(list(depth = depth_t, detect = detect_t), f_out)
      cat(sprintf("[%s %d/%d] %s : %s cells, %d groups, %.1f분\n", ORG, i, length(TGS), tg,
                  format(n_total, big.mark = ","), nrow(depth_t),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    }, silent = TRUE)

    if (inherits(res, "try-error"))
      cat(sprintf("[%s %d/%d] %s : ERROR → %s", ORG, i, length(TGS), tg, as.character(res)))
    rm(list = intersect(c("obs_b","m","dp","dt","part","parts","depth_t","detect_t","dcnt","d0"), ls())); gc()
  }
}
cat("\n추출 완료\n")


# ======================================================================
# [SECTION 3] 인체 블록 합치기
# depth_all.rds / detect_all.rds 생성
# ======================================================================
# ============================================================
# 스크립트 4 — 블록 파일 합치기 (옛 형식 + 3b 형식 모두 처리)
# ============================================================
fs <- list.files(OUT, pattern = "^block__homo_sapiens__.*\\.rds$", full.names = TRUE)   # 인체만 (마우스 블록은 별도 합치기)
cat("block 파일 수:", length(fs), "\n")
L <- lapply(fs, readRDS)

dcols <- c("organism","tissue_general","collection_doi","tissue","cell_type",
           "n_cells","n_datasets","median_nnz","median_raw_sum")
tcols <- c("organism","collection_doi","tissue","cell_type","gene","n_expressing")

dl <- Filter(Negate(is.null), lapply(L, function(x) x[["depth"]]))
tl <- Filter(Negate(is.null), lapply(L, function(x) x[["detect"]]))
bad_d <- sapply(dl, function(d) !all(dcols %in% names(d)))
bad_t <- sapply(tl, function(d) !all(tcols %in% names(d)))
if (any(bad_d) || any(bad_t))
  stop("필수 열이 빠진 블록이 있습니다 (depth ", sum(bad_d), "개, detect ", sum(bad_t), "개). 이 메시지를 그대로 알려주세요.")

depth_all  <- do.call(rbind, lapply(dl, function(d) d[, dcols]))
detect_all <- do.call(rbind, lapply(tl, function(d) d[, tcols]))
rm(L, dl, tl); gc()

depth_all$block_key  <- paste(depth_all$organism, depth_all$collection_doi, depth_all$tissue, depth_all$cell_type, sep = "\r")
detect_all$block_key <- paste(detect_all$organism, detect_all$collection_doi, detect_all$tissue, detect_all$cell_type, sep = "\r")

saveRDS(depth_all,  file.path(OUT, "depth_all.rds"))
saveRDS(detect_all, file.path(OUT, "detect_all.rds"))
write.csv(depth_all[, dcols], gzfile(file.path(OUT, "depth_all.csv.gz")), row.names = FALSE)

cat("\n===== 요약 =====\n")
cat("depth_all  :", nrow(depth_all),  "행 (= 그룹 수: 블록 x cell_type)\n")
cat("detect_all :", nrow(detect_all), "행\n")
cat("depth 키 중복:", sum(duplicated(depth_all$block_key)), "(0이어야 정상)\n")

cat("\n--- organism별 ---\n")
for (o in unique(depth_all$organism)) {
  d <- depth_all[depth_all$organism == o, ]
  t <- detect_all[detect_all$organism == o, ]
  ng <- length(unique(t$gene))
  cat(sprintf("%s : 그룹 %d | 블록(doi x tissue) %d | collection %d | 유전자 %d | 세포 %s\n",
      o, nrow(d), nrow(unique(d[, c("collection_doi","tissue")])),
      length(unique(d$collection_doi)), ng, format(sum(d$n_cells), big.mark = ",")))
  # 완결성: 모든 그룹이 모든 유전자 행을 갖는가
  expected <- nrow(d) * ng
  cat(sprintf("   detect 행 %d / 기대 %d → 완결성 %.2f%%\n", nrow(t), expected, 100 * nrow(t) / expected))
  miss <- sum(!d$block_key %in% t$block_key)
  cat(sprintf("   detect에 아예 없는 그룹: %d개 (%.2f%%) → 0으로 간주하고 분석 시 채움\n", miss, 100 * miss / nrow(d)))
}

cat("\n--- 핵심 유전자 ---\n")
core_all <- c("FFAR2","FFAR3","HCAR2","FOXP3","Ffar2","Ffar3","Hcar2","Foxp3")
ce <- detect_all[detect_all$gene %in% core_all, ]
print(aggregate(n_expressing ~ organism + gene, data = ce, FUN = sum))
cat("\n저장 위치:", OUT, "\n")


# ======================================================================
# [SECTION 4] A2 v2: depth 교란 판정
# 라벨 통합 + 동점 처리 + Spearman + 주장별 표
# ======================================================================
# ============================================================
# A2 v2 — depth 교란 판정 (라벨 통합 + 동점 처리 + Spearman + 주장별 표)
# 선행: OUT 객체, depth_all.rds / detect_all.rds / gene_panel.csv
# ============================================================
depth_all  <- readRDS(file.path(OUT, "depth_all.rds"))
detect_all <- readRDS(file.path(OUT, "detect_all.rds"))
panel <- read.csv(file.path(OUT, "gene_panel.csv"), stringsAsFactors = FALSE)

MIN_CELLS   <- 100     # (통합 후) cell type당 최소 세포 수
MIN_CLS     <- 3       # 블록당 최소 cell type 수
ILC2_STRICT <- FALSE   # TRUE면 ILC를 group 2 ILC로만 한정 (민감도 분석용)

CT_MAP <- list(
  MAST = c("mast cell"),
  DC = c("dendritic cell","dendritic cell, human","conventional dendritic cell",
         "mature conventional dendritic cell","cycling dendritic cell",
         "myeloid dendritic cell","myeloid dendritic cell, human",
         "CD1c-positive myeloid dendritic cell","CD141-positive myeloid dendritic cell",
         "plasmacytoid dendritic cell","plasmacytoid dendritic cell, human",
         "monocyte-derived dendritic cell","Axl+ dendritic cell, human","liver dendritic cell"),
  ILC = c("innate lymphoid cell","immature innate lymphoid cell","group 1 innate lymphoid cell",
          "group 2 innate lymphoid cell","group 2 innate lymphoid cell, human",
          "group 3 innate lymphoid cell","group 3 innate lymphoid cell, human",
          "NKp44-negative group 3 innate lymphoid cell, human",
          "NKp44-positive group 3 innate lymphoid cell, human",
          "NKp46-positive innate lymphoid cell, human",
          "CD34-negative, CD117-positive innate lymphoid cell, human"),
  Treg = c("regulatory T cell","naive regulatory T cell","memory regulatory T cell",
           "memory CCR4-positive regulatory T cell",
           "CD4-positive, CD25-positive, alpha-beta regulatory T cell",
           "CD4-positive, CD25-positive, CCR4-positive, alpha-beta regulatory T cell"),
  EOS = c("eosinophil"),
  NEUT = c("neutrophil","mature neutrophil"),
  ENTEROCYTE = c("enterocyte","BEST4+ enterocyte","enterocyte of epithelium of large intestine",
                 "enterocyte of epithelium of small intestine",
                 "enterocyte of epithelium proper of duodenum","enterocyte of epithelium proper of ileum",
                 "enterocyte of epithelium proper of jejunum",
                 "enterocyte of epithelium proper of small intestine"))
if (ILC2_STRICT) CT_MAP$ILC <- c("group 2 innate lymphoid cell","group 2 innate lymphoid cell, human")
lab2cls <- setNames(rep(names(CT_MAP), lengths(CT_MAP)), unlist(CT_MAP))

## ---- 1) 그룹 -> 통합 class, class 단위 depth ----
dp <- depth_all[depth_all$organism == "homo_sapiens" & depth_all$collection_doi != "", ]
mp <- unname(lab2cls[dp$cell_type]); dp$cls <- ifelse(is.na(mp), dp$cell_type, mp)
dp$block <- paste(dp$collection_doi, dp$tissue, sep = "\r")
dp$ck    <- paste(dp$block, dp$cls, sep = "\r")
rs_n   <- rowsum(dp$n_cells, dp$ck)
rs_nnz <- rowsum(dp$median_nnz * dp$n_cells, dp$ck)
u  <- !duplicated(dp$ck)
cl <- data.frame(ck = dp$ck[u], block = dp$block[u], cls = dp$cls[u], stringsAsFactors = FALSE)
cl$n_cells <- as.numeric(rs_n[cl$ck, 1])
cl$nnz     <- as.numeric(rs_nnz[cl$ck, 1]) / cl$n_cells        # 세포수 가중평균 depth

cl <- cl[cl$n_cells >= MIN_CELLS, ]
nct <- table(cl$block); cl <- cl[cl$block %in% names(nct)[nct >= MIN_CLS], ]
cl <- cl[order(cl$block, cl$cls), ]
cat(sprintf("필터 후: class 그룹 %d | 블록 %d | 블록당 class 중앙값 %.1f\n",
            nrow(cl), length(unique(cl$block)), median(as.numeric(table(cl$block)))))

bi <- match(cl$block, unique(cl$block)); B <- max(bi)
## depth 1위(동점은 1/k) 및 depth 순위 (Spearman용)
d_mx <- ave(cl$nnz, bi, FUN = max); d_top <- cl$nnz == d_mx
d_k  <- ave(as.numeric(d_top), bi, FUN = sum); cl$wd <- d_top / d_k
ry <- ave(cl$nnz, bi, FUN = rank); cy <- ry - ave(ry, bi, FUN = mean)
deny <- as.numeric(rowsum(cy^2, bi))

## ---- 2) 유전자 x class 검출률 행렬 ----
tt <- detect_all[detect_all$organism == "homo_sapiens", c("block_key","gene","n_expressing")]
gk <- dp$ck[match(tt$block_key, dp$block_key)]
tt <- tt[!is.na(gk), ]; gk <- gk[!is.na(gk)]
ok <- gk %in% cl$ck; tt <- tt[ok, ]; gk <- gk[ok]
rs <- rowsum(tt$n_expressing, paste(gk, tt$gene, sep = "\r"))
rn <- rownames(rs)
g_ck   <- sub("\r[^\r]*$", "", rn); g_gene <- sub("^.*\r", "", rn)
genes <- sort(unique(g_gene))
F <- matrix(0, nrow(cl), length(genes), dimnames = list(NULL, genes))
F[cbind(match(g_ck, cl$ck), match(g_gene, genes))] <- as.numeric(rs[, 1]) / cl$n_cells[match(g_ck, cl$ck)]
rm(tt, rs, gk); gc()

## ---- 3) 유전자별 지표 ----
CLS_SET <- c("MAST","DC","ILC","Treg","EOS","NEUT","ENTEROCYTE")
has <- lapply(CLS_SET, function(x) cl$cls == x); names(has) <- CLS_SET
blk_first <- match(seq_len(B), bi)
metr <- vector("list", length(genes)); rate <- matrix(NA_real_, length(genes), length(CLS_SET),
                                                     dimnames = list(genes, CLS_SET))
for (j in seq_along(genes)) {
  f  <- F[, j]
  mx <- ave(f, bi, FUN = max); inf_row <- mx > 0
  is_top <- (f == mx) & inf_row
  k  <- ave(as.numeric(is_top), bi, FUN = sum)
  wg <- ifelse(k > 0, is_top / k, 0)
  binf <- mx[blk_first] > 0; n_inf <- sum(binf)
  conc <- if (n_inf > 0) sum(wg * cl$wd) / n_inf else NA
  rx <- ave(f, bi, FUN = rank); cx <- rx - ave(rx, bi, FUN = mean)
  rho <- as.numeric(rowsum(cx * cy, bi)) / sqrt(as.numeric(rowsum(cx^2, bi)) * deny)
  rho_m <- mean(rho[binf & is.finite(rho)])
  tie_rate <- if (n_inf > 0) mean((tapply(is_top, bi, sum)[binf]) > 1) else NA
  metr[[j]] <- data.frame(gene = genes[j], n_inf_blocks = n_inf, depth_concordance = conc,
                          spearman_depth = rho_m, tie_rate = tie_rate)
  for (x in CLS_SET) {
    nb <- sum(has[[x]] & binf[bi])
    rate[j, x] <- if (nb > 0) sum(wg[has[[x]] & binf[bi]]) / nb else NA
  }
}
res <- do.call(rbind, metr)
res <- merge(res, panel[, c("feature_name","group","det")], by.x = "gene", by.y = "feature_name", all.x = TRUE)

## ---- 4) 출력 ----
cat("\n===== 핵심 4종 (depth와의 관계) =====\n")
core <- res[res$group %in% "core", c("gene","n_inf_blocks","depth_concordance","spearman_depth","tie_rate")]
print(format(core[order(core$gene), ], digits = 3), row.names = FALSE)

cat("\n===== null 세트 분포 =====\n")
for (grp in c("null_FFAR3","null_HCAR2")) {
  x <- res[res$group %in% grp, ]
  cat(sprintf("%s (n=%d)\n  depth 일치율  : 중앙값 %.3f [5-95%%: %.3f–%.3f]\n  Spearman(depth): 중앙값 %.3f [5-95%%: %.3f–%.3f]\n  동점 블록 비율 : 중앙값 %.3f\n",
      grp, nrow(x), median(x$depth_concordance, na.rm=TRUE), quantile(x$depth_concordance,.05,na.rm=TRUE), quantile(x$depth_concordance,.95,na.rm=TRUE),
      median(x$spearman_depth, na.rm=TRUE), quantile(x$spearman_depth,.05,na.rm=TRUE), quantile(x$spearman_depth,.95,na.rm=TRUE),
      median(x$tie_rate, na.rm=TRUE)))
}

cat("\n===== 주장별 표: 그 class가 해당 유전자 1위인 비율 vs depth 1위인 비율 vs null =====\n")
claims <- data.frame(gene = c("FFAR3","HCAR2","FOXP3","FFAR2","FFAR2"),
                     cls  = c("MAST","DC","Treg","ILC","DC"),
                     null = c("null_FFAR3","null_HCAR2","null_HCAR2","null_HCAR2","null_HCAR2"),
                     stringsAsFactors = FALSE)
out <- do.call(rbind, lapply(seq_len(nrow(claims)), function(i) {
  g <- claims$gene[i]; x <- claims$cls[i]
  nulls <- res$gene[res$group %in% claims$null[i]]
  nv <- rate[nulls, x]; nv <- nv[is.finite(nv)]
  obs <- rate[g, x]
  nb_x <- length(unique(cl$block[cl$cls == x]))
  dep_rate <- sum(cl$wd[cl$cls == x]) / nb_x            # 그 class가 있는 블록 중 depth 1위인 비율
  nz <- function(v) unname(as.numeric(v))
  data.frame(gene = g, cls = x, blocks_with_cls = nb_x, gene_top_rate = nz(obs), depth_top_rate = nz(dep_rate),
             null_median = if (length(nv)) nz(median(nv)) else NA_real_,
             null_p95 = if (length(nv)) nz(quantile(nv, .95)) else NA_real_,
             p_emp = if (length(nv) && is.finite(obs)) (1 + sum(nv >= obs)) / (1 + length(nv)) else NA_real_,
             stringsAsFactors = FALSE)
}))
print(format(out, digits = 3), row.names = FALSE)
cat("\n해석: gene_top_rate가 depth_top_rate와 null 상위 5%를 모두 넘어야 'depth·검출률만으로는 설명 안 됨'.\n")
saveRDS(list(res = res, rate = rate, claims = out, cl = cl), file.path(OUT, "a2v2_result.rds"))


# ======================================================================
# [SECTION 5] 민감도 분석 + 실제 1위 cell type
# a2v2 직후 세션에서 실행
# ======================================================================
# ============================================================
# 민감도 분석 + 실제 1위 cell type 탐색
# 선행: a2v2 실행 후의 R 세션 (F, cl, bi, blk_first 객체 필요) / OUT
# ============================================================

## ---------- (A) 실제 1위 cell type: HCAR2, FFAR3, FFAR2, FOXP3 ----------
top_share <- function(g, min_blocks = 20) {
  f  <- F[, g]
  mx <- ave(f, bi, FUN = max); is_top <- (f == mx) & (mx > 0)
  k  <- ave(as.numeric(is_top), bi, FUN = sum); wg <- ifelse(k > 0, is_top / k, 0)
  binf <- mx[blk_first] > 0
  nb   <- tapply(binf[bi], cl$cls, sum)
  tw   <- tapply(wg, cl$cls, sum)
  tab  <- data.frame(cls = names(tw), n_blocks = as.numeric(nb[names(tw)]), top_w = as.numeric(tw), stringsAsFactors = FALSE)
  tab$rate <- tab$top_w / tab$n_blocks
  tab <- tab[tab$n_blocks >= min_blocks, ]
  tab <- tab[order(-tab$rate), ]
  head(tab, 8)
}
for (g in c("HCAR2","FFAR3","FFAR2","FOXP3")) {
  cat(sprintf("\n--- %s: 1위 비율 상위 class (그 class가 있는 블록 20개 이상) ---\n", g))
  print(format(top_share(g), digits = 3), row.names = FALSE)
}

## ---------- (B) 민감도 분석: 정의를 바꿔도 결론이 유지되는가 ----------
run_variant <- function(harmonize = TRUE, block_col = "tissue", min_cells = 100, min_cls = 3) {
  dpv <- depth_all[depth_all$organism == "homo_sapiens" & depth_all$collection_doi != "", ]
  if (harmonize) {
    mp <- unname(lab2cls[dpv$cell_type]); dpv$cls <- ifelse(is.na(mp), dpv$cell_type, mp)
    CL <- c(MAST = "MAST", DC = "DC", Treg = "Treg", ILC = "ILC")
  } else {                                              # Day 1 방식 가정: 라벨 그대로, ILC만 통합
    ilc <- CT_MAP$ILC; dpv$cls <- ifelse(dpv$cell_type %in% ilc, "ILC", dpv$cell_type)
    CL <- c(MAST = "mast cell", DC = "dendritic cell", Treg = "regulatory T cell", ILC = "ILC")
  }
  dpv$block <- paste(dpv$collection_doi, dpv[[block_col]], sep = "\r")
  dpv$ck    <- paste(dpv$block, dpv$cls, sep = "\r")
  rn <- rowsum(dpv$n_cells, dpv$ck); rz <- rowsum(dpv$median_nnz * dpv$n_cells, dpv$ck)
  u <- !duplicated(dpv$ck)
  c2 <- data.frame(ck = dpv$ck[u], block = dpv$block[u], cls = dpv$cls[u], stringsAsFactors = FALSE)
  c2$n_cells <- as.numeric(rn[c2$ck, 1]); c2$nnz <- as.numeric(rz[c2$ck, 1]) / c2$n_cells
  c2 <- c2[c2$n_cells >= min_cells, ]
  nc <- table(c2$block); c2 <- c2[c2$block %in% names(nc)[nc >= min_cls], ]
  c2 <- c2[order(c2$block, c2$cls), ]
  b2 <- match(c2$block, unique(c2$block)); B2 <- max(b2); first2 <- match(seq_len(B2), b2)
  dm <- ave(c2$nnz, b2, FUN = max); dt <- c2$nnz == dm
  c2$wd <- dt / ave(as.numeric(dt), b2, FUN = sum)

  tt <- detect_all[detect_all$organism == "homo_sapiens", c("block_key","gene","n_expressing")]
  gk <- dpv$ck[match(tt$block_key, dpv$block_key)]
  keep <- !is.na(gk) & gk %in% c2$ck; tt <- tt[keep, ]; gk <- gk[keep]
  rs <- rowsum(tt$n_expressing, paste(gk, tt$gene, sep = "\r")); rn2 <- rownames(rs)
  g_ck <- sub("\r[^\r]*$", "", rn2); g_gene <- sub("^.*\r", "", rn2)
  gn <- sort(unique(g_gene))
  F2 <- matrix(0, nrow(c2), length(gn), dimnames = list(NULL, gn))
  F2[cbind(match(g_ck, c2$ck), match(g_gene, gn))] <- as.numeric(rs[, 1]) / c2$n_cells[match(g_ck, c2$ck)]

  rate_of <- function(j, x) {
    f <- F2[, j]; mx <- ave(f, b2, FUN = max); it <- (f == mx) & (mx > 0)
    wg <- ifelse(ave(as.numeric(it), b2, FUN = sum) > 0, it / ave(as.numeric(it), b2, FUN = sum), 0)
    binf <- mx[first2] > 0; sel <- (c2$cls == x) & binf[b2]
    nb <- sum(sel); if (nb > 0) sum(wg[sel]) / nb else NA_real_
  }
  claims <- data.frame(gene = c("FFAR3","HCAR2","FOXP3","FFAR2"), key = c("MAST","DC","Treg","ILC"),
                       null = c("null_FFAR3","null_HCAR2","null_HCAR2","null_HCAR2"), stringsAsFactors = FALSE)
  do.call(rbind, lapply(seq_len(nrow(claims)), function(i) {
    x <- CL[[claims$key[i]]]
    nulls <- panel$feature_name[panel$group == claims$null[i]]; nulls <- nulls[nulls %in% gn]
    nv <- vapply(nulls, function(g) rate_of(match(g, gn), x), 0); nv <- nv[is.finite(nv)]
    obs <- rate_of(match(claims$gene[i], gn), x)
    nbx <- length(unique(c2$block[c2$cls == x]))
    data.frame(gene = claims$gene[i], cls = x, n_blocks = nbx, gene_top_rate = obs,
               null_median = if (length(nv)) median(nv) else NA_real_,
               p_emp = if (length(nv) && is.finite(obs)) (1 + sum(nv >= obs)) / (1 + length(nv)) else NA_real_,
               stringsAsFactors = FALSE, row.names = NULL)
  }))
}
variants <- list(
  list(name = "base(harmonized,tissue,min100)",         harmonize = TRUE,  block_col = "tissue",         min_cells = 100),
  list(name = "no label harmonization",               harmonize = FALSE, block_col = "tissue",         min_cells = 100),
  list(name = "block=tissue_general",           harmonize = TRUE,  block_col = "tissue_general", min_cells = 100),
  list(name = "no harmonization+tissue_general",     harmonize = FALSE, block_col = "tissue_general", min_cells = 100),
  list(name = "min cells 50",                   harmonize = TRUE,  block_col = "tissue",         min_cells = 50),
  list(name = "min cells 200",                  harmonize = TRUE,  block_col = "tissue",         min_cells = 200))
sens <- do.call(rbind, lapply(variants, function(v) {
  r <- run_variant(v$harmonize, v$block_col, v$min_cells); cbind(variant = v$name, r, stringsAsFactors = FALSE)
}))
cat("\n===== 민감도 분석 =====\n")
print(format(sens, digits = 3), row.names = FALSE)
saveRDS(sens, file.path(OUT, "sensitivity.rds"))


# ======================================================================
# [SECTION 6] class 전체 enrichment + 검출률 표
# a2v2 직후 세션에서 실행
# ======================================================================
# ============================================================
# 모든 class 대상 enrichment (class를 미리 고르지 않음) + 검출률 표
# 선행: a2v2 실행 직후의 R 세션 (F, cl, bi, blk_first, genes, panel 필요)
# ============================================================
MIN_B <- 20                                    # 그 class가 있는 (정보 있는) 블록 최소 수
all_cls <- sort(unique(cl$cls))
Rm <- matrix(NA_real_, length(genes), length(all_cls), dimnames = list(genes, all_cls))
NB <- Rm
for (j in seq_along(genes)) {
  f  <- F[, j]; mx <- ave(f, bi, FUN = max); it <- (f == mx) & (mx > 0)
  k  <- ave(as.numeric(it), bi, FUN = sum); wg <- ifelse(k > 0, it / k, 0)
  binf <- mx[blk_first] > 0
  nb <- tapply(binf[bi], cl$cls, sum); tw <- tapply(wg, cl$cls, sum)
  nbv <- as.numeric(nb[all_cls]); twv <- as.numeric(tw[all_cls])
  NB[j, ] <- nbv
  Rm[j, ] <- ifelse(nbv > 0, twv / nbv, NA_real_)
}
enrich_one <- function(g, null_grp, top_n = 12) {
  nulls <- panel$feature_name[panel$group == null_grp]; nulls <- nulls[nulls %in% genes]
  rows <- lapply(all_cls, function(x) {
    if (!is.finite(NB[g, x]) || NB[g, x] < MIN_B) return(NULL)
    nv <- Rm[nulls, x]; nv <- nv[is.finite(nv) & NB[nulls, x] >= 10]
    if (length(nv) < 30) return(NULL)
    obs <- Rm[g, x]; sdv <- sd(nv)
    data.frame(cls = x, n_blocks = NB[g, x], top_rate = obs, null_median = median(nv),
               ratio = obs / max(median(nv), 1e-3),
               z = if (sdv > 0) (obs - mean(nv)) / sdv else NA_real_,
               p_emp = (1 + sum(nv >= obs)) / (1 + length(nv)), stringsAsFactors = FALSE)
  })
  d <- do.call(rbind, rows); d <- d[order(-d$z), ]
  list(top = head(d, top_n), all = d)
}
specs <- list(FFAR2 = "null_HCAR2", FFAR3 = "null_FFAR3", HCAR2 = "null_HCAR2", FOXP3 = "null_HCAR2")
EN <- lapply(names(specs), function(g) enrich_one(g, specs[[g]])); names(EN) <- names(specs)
for (g in names(EN)) {
  cat(sprintf("\n--- %s: null 대비 enrichment 상위 class (z 기준, n_blocks>=%d, null=%s) ---\n", g, MIN_B, specs[[g]]))
  print(format(EN[[g]]$top, digits = 3), row.names = FALSE)
}
cat("\n--- Treg class에서의 수용체 (Brake에 수용체 우위가 있는가) ---\n")
trg <- do.call(rbind, lapply(c("FFAR2","FFAR3","HCAR2"), function(g) {
  a <- EN[[g]]$all; r <- a[a$cls == "Treg", ]
  if (nrow(r) == 0) return(data.frame(gene = g, note = "Treg 조건 미충족(블록 또는 null 부족)"))
  cbind(gene = g, r[, c("n_blocks","top_rate","null_median","z","p_emp")])
}))
print(format(trg, digits = 3), row.names = FALSE)

cat("\n--- 검출률(%) : class별 블록 중앙값 / 세포수 가중 pooled ---\n")
show <- c("MAST","DC","ILC","Treg","NEUT","EOS","macrophage","monocyte","classical monocyte",
          "non-classical monocyte","microglial cell","adipocyte","oligodendrocyte","basal cell")
cg <- c("FFAR2","FFAR3","HCAR2","FOXP3")
det_tab <- do.call(rbind, lapply(show, function(x) {
  s <- cl$cls == x; if (sum(s) < MIN_B) return(NULL)
  m <- sapply(cg, function(g) 100 * median(F[s, g])); w <- cl$n_cells[s]
  p <- sapply(cg, function(g) 100 * sum(F[s, g] * w) / sum(w))
  data.frame(cls = x, n_blocks = sum(s), t(setNames(round(m, 3), paste0(cg, "_med"))),
             t(setNames(round(p, 3), paste0(cg, "_pool"))), row.names = NULL)
}))
print(det_tab, row.names = FALSE)
saveRDS(list(EN = EN, det_tab = det_tab, Rm = Rm, NB = NB), file.path(OUT, "enrich_result.rds"))


# ======================================================================
# [SECTION 7] A3: collection 단위 bootstrap
# a2v2 직후 세션에서 실행 (약 6분)
# ======================================================================
# ============================================================
# A3 — collection 단위 bootstrap (블록 비독립성 보정)
# 선행: a2v2 실행 직후의 R 세션 (F, cl, bi, genes, panel 필요)
# ============================================================
NBOOT <- 200                 # 반복 수 (실제 규모에서 약 수 분)
MIN_B <- 20
set.seed(20261014)
all_cls <- sort(unique(cl$cls))
coll <- sub("\r.*$", "", cl$block)                      # 각 행의 collection (doi)
rows_by <- split(seq_len(nrow(cl)), coll)
coll_ids <- names(rows_by)
cat(sprintf("collection %d개, 블록 %d개, class 그룹 %d개\n", length(coll_ids), length(unique(cl$block)), nrow(cl)))

## 한 표본(행 인덱스 idx, 블록 id vector b)에서 모든 유전자 x class 의 1위 비율(R)과 정보블록수(NB)
calc_RN <- function(Fm, cls_v, b) {
  B <- max(b); first <- match(seq_len(B), b)
  R <- matrix(NA_real_, ncol(Fm), length(all_cls), dimnames = list(colnames(Fm), all_cls)); N <- R
  for (j in seq_len(ncol(Fm))) {
    f  <- Fm[, j]; mx <- ave(f, b, FUN = max); it <- (f == mx) & (mx > 0)
    k  <- ave(as.numeric(it), b, FUN = sum); wg <- ifelse(k > 0, it / k, 0)
    binf <- mx[first] > 0
    nb <- tapply(binf[b], cls_v, sum); tw <- tapply(wg, cls_v, sum)
    nbv <- as.numeric(nb[all_cls]); twv <- as.numeric(tw[all_cls])
    N[j, ] <- nbv; R[j, ] <- ifelse(nbv > 0, twv / nbv, NA_real_)
  }
  list(R = R, N = N)
}
claim_stat <- function(RN, g, x, null_grp) {
  nb <- RN$N[g, x]
  if (!is.finite(nb) || nb < MIN_B) return(c(rate = NA, z = NA))
  nulls <- panel$feature_name[panel$group == null_grp]; nulls <- nulls[nulls %in% rownames(RN$R)]
  nv <- RN$R[nulls, x]; nv <- nv[is.finite(nv) & RN$N[nulls, x] >= 10]
  if (length(nv) < 30 || sd(nv) == 0) return(c(rate = RN$R[g, x], z = NA))
  c(rate = RN$R[g, x], z = (RN$R[g, x] - mean(nv)) / sd(nv))
}

claims <- data.frame(
  gene = c("FOXP3","FFAR3","FFAR3","HCAR2","HCAR2","HCAR2","HCAR2","FFAR2","FFAR2","FFAR2","FFAR2","FFAR3","HCAR2","FFAR3"),
  cls  = c("Treg","MAST","non-classical monocyte","DC","macrophage","monocyte","NEUT","NEUT","non-classical monocyte","macrophage","Treg","Treg","Treg","macrophage"),
  stringsAsFactors = FALSE)
claims$null <- ifelse(claims$gene == "FFAR3", "null_FFAR3", "null_HCAR2")
claims <- claims[claims$cls %in% all_cls, ]

## ---- 전체 데이터 기준값 ----
RN0 <- calc_RN(F, cl$cls, bi)
obs <- t(sapply(seq_len(nrow(claims)), function(i) claim_stat(RN0, claims$gene[i], claims$cls[i], claims$null[i])))

## ---- bootstrap ----
RATE <- matrix(NA_real_, NBOOT, nrow(claims)); Z <- RATE
t0 <- Sys.time()
for (r in seq_len(NBOOT)) {
  cs  <- sample(coll_ids, length(coll_ids), replace = TRUE)
  rb  <- rows_by[cs]
  idx <- unlist(rb, use.names = FALSE)
  copy <- rep(seq_along(cs), lengths(rb))
  key <- paste(copy, bi[idx], sep = "_")
  b   <- match(key, unique(key))
  RNb <- calc_RN(F[idx, , drop = FALSE], cl$cls[idx], b)
  for (i in seq_len(nrow(claims))) {
    s <- claim_stat(RNb, claims$gene[i], claims$cls[i], claims$null[i])
    RATE[r, i] <- s["rate"]; Z[r, i] <- s["z"]
  }
  if (r %% 20 == 0) cat(sprintf("  bootstrap %d/%d (%.1f분 경과)\n", r, NBOOT, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
q <- function(v, p) unname(quantile(v, p, na.rm = TRUE))
out <- data.frame(claims[, c("gene","cls")],
  n_valid = colSums(is.finite(Z)),
  top_rate = round(obs[, "rate"], 3), rate_CI_lo = round(apply(RATE, 2, q, .025), 3), rate_CI_hi = round(apply(RATE, 2, q, .975), 3),
  z_obs = round(obs[, "z"], 2), z_boot_median = round(apply(Z, 2, q, .5), 2),
  frac_z_gt2 = round(colMeans(Z > 2, na.rm = TRUE), 3), row.names = NULL)
cat("\n===== collection 단위 bootstrap (rate는 95% CI) =====\n")
print(out, row.names = FALSE)
cat("\n읽는 법:\n")
cat(" - top_rate의 95% CI(rate_CI)가 핵심 불확실성 지표입니다.\n")
cat(" - frac_z_gt2: 복원추출 표본 중 null 대비 z>2가 유지된 비율. 0.9 이상이면 collection 구성에 강건.\n")
cat(" - z_boot_median은 z_obs보다 작게 나오는 것이 정상입니다(복원추출 표본에서는 null 유전자 간 분산이 커져 z가 보수적).\n")
saveRDS(list(out = out, RATE = RATE, Z = Z, claims = claims), file.path(OUT, "bootstrap_result.rds"))


# ======================================================================
# [SECTION 8] Figure 3 히트맵
# EN, F, cl, all_cls 필요
# ======================================================================
# ============================================================
# Figure 3 후보: class x 수용체 히트맵 (z-enrichment + pooled 검출률)
# 선행: enrichment 실행 후 R 세션 (EN, F, cl, all_cls 필요) / OUT
# ============================================================
ORDER <- c("ENTEROCYTE","intestine goblet cell","basal cell",                    # Gate (epithelium)
           "MAST","ILC","NEUT",                                                  # Amplifier
           "classical monocyte","non-classical monocyte","monocyte","macrophage","DC",  # myeloid / APC
           "Treg",                                                               # Brake
           "adipocyte","microglial cell","oligodendrocyte")                      # reference / caution
GROUP <- c(rep("Gate", 3), rep("Amplifier", 3), rep("Myeloid / APC", 5), "Brake", rep("Other", 3))
LABEL <- c(ENTEROCYTE = "enterocyte", MAST = "mast cell", ILC = "ILC (pooled)", NEUT = "neutrophil",
           DC = "dendritic cell", Treg = "regulatory T cell")
cg <- c("FFAR2","FFAR3","HCAR2","FOXP3")
keep <- ORDER %in% all_cls
cat("그림에 포함:", paste(ORDER[keep], collapse = ", "), "\n")
if (any(!keep)) cat("데이터에 없어 제외:", paste(ORDER[!keep], collapse = ", "), "\n")
cls_show <- ORDER[keep]; grp_show <- GROUP[keep]

Zm <- sapply(cg, function(g) { a <- EN[[g]]$all
                               if (is.null(a)) rep(NA_real_, length(cls_show)) else a$z[match(cls_show, a$cls)] })
Dm <- sapply(cg, function(g) sapply(cls_show, function(x) { s <- cl$cls == x
                               100 * sum(F[s, g] * cl$n_cells[s]) / sum(cl$n_cells[s]) }))
Zm <- matrix(Zm, nrow = length(cls_show), dimnames = list(cls_show, cg))
Dm <- matrix(Dm, nrow = length(cls_show), dimnames = list(cls_show, cg))
## Treg 행의 pooled 검출률은 조직 단위 FOXP3 검출률 5% 이상인 조직만 사용 (FOXP3 0%인 주석 오염 그룹 제외). z 계산에는 영향 없음(FOXP3 양성 대조에는 필터를 쓰지 않는 쪽이 보수적)
TREG_FOXP3_MIN <- 5
if ("Treg" %in% cls_show && "FOXP3" %in% colnames(F)) {
  s_tr <- cl$cls == "Treg"; tis_tr <- sub("^.*\r", "", cl$block[s_tr]); w_tr <- cl$n_cells[s_tr]
  fo_tr <- tapply(F[s_tr, "FOXP3"] * w_tr, tis_tr, sum) / tapply(w_tr, tis_tr, sum) * 100
  ok_tr <- tis_tr %in% names(fo_tr)[fo_tr >= TREG_FOXP3_MIN]
  if (any(ok_tr)) Dm["Treg", ] <- sapply(cg, function(g) 100 * sum(F[s_tr, g][ok_tr] * w_tr[ok_tr]) / sum(w_tr[ok_tr]))
}
nblk <- as.integer(table(cl$cls)[cls_show])

ZMAX <- 12; ZMIN <- -3
MIN_DET <- 0.5      # 양의 enrichment를 해석하려면 pooled 검출률(%)이 이 값 이상이어야 함 (Methods에 같은 값을 명시)
SHOW_DET_NE <- FALSE   # 평가 불가(n/e) 칸에도 pooled 검출률을 회색 숫자로 보여줄지 (인체 FALSE, 마우스 TRUE)
fmt_det <- function(d) if (!is.finite(d)) "" else if (d < 0.1) "<0.1" else if (d < 10) sprintf("%.1f", d) else sprintf("%.0f", d)
col_of <- function(z) {
  if (!is.finite(z)) return(list(fill = "grey90", txt = "grey40"))
  zz <- max(min(z, ZMAX), ZMIN)
  rgbm <- if (zz >= 0) colorRamp(c("white", "#B2182B"))(zz / ZMAX) else colorRamp(c("white", "#2166AC"))(zz / ZMIN)
  list(fill = rgb(rgbm[1], rgbm[2], rgbm[3], maxColorValue = 255), txt = if (abs(zz / (if (zz >= 0) ZMAX else ZMIN)) > 0.55) "white" else "black")
}
cell_style <- function(z, d) {
  if (!is.finite(z)) return(list(fill = "grey93", txt = "grey45", lab = if (SHOW_DET_NE && is.finite(d)) fmt_det(d) else "n/e"))
  if (z > 0 && is.finite(d) && d < MIN_DET) return(list(fill = "grey78", txt = "grey25", lab = fmt_det(d)))
  cc <- col_of(z); cc$lab <- fmt_det(d); cc
}

plot_fig3 <- function() {
  nr <- length(cls_show); nc <- length(cg)
  par(mar = c(1, 1, 3.2, 1), xpd = NA)
  plot.new(); plot.window(xlim = c(-3.9, nc + 1.9), ylim = c(nr + 4.8, -1.1))
  text(seq_len(nc), -0.6, cg, font = 2, cex = 0.9)
  text(1:nc, -0.15, c("", "", "", "(positive control)"), cex = 0.55, col = "grey30")
  text(nc + 1.1, -0.6, "blocks", cex = 0.75, font = 2, adj = 0.5)
  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      cc <- cell_style(Zm[i, j], Dm[i, j])
      rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, col = cc$fill, border = "white", lwd = 1.5)
      text(j, i, cc$lab, col = cc$txt, cex = 0.8)
    }
    nm <- if (cls_show[i] %in% names(LABEL)) LABEL[[cls_show[i]]] else cls_show[i]
    text(0.42, i, nm, adj = 1, cex = 0.85)
    text(nc + 1.1, i, nblk[i], cex = 0.75, col = "grey30")
  }
  ## 그룹 구분선과 그룹명
  bnd <- which(grp_show[-1] != grp_show[-length(grp_show)])
  for (b in bnd) segments(-3.8, b + 0.5, nc + 1.6, b + 0.5, col = "grey60", lwd = 0.8)
  for (g in unique(grp_show)) { ii <- which(grp_show == g); text(-3.8, mean(ii), g, adj = 0, font = 2, cex = 0.75, col = "grey20", srt = 0) }
  ## 컬러바
  yb <- nr + 1.6; xs <- seq(1, nc, length.out = 41); zv <- seq(ZMIN, ZMAX, length.out = 41)
  for (k in seq_along(zv)) rect(xs[k] - 0.05, yb, xs[k] + 0.05 + 0.08, yb + 0.35, col = col_of(zv[k])$fill, border = NA)
  text(xs[1], yb + 0.8, ZMIN, cex = 0.7); text(xs[length(xs)], yb + 0.8, paste0(">=", ZMAX), cex = 0.7)
  text(xs[1] + (0 - ZMIN) / (ZMAX - ZMIN) * (xs[length(xs)] - xs[1]), yb + 0.8, "0", cex = 0.7)
  text(mean(xs), yb + 1.3, "z-enrichment vs expression-matched null genes (fill) | pooled detection, % of cells (text)", cex = 0.65)
  yl <- nr + 3.6
  rect(0.55, yl - 0.18, 0.95, yl + 0.18, col = "grey78", border = "white"); text(1.05, yl, sprintf("z > 0 but pooled detection < %.1f%% (not interpreted)", MIN_DET), adj = 0, cex = 0.62)
  rect(0.55, yl + 0.5, 0.95, yl + 0.86, col = "grey93", border = "white"); text(1.05, yl + 0.68, if (SHOW_DET_NE) "grey: enrichment n/e (<20 blocks); number = pooled detection" else "n/e: not evaluable (class in < 20 informative blocks)", adj = 0, cex = 0.62)
  title(main = "SCFA receptor positioning in human tissue (CELLxGENE Census)", cex.main = 0.95, line = 1.4)
}
pdf(file.path(OUT, "Figure3_candidate.pdf"), width = 7.2, height = 6.6); plot_fig3(); invisible(dev.off())
png(file.path(OUT, "Figure3_candidate.png"), width = 7.2, height = 6.6, units = "in", res = 200); plot_fig3(); invisible(dev.off())
cat("저장:", file.path(OUT, "Figure3_candidate.pdf"), "및 .png\n")
cat("\n[참고] z 행렬:\n"); print(round(Zm, 2)); cat("\n[참고] pooled 검출률(%):\n"); print(round(Dm, 3))


# ======================================================================
# [SECTION 9] 마우스 유전자 패널
# 마우스 자체 검출률로 null 매칭. 저장돼 있으면 읽기만 함
# ======================================================================
if (file.exists(file.path(OUT, "gene_panel_mouse.csv"))) {
  panel_mouse <- read.csv(file.path(OUT, "gene_panel_mouse.csv"), stringsAsFactors = FALSE)
  cat("기존 gene_panel_mouse.csv 사용:", nrow(panel_mouse), "개\n")
} else {
  mouse <- census$get("census_data")$get("mus_musculus")
  mvar  <- as.data.frame(mouse$ms$get("RNA")$var$read()$concat())
  mvar$det <- mvar$nnz / mvar$n_measured_obs

  MCORE <- c("Ffar2","Ffar3","Hcar2","Foxp3")
  dup_m <- unique(mvar$feature_name[duplicated(mvar$feature_name)])
  cols  <- c("soma_joinid","feature_id","feature_name","nnz","n_measured_obs","det")
  core_m <- mvar[mvar$feature_name %in% MCORE, cols]
  cat("=== 마우스 핵심 4종 전역 검출률 ===\n"); print(core_m)
  if (!all(MCORE %in% core_m$feature_name))
    stop("마우스 핵심 유전자 중 없는 것: ", paste(setdiff(MCORE, core_m$feature_name), collapse = ", "),
         " — 이 출력을 그대로 알려주세요.")
  if (any(MCORE %in% dup_m)) stop("마우스 핵심 유전자가 중복 symbol에 포함됨 — 알려주세요.")

  r_f3 <- core_m$det[core_m$feature_name == "Ffar3"]
  r_h2 <- core_m$det[core_m$feature_name == "Hcar2"]
  set.seed(20261013)
  pool_m <- mvar[!mvar$feature_name %in% MCORE & !mvar$feature_name %in% dup_m &
                 mvar$n_measured_obs > 0.5 * median(mvar$n_measured_obs), ]

  pick_m <- function(center, n = 100) {
    for (tol in c(0.20, 0.30, 0.50)) {
      cand <- pool_m[pool_m$det >= center * (1 - tol) & pool_m$det <= center * (1 + tol), ]
      if (nrow(cand) >= n) break
    }
    k <- min(n, nrow(cand))
    cat(sprintf("  center=%.5f  tol=±%.0f%%  후보 %d개 → %d개 추출\n", center, 100 * tol, nrow(cand), k))
    cand[sample(nrow(cand), k), ]
  }
  cat("=== 마우스 null 매칭 세트 ===\n")
  nf3 <- pick_m(r_f3); nf3$group <- "null_FFAR3"
  nh2 <- pick_m(r_h2); nh2$group <- "null_HCAR2"
  core_m$group <- "core"
  cols2 <- c(cols, "group")
  panel_mouse <- rbind(core_m[, cols2], nf3[, cols2], nh2[, cols2])
  panel_mouse <- panel_mouse[!duplicated(panel_mouse$feature_id), ]
  write.csv(panel_mouse, file.path(OUT, "gene_panel_mouse.csv"), row.names = FALSE)
  cat("\n마우스 패널:", nrow(panel_mouse), "개 | feature_name 고유:", !any(duplicated(panel_mouse$feature_name)), "\n")
  print(table(panel_mouse$group))
}


# ======================================================================
# [SECTION 10] 마우스 합치기 / 분석 / 인체 비교 (D7)
# 추출(섹션 2, RUN_ORGS=마우스) 완료 후. 10-a ~ 10-g를 순서대로 실행. 인체 객체는 덮어쓰지 않음
# ======================================================================
## 10-a. 마우스 블록 합치기 -> depth_mouse.rds / detect_mouse.rds (인체 파일과 분리)
local({
  fs <- list.files(OUT, pattern = "^block__mus_musculus__.*\\.rds$", full.names = TRUE)
  cat("block 파일 수:", length(fs), "\n")
  if (exists("sc")) cat("예상 조직 수(Census tissue_general):", length(unique(sc$label[sc$organism == "mus_musculus" & sc$category == "tissue_general"])), "\n")
  L <- lapply(fs, readRDS)

  dcols <- c("organism","tissue_general","collection_doi","tissue","cell_type",
             "n_cells","n_datasets","median_nnz","median_raw_sum")
  tcols <- c("organism","collection_doi","tissue","cell_type","gene","n_expressing")

  dl <- Filter(Negate(is.null), lapply(L, function(x) x[["depth"]]))
  tl <- Filter(Negate(is.null), lapply(L, function(x) x[["detect"]]))
  bad_d <- sapply(dl, function(d) !all(dcols %in% names(d)))
  bad_t <- sapply(tl, function(d) !all(tcols %in% names(d)))
  if (any(bad_d) || any(bad_t))
    stop("필수 열이 빠진 블록이 있습니다 (depth ", sum(bad_d), "개, detect ", sum(bad_t), "개). 이 메시지를 그대로 알려주세요.")

  depth_all  <- do.call(rbind, lapply(dl, function(d) d[, dcols]))
  detect_all <- do.call(rbind, lapply(tl, function(d) d[, tcols]))
  rm(L, dl, tl); gc()

  depth_all$block_key  <- paste(depth_all$organism, depth_all$collection_doi, depth_all$tissue, depth_all$cell_type, sep = "\r")
  detect_all$block_key <- paste(detect_all$organism, detect_all$collection_doi, detect_all$tissue, detect_all$cell_type, sep = "\r")

  saveRDS(depth_all,  file.path(OUT, "depth_mouse.rds"))
  saveRDS(detect_all, file.path(OUT, "detect_mouse.rds"))
  write.csv(depth_all[, dcols], gzfile(file.path(OUT, "depth_mouse.csv.gz")), row.names = FALSE)

  cat("\n===== 요약 =====\n")
  cat("depth_all  :", nrow(depth_all),  "행 (= 그룹 수: 블록 x cell_type)\n")
  cat("detect_all :", nrow(detect_all), "행\n")
  cat("depth 키 중복:", sum(duplicated(depth_all$block_key)), "(0이어야 정상)\n")

  cat("\n--- organism별 ---\n")
  for (o in unique(depth_all$organism)) {
    d <- depth_all[depth_all$organism == o, ]
    t <- detect_all[detect_all$organism == o, ]
    ng <- length(unique(t$gene))
    cat(sprintf("%s : 그룹 %d | 블록(doi x tissue) %d | collection %d | 유전자 %d | 세포 %s\n",
        o, nrow(d), nrow(unique(d[, c("collection_doi","tissue")])),
        length(unique(d$collection_doi)), ng, format(sum(d$n_cells), big.mark = ",")))
    # 완결성: 모든 그룹이 모든 유전자 행을 갖는가
    expected <- nrow(d) * ng
    cat(sprintf("   detect 행 %d / 기대 %d → 완결성 %.2f%%\n", nrow(t), expected, 100 * nrow(t) / expected))
    miss <- sum(!d$block_key %in% t$block_key)
    cat(sprintf("   detect에 아예 없는 그룹: %d개 (%.2f%%) → 0으로 간주하고 분석 시 채움\n", miss, 100 * miss / nrow(d)))
  }

  cat("\n--- 핵심 유전자 ---\n")
  core_all <- c("FFAR2","FFAR3","HCAR2","FOXP3","Ffar2","Ffar3","Hcar2","Foxp3")
  ce <- detect_all[detect_all$gene %in% core_all, ]
  print(aggregate(n_expressing ~ organism + gene, data = ce, FUN = sum))
  cat("\n저장 위치:", OUT, "\n")
})

## 10-b. 마우스 라벨 확인 (핵심 class가 인체와 같은 이름으로 존재하는지)
dm <- readRDS(file.path(OUT, "depth_mouse.rds"))
lab <- aggregate(n_cells ~ cell_type, data = dm, FUN = sum)
cat("마우스 핵심 class 라벨과 세포 수:\n")
print(lab[grepl("dendritic|regulatory T|mast|neutrophil|innate lymphoid|eosinophil|enterocyte", lab$cell_type), ], row.names = FALSE)

## 10-c. 마우스 분석: A2 v2 + enrichment + Figure (결과는 *_mouse.* 파일로 저장)
local({
  map_labels <- function(x) {      # CT_MAP과 인체 53개 라벨에서 동일 결과임을 검증한 규칙
    out <- rep(NA_character_, length(x))
    out[x == "mast cell"] <- "MAST"
    out[grepl("dendritic cell", x) & !grepl("follicular|progenitor", x) & !grepl("^pre-", x)] <- "DC"
    out[grepl("innate lymphoid cell", x) & !grepl("precursor|progenitor", x)] <- "ILC"
    out[grepl("regulatory T cell", x) & !grepl("^CD8", x)] <- "Treg"
    out[x == "eosinophil"] <- "EOS"
    out[x %in% c("neutrophil","mature neutrophil")] <- "NEUT"
    out[grepl("^(BEST4\\+ )?enterocyte", x)] <- "ENTEROCYTE"
    out
  }

  ## --- A2 v2 (마우스) ---
  # A2 v2 — depth 교란 판정 (라벨 통합 + 동점 처리 + Spearman + 주장별 표)
  # 선행: OUT 객체, depth_all.rds / detect_all.rds / gene_panel.csv
  depth_all  <- readRDS(file.path(OUT, "depth_mouse.rds"))
  detect_all <- readRDS(file.path(OUT, "detect_mouse.rds"))
  panel <- read.csv(file.path(OUT, "gene_panel_mouse.csv"), stringsAsFactors = FALSE)
  ## 마우스 유전자 이름을 대문자로 통일해 인체와 같은 코드/그림을 쓴다 (Ffar2 -> FFAR2)
  panel$feature_name <- toupper(panel$feature_name); detect_all$gene <- toupper(detect_all$gene)
  if (anyDuplicated(panel$feature_name)) stop("대문자 변환 후 유전자 이름이 중복됨 - 알려주세요")

  MIN_CELLS   <- 100     # (통합 후) cell type당 최소 세포 수
  MIN_CLS     <- 3       # 블록당 최소 cell type 수
  ILC2_STRICT <- FALSE   # TRUE면 ILC를 group 2 ILC로만 한정 (민감도 분석용)

  CT_MAP <- list(
    MAST = c("mast cell"),
    DC = c("dendritic cell","dendritic cell, human","conventional dendritic cell",
           "mature conventional dendritic cell","cycling dendritic cell",
           "myeloid dendritic cell","myeloid dendritic cell, human",
           "CD1c-positive myeloid dendritic cell","CD141-positive myeloid dendritic cell",
           "plasmacytoid dendritic cell","plasmacytoid dendritic cell, human",
           "monocyte-derived dendritic cell","Axl+ dendritic cell, human","liver dendritic cell"),
    ILC = c("innate lymphoid cell","immature innate lymphoid cell","group 1 innate lymphoid cell",
            "group 2 innate lymphoid cell","group 2 innate lymphoid cell, human",
            "group 3 innate lymphoid cell","group 3 innate lymphoid cell, human",
            "NKp44-negative group 3 innate lymphoid cell, human",
            "NKp44-positive group 3 innate lymphoid cell, human",
            "NKp46-positive innate lymphoid cell, human",
            "CD34-negative, CD117-positive innate lymphoid cell, human"),
    Treg = c("regulatory T cell","naive regulatory T cell","memory regulatory T cell",
             "memory CCR4-positive regulatory T cell",
             "CD4-positive, CD25-positive, alpha-beta regulatory T cell",
             "CD4-positive, CD25-positive, CCR4-positive, alpha-beta regulatory T cell"),
    EOS = c("eosinophil"),
    NEUT = c("neutrophil","mature neutrophil"),
    ENTEROCYTE = c("enterocyte","BEST4+ enterocyte","enterocyte of epithelium of large intestine",
                   "enterocyte of epithelium of small intestine",
                   "enterocyte of epithelium proper of duodenum","enterocyte of epithelium proper of ileum",
                   "enterocyte of epithelium proper of jejunum",
                   "enterocyte of epithelium proper of small intestine"))
  if (ILC2_STRICT) CT_MAP$ILC <- c("group 2 innate lymphoid cell","group 2 innate lymphoid cell, human")
  lab2cls <- setNames(rep(names(CT_MAP), lengths(CT_MAP)), unlist(CT_MAP))

  ## ---- 1) 그룹 -> 통합 class, class 단위 depth ----
  dp <- depth_all[depth_all$organism == "mus_musculus" & depth_all$collection_doi != "", ]
  mp <- map_labels(dp$cell_type); dp$cls <- ifelse(is.na(mp), dp$cell_type, mp)
  dp$block <- paste(dp$collection_doi, dp$tissue, sep = "\r")
  dp$ck    <- paste(dp$block, dp$cls, sep = "\r")
  rs_n   <- rowsum(dp$n_cells, dp$ck)
  rs_nnz <- rowsum(dp$median_nnz * dp$n_cells, dp$ck)
  u  <- !duplicated(dp$ck)
  cl <- data.frame(ck = dp$ck[u], block = dp$block[u], cls = dp$cls[u], stringsAsFactors = FALSE)
  cl$n_cells <- as.numeric(rs_n[cl$ck, 1])
  cl$nnz     <- as.numeric(rs_nnz[cl$ck, 1]) / cl$n_cells        # 세포수 가중평균 depth

  cl <- cl[cl$n_cells >= MIN_CELLS, ]
  nct <- table(cl$block); cl <- cl[cl$block %in% names(nct)[nct >= MIN_CLS], ]
  cl <- cl[order(cl$block, cl$cls), ]
  cat(sprintf("필터 후: class 그룹 %d | 블록 %d | 블록당 class 중앙값 %.1f\n",
              nrow(cl), length(unique(cl$block)), median(as.numeric(table(cl$block)))))

  bi <- match(cl$block, unique(cl$block)); B <- max(bi)
  ## depth 1위(동점은 1/k) 및 depth 순위 (Spearman용)
  d_mx <- ave(cl$nnz, bi, FUN = max); d_top <- cl$nnz == d_mx
  d_k  <- ave(as.numeric(d_top), bi, FUN = sum); cl$wd <- d_top / d_k
  ry <- ave(cl$nnz, bi, FUN = rank); cy <- ry - ave(ry, bi, FUN = mean)
  deny <- as.numeric(rowsum(cy^2, bi))

  ## ---- 2) 유전자 x class 검출률 행렬 ----
  tt <- detect_all[detect_all$organism == "mus_musculus", c("block_key","gene","n_expressing")]
  gk <- dp$ck[match(tt$block_key, dp$block_key)]
  tt <- tt[!is.na(gk), ]; gk <- gk[!is.na(gk)]
  ok <- gk %in% cl$ck; tt <- tt[ok, ]; gk <- gk[ok]
  rs <- rowsum(tt$n_expressing, paste(gk, tt$gene, sep = "\r"))
  rn <- rownames(rs)
  g_ck   <- sub("\r[^\r]*$", "", rn); g_gene <- sub("^.*\r", "", rn)
  genes <- sort(unique(g_gene))
  F <- matrix(0, nrow(cl), length(genes), dimnames = list(NULL, genes))
  F[cbind(match(g_ck, cl$ck), match(g_gene, genes))] <- as.numeric(rs[, 1]) / cl$n_cells[match(g_ck, cl$ck)]
  rm(tt, rs, gk); gc()

  ## ---- 3) 유전자별 지표 ----
  CLS_SET <- c("MAST","DC","ILC","Treg","EOS","NEUT","ENTEROCYTE")
  has <- lapply(CLS_SET, function(x) cl$cls == x); names(has) <- CLS_SET
  blk_first <- match(seq_len(B), bi)
  metr <- vector("list", length(genes)); rate <- matrix(NA_real_, length(genes), length(CLS_SET),
                                                       dimnames = list(genes, CLS_SET))
  for (j in seq_along(genes)) {
    f  <- F[, j]
    mx <- ave(f, bi, FUN = max); inf_row <- mx > 0
    is_top <- (f == mx) & inf_row
    k  <- ave(as.numeric(is_top), bi, FUN = sum)
    wg <- ifelse(k > 0, is_top / k, 0)
    binf <- mx[blk_first] > 0; n_inf <- sum(binf)
    conc <- if (n_inf > 0) sum(wg * cl$wd) / n_inf else NA
    rx <- ave(f, bi, FUN = rank); cx <- rx - ave(rx, bi, FUN = mean)
    rho <- as.numeric(rowsum(cx * cy, bi)) / sqrt(as.numeric(rowsum(cx^2, bi)) * deny)
    rho_m <- mean(rho[binf & is.finite(rho)])
    tie_rate <- if (n_inf > 0) mean((tapply(is_top, bi, sum)[binf]) > 1) else NA
    metr[[j]] <- data.frame(gene = genes[j], n_inf_blocks = n_inf, depth_concordance = conc,
                            spearman_depth = rho_m, tie_rate = tie_rate)
    for (x in CLS_SET) {
      nb <- sum(has[[x]] & binf[bi])
      rate[j, x] <- if (nb > 0) sum(wg[has[[x]] & binf[bi]]) / nb else NA
    }
  }
  res <- do.call(rbind, metr)
  res <- merge(res, panel[, c("feature_name","group","det")], by.x = "gene", by.y = "feature_name", all.x = TRUE)

  ## ---- 4) 출력 ----
  cat("\n===== 핵심 4종 (depth와의 관계) =====\n")
  core <- res[res$group %in% "core", c("gene","n_inf_blocks","depth_concordance","spearman_depth","tie_rate")]
  print(format(core[order(core$gene), ], digits = 3), row.names = FALSE)

  cat("\n===== null 세트 분포 =====\n")
  for (grp in c("null_FFAR3","null_HCAR2")) {
    x <- res[res$group %in% grp, ]
    cat(sprintf("%s (n=%d)\n  depth 일치율  : 중앙값 %.3f [5-95%%: %.3f–%.3f]\n  Spearman(depth): 중앙값 %.3f [5-95%%: %.3f–%.3f]\n  동점 블록 비율 : 중앙값 %.3f\n",
        grp, nrow(x), median(x$depth_concordance, na.rm=TRUE), quantile(x$depth_concordance,.05,na.rm=TRUE), quantile(x$depth_concordance,.95,na.rm=TRUE),
        median(x$spearman_depth, na.rm=TRUE), quantile(x$spearman_depth,.05,na.rm=TRUE), quantile(x$spearman_depth,.95,na.rm=TRUE),
        median(x$tie_rate, na.rm=TRUE)))
  }

  cat("\n===== 주장별 표: 그 class가 해당 유전자 1위인 비율 vs depth 1위인 비율 vs null =====\n")
  claims <- data.frame(gene = c("FFAR3","HCAR2","FOXP3","FFAR2","FFAR2"),
                       cls  = c("MAST","DC","Treg","ILC","DC"),
                       null = c("null_FFAR3","null_HCAR2","null_HCAR2","null_HCAR2","null_HCAR2"),
                       stringsAsFactors = FALSE)
  out <- do.call(rbind, lapply(seq_len(nrow(claims)), function(i) {
    g <- claims$gene[i]; x <- claims$cls[i]
    nulls <- res$gene[res$group %in% claims$null[i]]
    nv <- rate[nulls, x]; nv <- nv[is.finite(nv)]
    obs <- rate[g, x]
    nb_x <- length(unique(cl$block[cl$cls == x]))
    dep_rate <- sum(cl$wd[cl$cls == x]) / nb_x            # 그 class가 있는 블록 중 depth 1위인 비율
    nz <- function(v) unname(as.numeric(v))
    data.frame(gene = g, cls = x, blocks_with_cls = nb_x, gene_top_rate = nz(obs), depth_top_rate = nz(dep_rate),
               null_median = if (length(nv)) nz(median(nv)) else NA_real_,
               null_p95 = if (length(nv)) nz(quantile(nv, .95)) else NA_real_,
               p_emp = if (length(nv) && is.finite(obs)) (1 + sum(nv >= obs)) / (1 + length(nv)) else NA_real_,
               stringsAsFactors = FALSE)
  }))
  print(format(out, digits = 3), row.names = FALSE)
  cat("\n해석: gene_top_rate가 depth_top_rate와 null 상위 5%를 모두 넘어야 'depth·검출률만으로는 설명 안 됨'.\n")
  saveRDS(list(res = res, rate = rate, claims = out, cl = cl), file.path(OUT, "a2v2_result_mouse.rds"))
  ## --- enrichment (마우스) ---
  # 모든 class 대상 enrichment (class를 미리 고르지 않음) + 검출률 표
  # 선행: a2v2 실행 직후의 R 세션 (F, cl, bi, blk_first, genes, panel 필요)
  MIN_B <- 20                                    # 그 class가 있는 (정보 있는) 블록 최소 수
  all_cls <- sort(unique(cl$cls))
  Rm <- matrix(NA_real_, length(genes), length(all_cls), dimnames = list(genes, all_cls))
  NB <- Rm
  for (j in seq_along(genes)) {
    f  <- F[, j]; mx <- ave(f, bi, FUN = max); it <- (f == mx) & (mx > 0)
    k  <- ave(as.numeric(it), bi, FUN = sum); wg <- ifelse(k > 0, it / k, 0)
    binf <- mx[blk_first] > 0
    nb <- tapply(binf[bi], cl$cls, sum); tw <- tapply(wg, cl$cls, sum)
    nbv <- as.numeric(nb[all_cls]); twv <- as.numeric(tw[all_cls])
    NB[j, ] <- nbv
    Rm[j, ] <- ifelse(nbv > 0, twv / nbv, NA_real_)
  }
  enrich_one <- function(g, null_grp, top_n = 12) {
    nulls <- panel$feature_name[panel$group == null_grp]; nulls <- nulls[nulls %in% genes]
    rows <- lapply(all_cls, function(x) {
      if (!is.finite(NB[g, x]) || NB[g, x] < MIN_B) return(NULL)
      nv <- Rm[nulls, x]; nv <- nv[is.finite(nv) & NB[nulls, x] >= 10]
      if (length(nv) < 30) return(NULL)
      obs <- Rm[g, x]; sdv <- sd(nv)
      data.frame(cls = x, n_blocks = NB[g, x], top_rate = obs, null_median = median(nv),
                 ratio = obs / max(median(nv), 1e-3),
                 z = if (sdv > 0) (obs - mean(nv)) / sdv else NA_real_,
                 p_emp = (1 + sum(nv >= obs)) / (1 + length(nv)), stringsAsFactors = FALSE)
    })
    d <- do.call(rbind, rows); d <- d[order(-d$z), ]
    list(top = head(d, top_n), all = d)
  }
  specs <- list(FFAR2 = "null_HCAR2", FFAR3 = "null_FFAR3", HCAR2 = "null_HCAR2", FOXP3 = "null_HCAR2")
  EN <- lapply(names(specs), function(g) enrich_one(g, specs[[g]])); names(EN) <- names(specs)
  for (g in names(EN)) {
    cat(sprintf("\n--- %s: null 대비 enrichment 상위 class (z 기준, n_blocks>=%d, null=%s) ---\n", g, MIN_B, specs[[g]]))
    print(format(EN[[g]]$top, digits = 3), row.names = FALSE)
  }
  cat("\n--- Treg class에서의 수용체 (Brake에 수용체 우위가 있는가) ---\n")
  trg <- do.call(rbind, lapply(c("FFAR2","FFAR3","HCAR2"), function(g) {
    a <- EN[[g]]$all; r <- a[a$cls == "Treg", ]
    if (nrow(r) == 0) return(data.frame(gene = g, note = "Treg 조건 미충족(블록 또는 null 부족)"))
    cbind(gene = g, r[, c("n_blocks","top_rate","null_median","z","p_emp")])
  }))
  print(format(trg, digits = 3), row.names = FALSE)

  cat("\n--- 검출률(%) : class별 블록 중앙값 / 세포수 가중 pooled ---\n")
  show <- c("MAST","DC","ILC","Treg","NEUT","EOS","macrophage","monocyte","classical monocyte",
            "non-classical monocyte","microglial cell","adipocyte","oligodendrocyte","basal cell")
  cg <- c("FFAR2","FFAR3","HCAR2","FOXP3")
  det_tab <- do.call(rbind, lapply(show, function(x) {
    s <- cl$cls == x; if (sum(s) < MIN_B) return(NULL)
    m <- sapply(cg, function(g) 100 * median(F[s, g])); w <- cl$n_cells[s]
    p <- sapply(cg, function(g) 100 * sum(F[s, g] * w) / sum(w))
    data.frame(cls = x, n_blocks = sum(s), t(setNames(round(m, 3), paste0(cg, "_med"))),
               t(setNames(round(p, 3), paste0(cg, "_pool"))), row.names = NULL)
  }))
  print(det_tab, row.names = FALSE)
  saveRDS(list(EN = EN, det_tab = det_tab, Rm = Rm, NB = NB), file.path(OUT, "enrich_result_mouse.rds"))
  ## --- Figure (마우스) ---
  # Figure 3 후보: class x 수용체 히트맵 (z-enrichment + pooled 검출률)
  # 선행: enrichment 실행 후 R 세션 (EN, F, cl, all_cls 필요) / OUT
  ORDER <- c("ENTEROCYTE","intestine goblet cell","basal cell",                    # Gate (epithelium)
             "MAST","ILC","NEUT",                                                  # Amplifier
             "classical monocyte","non-classical monocyte","monocyte","macrophage","DC",  # myeloid / APC
             "Treg",                                                               # Brake
             "adipocyte","microglial cell","oligodendrocyte")                      # reference / caution
  GROUP <- c(rep("Gate", 3), rep("Amplifier", 3), rep("Myeloid / APC", 5), "Brake", rep("Other", 3))
  LABEL <- c(ENTEROCYTE = "enterocyte", MAST = "mast cell", ILC = "ILC (pooled)", NEUT = "neutrophil",
             DC = "dendritic cell", Treg = "regulatory T cell")
  cg <- c("FFAR2","FFAR3","HCAR2","FOXP3")
  keep <- ORDER %in% all_cls
  cat("그림에 포함:", paste(ORDER[keep], collapse = ", "), "\n")
  if (any(!keep)) cat("데이터에 없어 제외:", paste(ORDER[!keep], collapse = ", "), "\n")
  cls_show <- ORDER[keep]; grp_show <- GROUP[keep]

  Zm <- sapply(cg, function(g) { a <- EN[[g]]$all
                                 if (is.null(a)) rep(NA_real_, length(cls_show)) else a$z[match(cls_show, a$cls)] })
  Dm <- sapply(cg, function(g) sapply(cls_show, function(x) { s <- cl$cls == x
                                 100 * sum(F[s, g] * cl$n_cells[s]) / sum(cl$n_cells[s]) }))
  Zm <- matrix(Zm, nrow = length(cls_show), dimnames = list(cls_show, cg))
  Dm <- matrix(Dm, nrow = length(cls_show), dimnames = list(cls_show, cg))
  ## Treg 행의 pooled 검출률은 조직 단위 FOXP3 검출률 5% 이상인 조직만 사용 (FOXP3 0%인 주석 오염 그룹 제외). z 계산에는 영향 없음(FOXP3 양성 대조에는 필터를 쓰지 않는 쪽이 보수적)
  TREG_FOXP3_MIN <- 5
  if ("Treg" %in% cls_show && "FOXP3" %in% colnames(F)) {
    s_tr <- cl$cls == "Treg"; tis_tr <- sub("^.*\r", "", cl$block[s_tr]); w_tr <- cl$n_cells[s_tr]
    fo_tr <- tapply(F[s_tr, "FOXP3"] * w_tr, tis_tr, sum) / tapply(w_tr, tis_tr, sum) * 100
    ok_tr <- tis_tr %in% names(fo_tr)[fo_tr >= TREG_FOXP3_MIN]
    if (any(ok_tr)) Dm["Treg", ] <- sapply(cg, function(g) 100 * sum(F[s_tr, g][ok_tr] * w_tr[ok_tr]) / sum(w_tr[ok_tr]))
  }
  nblk <- as.integer(table(cl$cls)[cls_show])

  ZMAX <- 12; ZMIN <- -3
  MIN_DET <- 0.5      # 양의 enrichment를 해석하려면 pooled 검출률(%)이 이 값 이상이어야 함 (Methods에 같은 값을 명시)
  SHOW_DET_NE <- TRUE   # 평가 불가(n/e) 칸에도 pooled 검출률을 회색 숫자로 보여줄지 (인체 FALSE, 마우스 TRUE)
  fmt_det <- function(d) if (!is.finite(d)) "" else if (d < 0.1) "<0.1" else if (d < 10) sprintf("%.1f", d) else sprintf("%.0f", d)
  col_of <- function(z) {
    if (!is.finite(z)) return(list(fill = "grey90", txt = "grey40"))
    zz <- max(min(z, ZMAX), ZMIN)
    rgbm <- if (zz >= 0) colorRamp(c("white", "#B2182B"))(zz / ZMAX) else colorRamp(c("white", "#2166AC"))(zz / ZMIN)
    list(fill = rgb(rgbm[1], rgbm[2], rgbm[3], maxColorValue = 255), txt = if (abs(zz / (if (zz >= 0) ZMAX else ZMIN)) > 0.55) "white" else "black")
  }
  cell_style <- function(z, d) {
    if (!is.finite(z)) return(list(fill = "grey93", txt = "grey45", lab = if (SHOW_DET_NE && is.finite(d)) fmt_det(d) else "n/e"))
    if (z > 0 && is.finite(d) && d < MIN_DET) return(list(fill = "grey78", txt = "grey25", lab = fmt_det(d)))
    cc <- col_of(z); cc$lab <- fmt_det(d); cc
  }

  plot_fig3 <- function() {
    nr <- length(cls_show); nc <- length(cg)
    par(mar = c(1, 1, 3.2, 1), xpd = NA)
    plot.new(); plot.window(xlim = c(-3.9, nc + 1.9), ylim = c(nr + 4.8, -1.1))
    text(seq_len(nc), -0.6, cg, font = 2, cex = 0.9)
    text(1:nc, -0.15, c("", "", "", "(positive control)"), cex = 0.55, col = "grey30")
    text(nc + 1.1, -0.6, "blocks", cex = 0.75, font = 2, adj = 0.5)
    for (i in seq_len(nr)) {
      for (j in seq_len(nc)) {
        cc <- cell_style(Zm[i, j], Dm[i, j])
        rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, col = cc$fill, border = "white", lwd = 1.5)
        text(j, i, cc$lab, col = cc$txt, cex = 0.8)
      }
      nm <- if (cls_show[i] %in% names(LABEL)) LABEL[[cls_show[i]]] else cls_show[i]
      text(0.42, i, nm, adj = 1, cex = 0.85)
      text(nc + 1.1, i, nblk[i], cex = 0.75, col = "grey30")
    }
    ## 그룹 구분선과 그룹명
    bnd <- which(grp_show[-1] != grp_show[-length(grp_show)])
    for (b in bnd) segments(-3.8, b + 0.5, nc + 1.6, b + 0.5, col = "grey60", lwd = 0.8)
    for (g in unique(grp_show)) { ii <- which(grp_show == g); text(-3.8, mean(ii), g, adj = 0, font = 2, cex = 0.75, col = "grey20", srt = 0) }
    ## 컬러바
    yb <- nr + 1.6; xs <- seq(1, nc, length.out = 41); zv <- seq(ZMIN, ZMAX, length.out = 41)
    for (k in seq_along(zv)) rect(xs[k] - 0.05, yb, xs[k] + 0.05 + 0.08, yb + 0.35, col = col_of(zv[k])$fill, border = NA)
    text(xs[1], yb + 0.8, ZMIN, cex = 0.7); text(xs[length(xs)], yb + 0.8, paste0(">=", ZMAX), cex = 0.7)
    text(xs[1] + (0 - ZMIN) / (ZMAX - ZMIN) * (xs[length(xs)] - xs[1]), yb + 0.8, "0", cex = 0.7)
    text(mean(xs), yb + 1.3, "z-enrichment vs expression-matched null genes (fill) | pooled detection, % of cells (text)", cex = 0.65)
    yl <- nr + 3.6
    rect(0.55, yl - 0.18, 0.95, yl + 0.18, col = "grey78", border = "white"); text(1.05, yl, sprintf("z > 0 but pooled detection < %.1f%% (not interpreted)", MIN_DET), adj = 0, cex = 0.62)
    rect(0.55, yl + 0.5, 0.95, yl + 0.86, col = "grey93", border = "white"); text(1.05, yl + 0.68, if (SHOW_DET_NE) "grey: enrichment n/e (<20 blocks); number = pooled detection" else "n/e: not evaluable (class in < 20 informative blocks)", adj = 0, cex = 0.62)
    title(main = "SCFA receptor positioning in mouse tissue (CELLxGENE Census)", cex.main = 0.95, line = 1.4)
  }
  pdf(file.path(OUT, "Figure3_mouse.pdf"), width = 7.2, height = 6.6); plot_fig3(); invisible(dev.off())
  png(file.path(OUT, "Figure3_mouse.png"), width = 7.2, height = 6.6, units = "in", res = 200); plot_fig3(); invisible(dev.off())
  cat("저장:", file.path(OUT, "Figure3_mouse.pdf"), "및 .png\n")
  cat("\n[참고] z 행렬:\n"); print(round(Zm, 2)); cat("\n[참고] pooled 검출률(%):\n"); print(round(Dm, 3))
})

## 10-d. 인체-마우스 비교
H <- readRDS(file.path(OUT, "enrich_result.rds"))$EN
M <- readRDS(file.path(OUT, "enrich_result_mouse.rds"))$EN
rec <- c("FFAR2","FFAR3","HCAR2","FOXP3")
cmp <- do.call(rbind, lapply(rec, function(g) {
  h <- H[[g]]$all; m <- M[[g]]$all
  if (is.null(h) || is.null(m)) return(NULL)
  j <- merge(h[, c("cls","n_blocks","top_rate","z")], m[, c("cls","n_blocks","top_rate","z")], by = "cls", suffixes = c("_h","_m"))
  if (nrow(j)) cbind(gene = g, j) else NULL
}))
cat("\n===== 인체-마우스: 수용체별 z-enrichment의 종간 일치 (양쪽에서 평가 가능한 class) =====\n")
for (g in rec) {
  x <- cmp[cmp$gene == g, ]
  if (nrow(x) < 4) { cat(sprintf("%s: 공통 class %d개 - 상관 계산 불가\n", g, nrow(x))); next }
  rho <- suppressWarnings(cor(x$z_h, x$z_m, method = "spearman", use = "complete.obs"))
  both <- x$cls[x$z_h > 2 & x$z_m > 2 & is.finite(x$z_h) & is.finite(x$z_m)]
  cat(sprintf("%s: 공통 class %d개 | Spearman rho(z_h, z_m) = %.2f | 양쪽 z>2: %s\n", g, nrow(x), rho,
              if (length(both)) paste(both, collapse = ", ") else "없음"))
}
key <- c("MAST","DC","ILC","NEUT","monocyte","macrophage","Treg","ENTEROCYTE","microglial cell")
ck <- cmp[cmp$cls %in% key, ]
ck <- ck[order(match(ck$gene, rec), match(ck$cls, key)), ]
cat("\n===== 핵심 class별 비교 (z: 인체 h / 마우스 m, top_rate, n_blocks) =====\n")
print(format(ck, digits = 3), row.names = FALSE)
cat("\nTreg 행이 가장 중요: 마우스에서도 FFAR2/FFAR3/HCAR2가 Treg에서 z 0 근처이면 인체와 같은 결론, z>2이면 종간 차이.\n")
cat("행이 없는 조합은 그 종에서 블록 20개 미만이라 평가 불가(n/e).\n")


## 10-e. Treg 직접 검출률 (조직 단위, FOXP3 검출률 5% 미만 조직은 진짜 Treg가 아닌 것으로 제외, 양성 세포 수 병기)
local({
  genes <- c("FFAR2","FFAR3","HCAR2","FOXP3")
  FOXP3_MIN <- 5     # 조직 단위 FOXP3 검출률(%)이 이 값 미만이면 진짜 Treg가 아닌 것으로 보고 제외 (annotation 오염 방지)
  gut_re <- "colon|intestin|bowel|ileum|caecum|cecum|rectum|Peyer"
  load_treg <- function(dfile, tfile) {
    d <- readRDS(file.path(OUT, dfile)); t <- readRDS(file.path(OUT, tfile))
    d <- d[grepl("regulatory T cell", d$cell_type) & !grepl("^CD8", d$cell_type) & d$collection_doi != "", ]
    t$gene <- toupper(t$gene)
    t <- t[t$gene %in% genes & t$block_key %in% d$block_key, c("block_key","gene","n_expressing")]
    X <- xtabs(n_expressing ~ block_key + gene, data = t)
    if (!all(genes %in% colnames(X))) stop("detect 파일에 핵심 유전자 열이 없음 - 알려주세요")
    X <- X[match(d$block_key, rownames(X)), genes, drop = FALSE]
    g <- data.frame(collection_doi = d$collection_doi, tissue = d$tissue, n_cells = d$n_cells,
                    setNames(as.data.frame(unclass(X)), paste0("pos_", genes)), stringsAsFactors = FALSE)
    agg <- aggregate(cbind(n_cells, pos_FFAR2, pos_FFAR3, pos_HCAR2, pos_FOXP3) ~ tissue, data = g, FUN = sum)
    nco <- aggregate(collection_doi ~ tissue, data = g, FUN = function(z) length(unique(z)))
    agg$n_collections <- nco$collection_doi[match(agg$tissue, nco$tissue)]
    agg$pct_FOXP3 <- 100 * agg$pos_FOXP3 / agg$n_cells
    list(agg = agg, g = g)
  }
  ci <- function(x, n) if (n > 0) 100 * binom.test(x, n)$conf.int else c(NA, NA)
  fmt <- function(df) { df$pct_FFAR2 <- 100 * df$pos_FFAR2 / df$n_cells; df$pct_HCAR2 <- 100 * df$pos_HCAR2 / df$n_cells
                        df$pct_FFAR3 <- 100 * df$pos_FFAR3 / df$n_cells
                        { o <- df[, c("tissue","n_collections","n_cells","pos_FFAR2","pct_FFAR2","pos_HCAR2","pct_HCAR2","pct_FOXP3")]; names(o)[2] <- "n_coll"; format(o, digits = 3) } }
  report <- function(sp, L) {
    agg <- L$agg; keep <- agg$pct_FOXP3 >= FOXP3_MIN
    ex <- agg[!keep, ]; use <- agg[keep, ]
    cat(sprintf("\n===== %s Treg =====\n전체: 조직 %d개, 세포 %s\n", sp, nrow(agg), format(sum(agg$n_cells), big.mark = ",")))
    if (nrow(ex)) {
      cat(sprintf("\n[제외] 조직 단위 FOXP3 검출률 < %g%% : 조직 %d개, 세포 %s (진짜 Treg가 아닐 가능성)\n", FOXP3_MIN, nrow(ex), format(sum(ex$n_cells), big.mark = ",")))
      print(fmt(head(ex[order(-ex$n_cells), ], 8)), row.names = FALSE)
    } else cat("\n[제외] 해당 조직 없음\n")
    n <- sum(use$n_cells); pf2 <- sum(use$pos_FFAR2); ph2 <- sum(use$pos_HCAR2); pf3 <- sum(use$pos_FFAR3)
    nco <- length(unique(L$g$collection_doi[L$g$tissue %in% use$tissue]))
    c2 <- ci(pf2, n); c3 <- ci(ph2, n)
    cat(sprintf("\n[사용] 조직 %d개, collection %d개, 세포 %s | FOXP3 %.1f%%\n", nrow(use), nco, format(n, big.mark = ","), 100 * sum(use$pos_FOXP3) / n))
    cat(sprintf("  FFAR2 양성 %d개 = %.3f%% [95%% CI %.3f-%.3f] | HCAR2 양성 %d개 = %.3f%% [%.3f-%.3f] | FFAR3 양성 %d개 = %.3f%%\n",
                pf2, 100 * pf2 / n, c2[1], c2[2], ph2, 100 * ph2 / n, c3[1], c3[2], pf3, 100 * pf3 / n))
    gut <- use[grepl(gut_re, use$tissue, ignore.case = TRUE), ]
    if (nrow(gut)) { ng <- sum(gut$n_cells); gf <- sum(gut$pos_FFAR2); cg <- ci(gf, ng)
      cat(sprintf("  [장 관련 조직 합계] 조직 %d개, 세포 %s | FFAR2 양성 %d개 = %.3f%% [%.3f-%.3f] | HCAR2 양성 %d개 | FOXP3 %.1f%%\n",
                  nrow(gut), format(ng, big.mark = ","), gf, 100 * gf / ng, cg[1], cg[2], sum(gut$pos_HCAR2), 100 * sum(gut$pos_FOXP3) / ng))
    } else cat("  [장 관련 조직] 없음\n")
    cat("\n조직별 (세포 수 많은 순, 사용된 조직만):\n"); print(fmt(head(use[order(-use$n_cells), ], 10)), row.names = FALSE)
    cat("\nHCAR2 양성이 많은 조직 (사용된 조직 중):\n"); print(fmt(head(use[order(-use$pos_HCAR2), ], 5)), row.names = FALSE)
    cat("\nFFAR2 양성이 많은 조직 (사용된 조직 중):\n"); print(fmt(head(use[order(-use$pos_FFAR2), ], 5)), row.names = FALSE)
    invisible(list(use = use, ex = ex))
  }
  H <- load_treg("depth_all.rds", "detect_all.rds"); M <- load_treg("depth_mouse.rds", "detect_mouse.rds")
  report("인체", H); report("마우스", M)
  cat("\n읽는 법: 양성 세포 수가 한두 개인 비율은 우연이 크므로 CI와 함께 보세요. 한 조직이 양성의 대부분을 차지하면 그 조직부터 의심하세요.\n")
  invisible(NULL)
})

## 10-f. 마우스 pooled 검출률이 어느 조직/collection에서 오는가 (단일 데이터셋 지배 여부 점검)
local({
  where_from <- function(sp, dfile, tfile, cls_re, gene, label, excl_re = "follicular|progenitor|precursor", top = 3) {
    d <- readRDS(file.path(OUT, dfile)); t <- readRDS(file.path(OUT, tfile))
    d <- d[grepl(cls_re, d$cell_type) & !grepl(excl_re, d$cell_type) & d$collection_doi != "", ]
    t$gene <- toupper(t$gene); t <- t[t$gene == toupper(gene) & t$block_key %in% d$block_key, c("block_key","n_expressing")]
    if (!nrow(d) || !nrow(t)) { cat(sprintf("%-6s %-22s %-6s : 해당 그룹 없음\n", sp, label, gene)); return(invisible(NULL)) }
    m <- merge(d[, c("block_key","tissue","collection_doi","n_cells")], t, by = "block_key")
    a <- aggregate(cbind(n_cells, n_expressing) ~ tissue, data = m, FUN = sum)
    nco <- aggregate(collection_doi ~ tissue, data = m, FUN = function(z) length(unique(z)))
    a$n_collections <- nco$collection_doi[match(a$tissue, nco$tissue)]
    N <- sum(a$n_cells); P <- sum(a$n_expressing)
    a$share <- if (P > 0) 100 * a$n_expressing / P else 0
    a <- a[order(-a$n_expressing), ]
    cat(sprintf("\n%s | %s %s: 세포 %s, 양성 %d (%.2f%%), 조직 %d개, collection %d개\n", sp, label, toupper(gene), format(N, big.mark = ","), P,
                100 * P / N, nrow(a), length(unique(m$collection_doi))))
    a$pct <- 100 * a$n_expressing / a$n_cells
    print(format(head(a[, c("tissue","n_collections","n_cells","n_expressing","pct","share")], top), digits = 3), row.names = FALSE)
  }
  cat("===== 마우스 pooled 검출률이 어느 조직/collection에서 오는가 (share = 전체 양성 중 비율 %) =====\n")
  chk <- list(c("ILC", "innate lymphoid cell", "Ffar2"), c("adipocyte", "adipocyte", "Ffar2"), c("goblet cell", "goblet cell", "Ffar2"),
              c("neutrophil", "^neutrophil$|^mature neutrophil$", "Ffar2"), c("dendritic cell", "dendritic cell", "Ffar2"),
              c("neutrophil", "^neutrophil$|^mature neutrophil$", "Hcar2"), c("microglial cell", "microglial cell", "Hcar2"),
              c("basal cell", "basal cell", "Hcar2"))
  for (x in chk) where_from("mouse", "depth_mouse.rds", "detect_mouse.rds", x[2], x[3], x[1])
  cat("\n해석: share가 한 조직에 80% 이상 몰리고 n_collections가 1이면 그 칸의 pooled 검출률은 단일 데이터셋의 특성일 수 있어 그림에서 해석하지 마세요.\n")
  invisible(NULL)
})



## 10-g. 인체 핵심 칸의 pooled 검출률이 어느 조직/collection에서 오는가 (오염·단일 데이터셋 점검, Figure 2의 keratinocyte HCAR2 포함)
local({
  where_from <- function(sp, dfile, tfile, cls_re, gene, label, excl_re = "follicular|progenitor|precursor", top = 3) {
    d <- readRDS(file.path(OUT, dfile)); t <- readRDS(file.path(OUT, tfile))
    d <- d[grepl(cls_re, d$cell_type) & !grepl(excl_re, d$cell_type) & d$collection_doi != "", ]
    t$gene <- toupper(t$gene); t <- t[t$gene == toupper(gene) & t$block_key %in% d$block_key, c("block_key","n_expressing")]
    if (!nrow(d) || !nrow(t)) { cat(sprintf("%-6s %-22s %-6s : 해당 그룹 없음\n", sp, label, gene)); return(invisible(NULL)) }
    m <- merge(d[, c("block_key","tissue","collection_doi","n_cells")], t, by = "block_key")
    a <- aggregate(cbind(n_cells, n_expressing) ~ tissue, data = m, FUN = sum)
    nco <- aggregate(collection_doi ~ tissue, data = m, FUN = function(z) length(unique(z)))
    a$n_collections <- nco$collection_doi[match(a$tissue, nco$tissue)]
    N <- sum(a$n_cells); P <- sum(a$n_expressing)
    a$share <- if (P > 0) 100 * a$n_expressing / P else 0
    a <- a[order(-a$n_expressing), ]
    cat(sprintf("\n%s | %s %s: 세포 %s, 양성 %d (%.2f%%), 조직 %d개, collection %d개\n", sp, label, toupper(gene), format(N, big.mark = ","), P,
                100 * P / N, nrow(a), length(unique(m$collection_doi))))
    a$pct <- 100 * a$n_expressing / a$n_cells
    print(format(head(a[, c("tissue","n_collections","n_cells","n_expressing","pct","share")], top), digits = 3), row.names = FALSE)
  }
  cat("===== 인체 핵심 칸의 pooled 검출률이 어느 조직에서 오는가 (share = 전체 양성 중 비율 %) =====\n")
  chk <- list(c("mast cell", "^mast cell$", "FFAR3"), c("neutrophil", "^neutrophil$|^mature neutrophil$", "FFAR2"),
              c("neutrophil", "^neutrophil$|^mature neutrophil$", "HCAR2"), c("macrophage", "^macrophage$", "FFAR2"),
              c("macrophage", "^macrophage$", "HCAR2"), c("non-classical monocyte", "^non-classical monocyte$", "FFAR2"),
              c("non-classical monocyte", "^non-classical monocyte$", "FFAR3"), c("dendritic cell", "dendritic cell", "HCAR2"),
              c("basal cell", "basal cell", "HCAR2"), c("keratinocyte", "keratinocyte", "HCAR2"),
              c("adipocyte", "adipocyte", "HCAR2"), c("goblet cell", "goblet cell", "FFAR2"))
  for (x in chk) where_from("human", "depth_all.rds", "detect_all.rds", x[2], x[3], x[1])
  cat("\n해석: share가 한 조직에 80% 이상 몰리고 n_collections가 1이면 그 칸의 pooled 검출률은 단일 데이터셋의 특성일 수 있어 그림에서 해석하지 마세요.\n")
  invisible(NULL)
})

# ======================================================================
# [SECTION 11] 세션 객체 저장 / 복원
# 세션을 끄기 전 저장, 새 세션에서 복원
# ======================================================================
## 11-a. 저장 (세션을 끄기 전, 객체가 살아있는 세션에서 실행)
# saveRDS(list(F = F, cl = cl, bi = bi, blk_first = blk_first, genes = genes, panel = panel, CORE = CORE,
#              lab2cls = lab2cls, CT_MAP = CT_MAP, all_cls = all_cls),
#         file.path(OUT, "session1_objects.rds"))
## 11-b. 복원 (새 세션에서. 섹션 0 실행 후 이것만 실행하면 분석 객체가 복원됨)
# list2env(readRDS(file.path(OUT, "session1_objects.rds")), envir = globalenv())
# depth_all  <- readRDS(file.path(OUT, "depth_all.rds"))
# detect_all <- readRDS(file.path(OUT, "detect_all.rds"))      # 큰 파일: sens/A2 재실행 때만 필요
# EN <- readRDS(file.path(OUT, "enrich_result.rds"))$EN
## 이후 필요한 섹션만 실행: 섹션 8(Figure 3)은 EN, F, cl, all_cls만 있으면 됨

