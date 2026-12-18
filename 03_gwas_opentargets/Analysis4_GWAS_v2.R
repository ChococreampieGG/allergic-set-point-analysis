# =====================================================================
#  분석 4 : FFAR2 / FFAR3 / HCAR2 변이의 알레르기 형질 연관
#
#  묻는 것 : "이 SCFA 수용체 유전자들이 인체에서 알레르기 형질의
#             유전적 위험 locus인가?"
#  예상    : 아니오(null). null이면 null로 보고한다.
#
#  PART A  GWAS Catalog 전체 association 파일을 로컬에서 검색 (인터넷 불필요)
#  PART B  Open Targets Platform GraphQL 조회 (인터넷 필요, 선택사항)
#
#  실행 전 : Session -> Set Working Directory -> To Source File Location
#  출력    : GWAS_hits_all.csv, GWAS_hits_allergy.csv, OpenTargets_allergy.csv
# =====================================================================

# ---------------------------------------------------------------------
# 설정
# ---------------------------------------------------------------------
# 조회할 유전자. 괄호 안은 같은 유전자의 옛 이름(별칭).
# GWAS Catalog의 REPORTED GENE(S) 열에는 옛 이름이 그대로 남아 있는
# 경우가 많아, 별칭을 넣지 않으면 있는 연관을 놓친다.
TARGETS <- list(
  FFAR2 = c("FFAR2", "GPR43"),
  FFAR3 = c("FFAR3", "GPR41"),
  HCAR2 = c("HCAR2", "GPR109A", "HM74A", "NIACR1", "PUMAG")
)

# 양성 대조군. 이게 hit을 내야 검색이 제대로 돈 것이다.
CONTROL <- list(IL33 = c("IL33", "IL-33"))

# 알레르기 형질로 셀 단어들
ALLERGY <- paste0(
  "asthma|allerg|atop|eczema|dermatitis|rhinitis|",
  "eosinophil|immunoglobulin E|IgE|wheez|hay fever|",
  "food allergy|peanut|eosinophilic esophagitis|urticaria"
)

GW_SIG <- 5e-8   # genome-wide significance

# =====================================================================
# PART A.  GWAS Catalog
# =====================================================================
cat("\n==================== PART A : GWAS Catalog ====================\n")

# ---- A1. 파일 찾기 ---------------------------------------------------
cand <- list.files(pattern = "associations.*\\.tsv$", ignore.case = TRUE)
if (length(cand) == 0) {
  cat("\n[파일 없음] 현재 폴더:", getwd(), "\n")
  cat("폴더 안 파일:\n"); print(list.files())
  cat("\nhttps://www.ebi.ac.uk/gwas/docs/file-downloads 에서\n",
      "'All associations v1.0.2' 파일을 받아 이 폴더에 풀어 두세요.\n")
  stop("association 파일을 찾지 못했습니다.")
}
GWAS_FILE <- cand[1]
if (length(cand) > 1)
  cat("[알림] 후보가 여러 개입니다. 사용:", GWAS_FILE, "\n")
cat("파일:", GWAS_FILE, "\n읽는 중 (수십 초 걸립니다)...\n")

gw <- read.delim(GWAS_FILE, sep = "\t", header = TRUE,
                 quote = "", comment.char = "", check.names = FALSE,
                 stringsAsFactors = FALSE, fill = TRUE)
cat("행:", format(nrow(gw), big.mark = ","),
    " 열:", ncol(gw), "\n")

# ---- A2. 열 이름 맞추기 ----------------------------------------------
# GWAS Catalog는 릴리스마다 열 이름을 조금씩 바꾼다. 정규식으로 찾는다.
getcol <- function(df, pat, required = TRUE) {
  hit <- grep(pat, names(df), ignore.case = TRUE, value = TRUE)
  if (length(hit) == 0) {
    if (required) {
      cat("\n[열을 찾지 못함] 패턴:", pat, "\n실제 열 이름:\n")
      print(names(df))
      stop("열 이름을 확인하세요.")
    }
    return(NA_character_)
  }
  hit[1]
}

C_MAPGENE <- getcol(gw, "^MAPPED_GENE$")
C_REPGENE <- getcol(gw, "^REPORTED.?GENE")
C_TRAIT   <- getcol(gw, "^DISEASE.?TRAIT$")
C_MTRAIT  <- getcol(gw, "^MAPPED_TRAIT$", required = FALSE)
C_P       <- getcol(gw, "^P.?VALUE$")
C_SNP     <- getcol(gw, "^SNPS$")
C_PMID    <- getcol(gw, "^PUBMEDID$", required = FALSE)
C_OR      <- getcol(gw, "^OR.or.BETA$", required = FALSE)

cat("사용 열:", C_MAPGENE, "/", C_REPGENE, "/", C_TRAIT, "/", C_P, "\n")

gene_text  <- paste(gw[[C_MAPGENE]], gw[[C_REPGENE]], sep = " | ")
trait_text <- if (is.na(C_MTRAIT)) gw[[C_TRAIT]] else
              paste(gw[[C_TRAIT]], gw[[C_MTRAIT]], sep = " | ")
pval       <- suppressWarnings(as.numeric(gw[[C_P]]))

# ---- A3. 유전자별 검색 -----------------------------------------------
# \\b 는 단어 경계. 이걸 넣지 않으면 FFAR2 검색에 FFAR23 같은 것이 섞인다.
search_gene <- function(label, aliases) {
  pat <- paste0("\\b(", paste(aliases, collapse = "|"), ")\\b")
  idx <- grep(pat, gene_text, ignore.case = TRUE)
  if (length(idx) == 0) return(NULL)
  data.frame(
    query       = label,
    mapped_gene = gw[[C_MAPGENE]][idx],
    reported_gene = gw[[C_REPGENE]][idx],
    snp         = gw[[C_SNP]][idx],
    trait       = gw[[C_TRAIT]][idx],
    mapped_trait= if (is.na(C_MTRAIT)) NA_character_ else gw[[C_MTRAIT]][idx],
    p_value     = pval[idx],
    or_beta     = if (is.na(C_OR)) NA else gw[[C_OR]][idx],
    pubmed      = if (is.na(C_PMID)) NA else gw[[C_PMID]][idx],
    stringsAsFactors = FALSE
  )
}

ALL <- c(TARGETS, CONTROL)
res <- do.call(rbind, lapply(names(ALL),
                             function(g) search_gene(g, ALL[[g]])))

if (is.null(res) || nrow(res) == 0) {
  cat("\n[결과] 다섯 유전자 모두 GWAS Catalog에 연관 기록이 없습니다.\n")
  cat("대조군 IL33까지 0이면 검색이 잘못된 것이니 열 이름을 확인하세요.\n")
} else {
  res$allergy  <- grepl(ALLERGY, paste(res$trait, res$mapped_trait),
                        ignore.case = TRUE)
  res$gw_sig   <- !is.na(res$p_value) & res$p_value < GW_SIG
  write.csv(res, "GWAS_hits_all.csv", row.names = FALSE)

  cat("\n------------------ 유전자별 요약 ------------------\n")
  cat(sprintf("%-8s %10s %10s %14s\n",
              "gene", "전체", "알레르기", "알레르기+유의"))
  for (g in names(ALL)) {
    s <- res[res$query == g, ]
    cat(sprintf("%-8s %10d %10d %14d\n", g, nrow(s),
                sum(s$allergy), sum(s$allergy & s$gw_sig)))
  }

  hit <- res[res$allergy, ]
  if (nrow(hit) > 0) {
    hit <- hit[order(hit$query, hit$p_value), ]
    write.csv(hit, "GWAS_hits_allergy.csv", row.names = FALSE)
    cat("\n------------- 알레르기 관련 연관 (상위 25) -------------\n")
    print(head(hit[, c("query", "snp", "trait", "p_value", "gw_sig")], 25),
          row.names = FALSE)
  } else {
    cat("\n알레르기 관련 연관 0건.\n")
  }
}

# =====================================================================
# PART B.  Open Targets Platform  (인터넷 필요)
#   전체 연관 점수는 문헌·동물모델 근거가 섞여 있으므로
#   genetic_association 항목만 따로 본다.
# =====================================================================
cat("\n\n================== PART B : Open Targets ==================\n")

run_B <- requireNamespace("httr", quietly = TRUE) &&
         requireNamespace("jsonlite", quietly = TRUE)
if (!run_B) {
  cat("[건너뜀] httr / jsonlite 가 없습니다.\n")
  cat("  install.packages(c(\"httr\",\"jsonlite\"))  실행 후 다시 돌리세요.\n")
} else {

ENSG <- c(FFAR2 = "ENSG00000126262", FFAR3 = "ENSG00000185897",
          HCAR2 = "ENSG00000182782", IL33  = "ENSG00000137033")

Q <- paste(
  "query($id: String!) {",
  "  target(ensemblId: $id) {",
  "    approvedSymbol",
  "    associatedDiseases(page: {index: 0, size: 200}) {",
  "      rows { score disease { id name } datatypeScores { id score } }",
  "    }",
  "  }",
  "}", sep = "\n")

ot_one <- function(sym, id) {
  r <- tryCatch(
    httr::POST("https://api.platform.opentargets.org/api/v4/graphql",
               body = list(query = Q, variables = list(id = id)),
               encode = "json", httr::timeout(90)),
    error = function(e) { cat("  [", sym, "] 연결 실패:",
                              conditionMessage(e), "\n"); NULL })
  if (is.null(r)) return(NULL)
  if (httr::status_code(r) != 200) {
    cat("  [", sym, "] HTTP", httr::status_code(r), "\n"); return(NULL)
  }
  js <- jsonlite::fromJSON(httr::content(r, "text", encoding = "UTF-8"),
                           simplifyVector = FALSE)
  rows <- js$data$target$associatedDiseases$rows
  if (is.null(rows) || length(rows) == 0) {
    cat("  [", sym, "] 연관 질환 0개\n"); return(NULL)
  }
  cat("  [", sym, "] 연관 질환", length(rows), "개\n")
  do.call(rbind, lapply(rows, function(x) {
    ga <- 0
    for (d in x$datatypeScores)
      if (identical(d$id, "genetic_association")) ga <- d$score
    data.frame(gene = sym, disease = x$disease$name, efo = x$disease$id,
               overall_score = x$score, genetic_association = ga,
               stringsAsFactors = FALSE)
  }))
}

B <- do.call(rbind, lapply(names(ENSG),
                           function(s) ot_one(s, ENSG[[s]])))

if (is.null(B) || nrow(B) == 0) {
  cat("\n[결과] Open Targets 조회 결과 없음.\n")
} else {
  B <- B[grepl(ALLERGY, B$disease, ignore.case = TRUE), ]
  if (nrow(B) == 0) {
    cat("\n알레르기 형질과의 연관 0건.\n")
  } else {
    B <- B[order(B$gene, -B$genetic_association), ]
    write.csv(B, "OpenTargets_allergy.csv", row.names = FALSE)
    cat("\n----- 알레르기 형질 연관 (genetic_association 내림차순) -----\n")
    print(head(B, 30), row.names = FALSE)
  }
}
}

# =====================================================================
cat("\n\n======================= 해석 지침 =======================\n")
cat(" 1. 대조군 IL33이 hit을 내는지 먼저 확인한다.\n")
cat("    IL33이 0이면 검색이 잘못된 것이지 null이 아니다.\n")
cat(" 2. IL33은 나오는데 세 수용체가 0이면 그것이 결론이다:\n")
cat("    수용체 유전자 자체는 알레르기 위험 locus가 아니며,\n")
cat("    set point의 위치를 정하는 것은 germline 변이가 아니라\n")
cat("    리간드(SCFA)의 가용성이다.\n")
cat(" 3. 이는 근거의 '부재'이므로 검정력 한계를 반드시 병기한다:\n")
cat("    common variant 중심, 저발현 GPCR의 검정력, 유전자 매핑은\n")
cat("    근접 유전자 기준이라는 점.\n")
cat("=========================================================\n")
