# MINDGap (Model-organism INterspecies Divergence Gap) 조회 플랫폼 v1 — 약-표적-질병 순위표 + 모듈별 근거 팝업
#
# 실행 (scripts/03_shiny_species-gap_v1 폴더에서):
#   mamba run -n species-gap Rscript download_extra.R      # UniProt 서열, 쥐 유전자 위치 (처음 한 번)
#   mamba run -n species-gap Rscript prepare_rank_data.R   # data/rank.rds (1-2분)
#   mamba run -n species-gap Rscript prepare_evidence.R    # data/evidence.rds
#   mamba run -n species-gap Rscript -e 'shiny::runApp(".", port = 3839)'
#
# 한 줄 = (약, 표적, 질병). 점수는 0~100, 클수록 사람-쥐가 다르다 (2026-12-06 사용자 결정: 다를수록 100). M1 = 100 - 동일성 %.
#   M1 서열 (실제): 사람-쥐 단백질 서열 동일성 % (Ensembl 116)
#   M2 결합 포켓: 사람·쥐 아미노산 치환의 Grantham 거리를 0~100으로 환산 (공백 215, 비표준 잔기 제외)
#   M3 문맥, M4 GRN: 아직 분석 전이라 점수는 NA
#   통합 점수: M2~M4 를 모듈마다 백분위로 바꾼 뒤, 값이 있는 모듈끼리 평균 (2026-12-10 사용자 결정: M1 은 뺌)
# 순위표의 M1~M4 점수 칸을 누르면 그 모듈의 근거가 팝업으로 뜬다.
# AlphaGenome 고지 (2026-12-08): 사이드바, M3 팝업, "점수 설명" 탭 (ag_notice_short, ag_notice_en)
# 로고: www/logo_hex2.png (2026-12-01 사용자가 준 그림). www/logo_mindgap_banner.png 는 2026-12-03 에 바꿔 본 것 (사용자: 이전이 낫다, 쓰지 않음)

library(shiny)
library(bslib)
library(DT)
library(ggplot2)

app_dir <- getwd()
if (!file.exists(file.path(app_dir, "data", "rank.rds")))
  stop("data/rank.rds 를 찾을 수 없다. 앱 폴더에서 실행해야 한다: ", app_dir)
R <- readRDS(file.path(app_dir, "data", "rank.rds"))
weighted_m2 <- "change_distances" %in% names(R$m2Evidence)
EV <- readRDS(file.path(app_dir, "data", "evidence.rds"))
MIR <- readRDS(file.path(app_dir, "data", "mirna.rds"))
M1G <- readRDS(file.path(app_dir, "data", "m1_grantham.rds"))   # M1 Grantham 가중 계산에 쓴 서열과 쥐 유전자 (prepare_m1_grantham.R, 2026-12-11)   # miRNA 표적의 성숙 miRNA 비교 (prepare_mirna.R)
source(file.path(app_dir, "align.R"))   # 서열 정렬 (Rcpp, 처음 켤 때 컴파일)

tri <- R$triples
# 쥐 판정 "판정 대상 아님" (2026-12-17 사용자 요청). 생쥐 논문 판정 (pubmed_mouse_v2.R) 과 계획서 판정
#   (protocol_tool.py) 은 효과 부족 중단 쌍 중 '화합물 (Small molecule)' 만 대상으로 돌렸다.
#   화합물로 분류되지 않은 약 (항체·단백질·미상 등) 의 효과 부족 중단 쌍 228개는 애초에 대상이 아니므로,
#   "아직 안 했다" 로 읽히는 "미판정" 과 나눠 보여 준다.
not_sm <- tri$result == "효과 부족 중단" & (is.na(tri$drugType) | tri$drugType != "Small molecule")
tri$mouseVerdict[not_sm & tri$mouseVerdict == "미판정"] <- "판정 대상 아님"
tri$protocolVerdict[not_sm & tri$protocolVerdict == "미판정"] <- "판정 대상 아님"
# ICD-10, ICD-11 장 (prepare_icd.R). "질환군 (ICD)" 탭에 쓴다 (2026-12-05 사용자 요청)
icd_f <- file.path(app_dir, "data", "icd.rds")
# 질환군 10개 (2026-12-06 사용자 결정: 구글 시트 "질병분류표" 의 키워드 방식을 앱의 OT 질병에 적용).
#   암 = 순위표 "암" 칸과 같은 기준 (아래 isCancer). 나머지 = OT 질환군 (disease.therapeuticAreas) 이름의 키워드.
#   여러 묶음에 맞으면 모두에 넣는다. 아무 데도 안 맞으면 "11 기타".
#   단, 암이면 암에만 넣고 다른 묶음에서는 뺀다 (2026-12-11 사용자 결정: 소세포폐암·난소암이 대사·내분비에 들어가는 등)
grp_kw <- list("01 암" = NULL,
               "02 신경·정신" = "nervous system|psychiatric",
               "03 감염" = "infectious",
               "04 대사·내분비" = "endocrine|metabolic|nutritional",
               "05 심혈관" = "cardiovascular",
               "06 면역·염증" = "immune",
               "07 비뇨·생식" = "urinary|reproductive|pregnancy",
               "08 근골격·피부" = "musculoskeletal|integumentary",
               "09 소화기·간" = "gastrointestinal|hepatobiliary",
               "10 호흡기" = "respiratory")
# 암 기준 (2026-12-11 사용자 결정): 약이 겨냥하는 것이 종양 (체세포 변이가 쌓인 세포) 인가.
#   종양은 사람마다 변이가 달라 쥐-사람 차이와 섞이므로 따로 둔다.
#   = MONDO neoplasm 아래 (prepare_rank_data.R 의 isCancer) + cancer_extra.tsv (전암, 종양 증후군 등 23개).
#   예전 키워드 방식 (이름에 tumor 등, OT 질환군 cancer or benign tumor) 은 전립선 비대증, 암성 통증, 가성 뇌종양까지 암으로 잡아서 버림.
cx <- read.delim(file.path(app_dir, "cancer_extra.tsv"), comment.char = "#", colClasses = "character")
tri$isCancer <- tri$isCancer %in% TRUE | tri$diseaseId %in% cx$diseaseId
grp_of <- function(dis, areas, cancer) {
  areas <- tolower(ifelse(is.na(areas), "", areas))
  g <- vapply(names(grp_kw), function(nm) if (nm == "01 암") cancer
                                          else grepl(grp_kw[[nm]], areas), logical(length(dis)))
  if (is.null(dim(g))) g <- matrix(g, nrow = 1, dimnames = list(NULL, names(grp_kw)))
  g[g[, "01 암"], names(grp_kw) != "01 암"] <- FALSE
  out <- apply(g, 1, function(r) paste(names(grp_kw)[r], collapse = "; "))
  ifelse(out == "", "11 기타", out)
}
# 약 종류 탭 (2026-12-07 사용자 결정: 약 종류별로 나눠 비교). OT drug_molecule.drugType (ChEMBL)
dtype_ko <- c("Small molecule" = "화합물", "Antibody" = "항체", "Protein" = "단백질", "Antibody drug conjugate" = "항체-약물 결합체",
              "Oligonucleotide" = "핵산", "Gene" = "유전자", "Enzyme" = "효소", "Oligosaccharide" = "당", "Cell" = "세포",
              "Vaccine component" = "백신 성분", "Unknown" = "모름")
type_tabs <- list(all = list(label = "전체", types = NULL),
                  sm  = list(label = "화합물", types = "Small molecule"),
                  ab  = list(label = "항체", types = "Antibody"),
                  pr  = list(label = "단백질", types = "Protein"),
                  etc = list(label = "그 외", types = "OTHER"))   # 항체-약물 결합체, 핵산, 유전자, 효소, 당, 세포, 백신, 종류 모름
ug <- unique(tri[, c("diseaseId", "disease", "therapeuticAreas", "isCancer")])
ug$group10 <- grp_of(ug$disease, ug$therapeuticAreas, ug$isCancer)
tri$group10 <- ug$group10[match(tri$diseaseId, ug$diseaseId)]
if (file.exists(icd_f)) { ICD <- readRDS(icd_f); k <- match(tri$diseaseId, ICD$diseaseId); tri$icd10 <- ICD$icd10[k]; tri$icd11 <- ICD$icd11[k] } else { tri$icd10 <- NA_character_; tri$icd11 <- NA_character_ }

# 약 허가 (약 단위, 2026-12-10 사용자 결정): 허가 (APPROVAL) 기록이 어느 질병에서든 있으면 "예", 없으면 "아니오" (2026-12-11 넓힘, 아래).
#   허가 취소 (WITHDRAWAL) 기록은 판단에 쓰지 않고 괄호로 표시만 한다. 취소 기록에는 이유가 없고
#   (회사 사정·안전·효과 부족이 섞임) 대부분 EMA 의 제품 (브랜드) 단위 기록이라서.
#   예: ATALUREN 은 허가 기록 없이 EMA 취소 기록만 있다 (2025-03-28 효과 미확인으로 조건부 허가 비갱신) -> "아니오 (WITHDRAWAL)".
# 왼쪽 체크박스 (2026-12-11 사용자 결정으로 바꿈): 왼쪽에서 체크한 임상 결과 그룹 중 두 곳 이상에 걸친 약은
#   모든 줄을 뺀다. 그래서 어떤 조합으로 체크해도 한 약은 한 그룹에만 나온다. 기본 (허가 + 효과 부족 중단) 이면 210개.
#   검색 필터와 상관없이 전체 자료 기준으로 정한다. (예전: 허가된 약을 허가 외 결과에서만 빼고 허가 줄은 남김)
# 2026-12-11 사용자 결정: 질병 번호가 없는 허가 보고서와 복합제 허가 보고서도 "어디선가 허가됨" 으로 인정 (R$approvalAny,
#   prepare_rank_data.R). 순위표에 허가 줄은 만들지 않고, "약 허가" 칸의 괄호와 아래 필터에만 쓴다.
#   예 = 이 앱에 허가 줄 (질병 번호 있음, 약 1개) 이 있음 / 예 (질병 미확인) = 질병 번호 없는 허가 보고서만 있음 (예: FDA 라벨)
#   / 예 (복합제) = 다른 약과 함께 든 제품으로만 허가 (예: SACUBITRIL)
aa <- R$approvalAny
has_row <- unique(tri$drugId[tri$result == "허가"])
appr_base <- ifelse(tri$drugId %in% has_row, "예",
             ifelse(tri$drugId %in% aa$drugId[aa$noDisease], "예 (질병 미확인)",
             ifelse(tri$drugId %in% aa$drugId[aa$combo], "예 (복합제)", "아니오")))
wd <- tri$drugId %in% tri$drugId[tri$withdrawal %in% TRUE]
tri$drugApproval <- ifelse(!wd, appr_base, ifelse(grepl("\\)$", appr_base), sub("\\)$", ", WITHDRAWAL)", appr_base), paste0(appr_base, " (WITHDRAWAL)")))
appr_levels <- c("예", "예 (WITHDRAWAL)", "예 (질병 미확인)", "예 (질병 미확인, WITHDRAWAL)", "예 (복합제)", "예 (복합제, WITHDRAWAL)",
                 "아니오", "아니오 (WITHDRAWAL)")
stopifnot(all(tri$drugApproval %in% appr_levels))
# 필터가 그룹을 셀 때는 어디선가 허가된 약에 "허가" 를 하나 더 넣어 둔다 (순위표 줄은 늘지 않음)
res_by_drug <- unique(rbind(tri[, c("drugId", "result")],
                            data.frame(drugId = unique(tri$drugId[startsWith(tri$drugApproval, "예")]), result = "허가")))

# 약-질병 단위 표 (2026-12-10 사용자 결정): 한 줄 = 약 + 질병. 표적은 이어 붙이고,
#   M1~M4 는 그 약 표적들 중 가장 높은 점수 (다를수록 큼). 통합 점수는 이 표 안에서 같은 방법 (백분위 평균) 으로 다시 계산.
#   rep_* = 그 점수가 나온 약-표적-질병 줄 번호 (tri). 점수 칸 팝업과 아래 자세히는 그 줄로 보여 준다.
pct <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  r <- rank(x, na.last = "keep", ties.method = "average"); (r - 1) / (sum(!is.na(x)) - 1)
}
make_pair_table <- function(t) {
  g <- split(seq_len(nrow(t)), paste(t$drugId, t$diseaseId))
  pick <- function(v) vapply(g, function(i) { j <- i[!is.na(v[i])]; if (length(j)) j[which.max(v[j])] else i[1] }, 1L)
  d <- t[vapply(g, `[`, 1L, 1), ]
  d$target <- vapply(g, function(i) paste(unique(t$target[i]), collapse = ", "), "")
  d$targetId <- vapply(g, function(i) paste(unique(t$targetId[i]), collapse = ", "), "")
  for (m in c("m1", "m2", "m3", "m4", "total")) {
    d[[paste0("rep_", m)]] <- unname(pick(t[[m]]))
    if (m != "total") d[[m]] <- t[[m]][d[[paste0("rep_", m)]]]
  }
  d$total <- round(100 * rowMeans(cbind(pct(d$m2), pct(d$m3), pct(d$m4)), na.rm = TRUE), 2)   # M1 은 빼고 M2~M4
  d$total[is.nan(d$total)] <- NA_real_
  rownames(d) <- NULL
  d
}
pairs_all <- make_pair_table(tri)
# 쥐 판정 칸 선택지 순서 (prepare_rank_data.R 의 mouseVerdict)
mouse_levels <- c("효과 있음", "효과 있음 (약함)", "엇갈림 (같은 수)", "효과 없음 (약함)", "효과 없음",
                  "판정 불가", "읽을 논문 없음", "생쥐 논문 없음", "판정 제외", "판정 대상 아님", "미판정")
# 쥐 판정 (계획서) 칸 선택지 순서 (prepare_rank_data.R 의 protocolVerdict)
protocol_levels <- c("효과 있음", "효과 없음", "효과 있음 (종 미기재)", "불분명", "근거 없음", "읽을 수 없음",
                     "계획서 없음", "판정 대상 아님", "미판정")
reports <- R$reports
prot <- EV$prot
kr_font <- "Noto Sans CJK KR"

res_order <- c("허가", "진행 중", "효과 부족 중단", "기타 중단", "판단 불가")
res_color <- c("허가" = "#1f7a4d", "진행 중" = "#2f6db5", "효과 부족 중단" = "#b23b3b",
               "기타 중단" = "#8a6d1f", "판단 불가" = "#6b6b6b")

score_cols <- c("통합 점수" = "total", "M1 서열" = "m1", "M2 결합 포켓" = "m2",
                "M3 문맥" = "m3", "M4 GRN" = "m4")
score_label <- setNames(names(score_cols), score_cols)

# AlphaGenome 고지 (2026-12-08 사용자 요청). M3 문맥 점수는 AlphaGenome 예측으로 계산할 계획이라
#   약관 (AlphaGenome Output Terms of Use, Additional Terms of Service) 이 요구하는 고지를 앱에 붙인다:
#   Output Terms 적용 문장, 가공 내용, 비상업적 연구용, 임상용 아님.
#   M3 와 M3 가 들어간 통합 점수·순위·그림은 모두 AlphaGenome 파생값 (Derivatives) 이라 같은 고지가 필요하다.
#   보이는 곳: 왼쪽 사이드바 (모든 탭), M3 근거 팝업, "점수 설명" 탭 (전체 고지)
ag_terms_url <- "https://deepmind.google.com/science/alphagenome/output-terms"
ag_notice_en <- "By using this information, you agree to AlphaGenome Output Terms of Use found at"
ag_notice_short <- function() div(style = "font-size:12px; color:#555; margin-top:6px;",
  "M3 문맥 점수와 M3 가 들어간 통합 점수·순위·그림은 AlphaGenome 예측에서 나온 값임. 비상업적 연구용이며 임상용이 아님. ",
  tags$a(href = ag_terms_url, target = "_blank", "AlphaGenome Output Terms of Use"))

# 허가출처 목록 (열 위 거르기 선택지)
source_levels <- c("(없음)", sort(setdiff(unique(tri$approvalSources), "")))

# 표적마다 M1 (분포 그림용). 단백질 표적만. miRNA 는 성숙 miRNA 서열 기준이라 섞지 않는다
target_m1 <- tri$m1[!duplicated(tri$targetId) & !(tri$targetId %in% MIR$targetId)]
target_m1 <- target_m1[!is.na(target_m1)]

# miRNA: 사람·쥐 성숙 서열을 5' 끝에 맞춰 나란히 보여 준다. seed region (2~8번째) 은 칠하고, 다른 글자는 빨강.
mirna_html <- function(m) {
  hs <- strsplit(m$humanSeq, "")[[1]]; ms <- strsplit(m$mouseSeq, "")[[1]]
  L <- max(length(hs), length(ms)); Lmin <- min(length(hs), length(ms))
  cell <- function(ch, i, other) {
    if (is.na(ch)) return("<span style='color:#bbb;'>-</span>")
    bg <- if (i >= 2 && i <= 8) "background:#fde68a;" else ""
    col <- if (i <= Lmin && !is.na(other) && ch != other) "color:#e0403a;font-weight:bold;" else ""
    sprintf("<span style='%s%s'>%s</span>", bg, col, ch)
  }
  row <- function(a, b) paste(vapply(seq_len(L), function(i) cell(a[i], i, b[i]), ""), collapse = "")
  mid <- paste(vapply(seq_len(L), function(i) if (i > Lmin) " " else if (hs[i] == ms[i]) "|" else " ", ""), collapse = "")
  num <- paste(vapply(seq_len(L), function(i) if (i %in% c(1, 2, 8)) as.character(i %% 10) else " ", ""), collapse = "")
  lab <- c("", paste("사람", m$humanMature), "", paste("쥐", m$mouseMature))
  w <- max(nchar(lab, type = "width")) + 1                         # 한글은 두 칸이라 화면 폭으로 맞춘다
  lab <- paste0(lab, strrep(" ", w - nchar(lab, type = "width")))
  HTML(sprintf("<div class='aln' style='max-height:none;'>%s%s\n%s%s\n%s%s\n%s%s</div>",
               lab[1], num, lab[2], row(hs, ms), lab[3], mid, lab[4], row(ms, hs)))
}

theme <- bs_theme(version = 5, primary = "#5b2bb5", secondary = "#1f6fd1",
                  base_font = font_collection("Noto Sans CJK KR", "Noto Sans KR", "sans-serif"))

# 3D 구조 그리기 (3Dmol.js). 구조 파일은 보는 사람의 브라우저가 AlphaFold DB 에서 바로 받는다.
js_3d <- "
Shiny.addCustomMessageHandler('show3d', function(msg) {
  function draw(tries) {
    var el = document.getElementById(msg.div);
    if (!el || typeof $3Dmol === 'undefined') { if (tries < 50) setTimeout(function(){ draw(tries + 1); }, 200); return; }
    el.innerHTML = '';
    var v = $3Dmol.createViewer(el, {backgroundColor: 'white'});
    fetch('https://alphafold.ebi.ac.uk/api/prediction/' + msg.acc)
      .then(function(r) { return r.json(); })
      .then(function(j) { return fetch(j[0].pdbUrl); })
      .then(function(r) { return r.text(); })
      .then(function(pdb) {
        v.addModel(pdb, 'pdb');
        v.setStyle({}, {cartoon: {color: msg.base, opacity: 0.85}});
        if (msg.same.length) v.setStyle({resi: msg.same}, {cartoon: {color: msg.base}, stick: {color: '#5b2bb5', radius: 0.3}});
        if (msg.diff.length) v.setStyle({resi: msg.diff}, {cartoon: {color: msg.base}, stick: {color: '#e0403a', radius: 0.35}});
        var pocket = msg.same.concat(msg.diff);
        // 포켓 쪽으로 확대 (2026-12-08: 0.45 는 단백질 전체가 보일 만큼 멀어서 포켓 막대가 작게 보였음)
        if (pocket.length) { v.zoomTo({resi: pocket}); v.zoom(0.8); } else { v.zoomTo(); }
        v.render();
        el.setAttribute('data-loaded', '1');
      })
      .catch(function(e) { el.innerHTML = '<p style=\"color:#b23b3b; padding:10px;\">AlphaFold DB 에서 구조를 불러오지 못함 (' + msg.acc + ').</p>'; });
  }
  setTimeout(function(){ draw(0); }, 300);
});
// PDB 결정 구조 (2026-12-08 사용자 요청): 그 약이 실제로 붙은 구조. 보는 사람의 브라우저가 RCSB 에서 받는다.
// 표적 사슬 = 회색 리본, 포켓 아미노산 = 막대 (보라 = 쥐와 같음, 빨강 = 다름), 약 = 초록 막대
Shiny.addCustomMessageHandler('show3d_pdb', function(msg) {
  function draw(tries) {
    var el = document.getElementById(msg.div);
    if (!el || typeof $3Dmol === 'undefined') { if (tries < 50) setTimeout(function(){ draw(tries + 1); }, 200); return; }
    el.innerHTML = '';
    var v = $3Dmol.createViewer(el, {backgroundColor: 'white'});
    var id = msg.pdb.toUpperCase();
    fetch('https://files.rcsb.org/download/' + id + '.pdb')
      .then(function(r) {
        if (r.ok) return r.text().then(function(t) { return [t, 'pdb']; });
        return fetch('https://files.rcsb.org/download/' + id + '.cif').then(function(r2) {
          if (!r2.ok) throw new Error('not found');
          return r2.text().then(function(t) { return [t, 'cif']; });
        });
      })
      .then(function(x) {
        v.addModel(x[0], x[1]);
        v.setStyle({}, {});
        v.setStyle({chain: msg.chain}, {cartoon: {color: '#d0d0d0', opacity: 0.85}});
        if (msg.same.length) v.addStyle({chain: msg.chain, resi: msg.same}, {stick: {color: '#5b2bb5', radius: 0.25}});
        if (msg.diff.length) v.addStyle({chain: msg.chain, resi: msg.diff}, {stick: {color: '#e0403a', radius: 0.3}});
        var lig = {resn: msg.ccd, chain: msg.lchain};
        if (v.selectedAtoms(lig).length === 0) lig = {resn: msg.ccd};
        v.setStyle(lig, {stick: {colorscheme: 'greenCarbon', radius: 0.3}});
        if (v.selectedAtoms(lig).length) { v.zoomTo(lig); v.zoom(0.5); } else { v.zoomTo({chain: msg.chain}); }
        v.render();
        el.setAttribute('data-loaded', '1');
      })
      .catch(function(e) { el.innerHTML = '<p style=\"color:#b23b3b; padding:10px;\">RCSB PDB 에서 구조를 불러오지 못함 (' + id + ').</p>'; });
  }
  setTimeout(function(){ draw(0); }, 300);
});
"

# ---- 화면 ----
ui <- page_sidebar(
  theme = theme,
  window_title = "MINDGap",
  fillable = FALSE,
  # 로고 (2026-12-03 사용자가 준 그림, 흰 여백만 잘라 냄). 그림 안에 이름과 풀이가 있어 글자는 따로 쓰지 않는다.
  title = div(style = "display:flex; align-items:center; gap:16px;",
              img(src = "logo_hex2.png", height = "94px"),
              # 플랫폼 이름 (2026-12-01 사용자 결정)
              div(div(style = "font-weight:800; font-size:2.1rem; letter-spacing:0.5px;", "MINDGap"),
                  div(style = "font-size:1.17rem; color:#555;",
                      HTML("<b>M</b>odel-organism <b>IN</b>terspecies <b>D</b>ivergence <b>Gap</b>")))),
  tags$head(
    tags$script(src = "https://cdnjs.cloudflare.com/ajax/libs/3Dmol/2.4.2/3Dmol-min.js"),
    tags$script(HTML(js_3d)),
    tags$script(HTML("
      $(document).on('shiny:recalculating', function(e) {
        var el = e.target;
        if (!el || !/^by_(result|grp)_[a-z]+$/.test(el.id) || el.querySelector('.mg-helix')) return;
        var h = '<div class=\\'mg-helix\\' aria-hidden=\\'true\\'>';
        for (var k = 0; k < 9; k++) { var dl = (-k * 0.18).toFixed(2) + 's'; h += '<div><i style=\\'animation-delay:' + dl + '\\'></i><u style=\\'animation-delay:' + dl + '\\'></u></div>'; }
        el.insertAdjacentHTML('beforeend', h + '</div>');
      });
    ")),
    tags$style(HTML("
      table.dataTable tbody td { vertical-align: middle; }
      table.dataTable thead th { white-space: nowrap; }
      #rank_table td:nth-child(5), #rank_table td:nth-child(6), #rank_table td:nth-child(7),
      #rank_table td:nth-child(8), #rank_table td:nth-child(9) { cursor: pointer; text-decoration: underline dotted; }
      .tag { display:inline-block; padding:1px 8px; border-radius:10px; font-size:12px; color:white; white-space:nowrap; }
      .unk { color:#999; font-weight:700; }
      .real { color:#1f7a4d; font-size:12px; }
      .bar-bg { background:#eee; border-radius:4px; height:12px; width:100%; }
      .bar { height:12px; border-radius:4px; }
      .aln { font-family: monospace; font-size: 12px; line-height: 1.25; white-space: pre; overflow-x: auto;
             max-height: 320px; overflow-y: auto; background:#fafafa; border:1px solid #eee; padding:8px; }
      .mol { width:100%; height:380px; position:relative; border:1px solid #ddd; border-radius:6px; }
      #rank_table, #detail_reports { height: auto !important; }
      /* 결과별 점수·질환군 (ICD) 그림을 그리는 동안: 글자 없이 DNA 이중나선이 돌아간다 (2026-12-05 사용자 선택, 후보 F) */
      [id^=by_result_].recalculating, [id^=by_grp_].recalculating { opacity: 1 !important; position: relative; min-height: 160px; }
      [id^=by_result_].recalculating > img, [id^=by_grp_].recalculating > img { opacity: 0.25; transition: opacity .2s; }
      [id^=by_result_].recalculating::after, [id^=by_result_].recalculating::before { content: none !important; display: none !important; }
      /* 그림 칸 폭을 그림 크기에 맞춰서 이중나선이 그림 가운데에 오게 (2026-12-06) */
      [id^=by_result_]:not([id^=by_result_table]), [id^=by_grp_] { width: fit-content !important; min-width: 200px; flex: 0 0 auto; overflow: visible !important; }
      [id^=by_result_] img, [id^=by_grp_] img { max-width: none !important; }
      .mg-helix { display: none; position: absolute; top: 50px; left: 50%; transform: translateX(-50%); z-index: 10; gap: 7px; height: 60px; align-items: center; }
      .recalculating > .mg-helix { display: flex; }
      .mg-helix div { position: relative; width: 8px; height: 60px; }
      .mg-helix i, .mg-helix u { position: absolute; left: 0; width: 8px; height: 8px; border-radius: 50%; }
      .mg-helix i { background: #534AB7; animation: mg-ha 1.6s ease-in-out infinite; }
      .mg-helix u { background: #1D9E75; animation: mg-hb 1.6s ease-in-out infinite; }
      @keyframes mg-ha { 0%, 100% { top: 0; transform: scale(1); } 50% { top: 52px; transform: scale(.6); } }
      @keyframes mg-hb { 0%, 100% { top: 52px; transform: scale(.6); } 50% { top: 0; transform: scale(1); } }
      /* 휴대폰 (폭 768px 미만): 숫자 상자를 낮고 작게 (2×2) */
      @media (max-width: 767.98px) {
        .mg-counts.bslib-grid { grid-template-columns: 1fr 1fr !important; gap: 8px !important; }
        .mg-counts.bslib-grid > * { grid-column: auto / span 1 !important; }
        .mg-counts .bslib-value-box { height: 72px !important; min-height: 0 !important; margin-bottom: 0 !important; }
        .mg-counts .bslib-value-box .value-box-area { padding: 6px 12px !important; }
        .mg-counts .bslib-value-box .value-box-title { font-size: 0.8rem !important; margin-bottom: 0 !important; }
        .mg-counts .bslib-value-box .value-box-value { font-size: 1.4rem !important; }
        /* 휴대폰: 순위·약 두 열의 왼쪽 고정을 푼다 (2026-12-17 사용자 요청). 화면이 좁아 고정 열이 표를 거의 다 덮었다.
           FixedColumns 4.x 는 칸마다 position: sticky 를 직접 붙이므로 static 으로 덮어쓴다. 컴퓨터 화면은 그대로 고정 */
        #rank_table table.dataTable thead tr > .dtfc-fixed-left,
        #rank_table table.dataTable tbody tr > .dtfc-fixed-left,
        #rank_table table.dataTable tfoot tr > .dtfc-fixed-left { position: static !important; }
        #rank_table div.dtfc-left-top-blocker, #rank_table div.dtfc-right-top-blocker { display: none !important; }
      }
      /* 휴대폰: 필터 여닫는 버튼에 '필터' 글자 */
      @media (max-width: 575.98px) {
        .bslib-sidebar-layout > .collapse-toggle { width: auto !important; min-width: 84px; white-space: nowrap; padding: 4px 12px !important; border: 1px solid #ccc !important; border-radius: 6px; background: #fff; display: flex; align-items: center; gap: 6px; }
        .bslib-sidebar-layout > .collapse-toggle::after { content: '필터'; font-size: 0.95rem; }
      }
      /* 탭 (순위 / 결과별 점수 / 점수 설명) 아래 한 줄 띄우기 */
      .nav-underline { margin-bottom: 1.5rem; }
      /* 열 위 범위 막대: 테마 CSS 때문에 왼쪽·오른쪽 손잡이 막대가 위아래로 두 줄로 쌓이던 것을 한 줄로 */
      #rank_table .noUi-base { position: relative !important; }
      #rank_table .noUi-origin { position: absolute !important; top: 0 !important; bottom: 0 !important; }
      /* scrollX 를 쓰면 DT 가 크기 맞춤용 머리글을 표 안에 하나 더 숨겨 두는데, 그 안의 범위 막대 창도 같이 열려
         막대 창이 두 개 겹쳐 보였다 (2026-12-02 확인). 숨은 머리글의 창은 늘 감춘다. */
      #rank_table .dataTables_scrollBody thead td[data-type] > div:not(.form-group) { display: none !important; }
      #detail_reports .dataTables_scrollBody thead td[data-type] > div:not(.form-group) { display: none !important; }
    "))
  ),
  # 휴대폰에서는 필터를 접어 두고 맨 위 "필터" 버튼으로 연다 (2026-12-11 사용자 선택). 컴퓨터 화면은 그대로 왼쪽에 펼침
  sidebar = sidebar(
    width = 300, open = list(desktop = "open", mobile = "closed"),
    selectInput("sort_by", "정렬 기준", choices = score_cols, selected = "total"),
    radioButtons("sort_dir", NULL, c("높은 순 (쥐와 많이 다름)" = "desc", "낮은 순 (쥐와 비슷)" = "asc"), selected = "desc"),
    # 2026-12-10 사용자 결정: 약-질병을 위에, 기본으로
    radioButtons("unit", "순위표 한 줄", c("약-질병 (점수는 표적 중 최대값)" = "pair", "약-표적-질병" = "tri"), selected = "pair"),
    # 2026-12-11 사용자 요청: 체크하면 아래 필터를 모두 끄고 전체 목록 (기본은 체크 해제). 체크하는 동안 아래 필터는 숨김
    checkboxInput("f_all", "전체 보기 (필터 모두 끔)", FALSE),
    conditionalPanel("!input.f_all",
    textInput("f_target", "표적 (예: IL17A)", ""),
    textInput("f_drug", "약 (예: secukinumab)", ""),
    textInput("f_disease", "질병 (예: psoriasis)", ""),
    # 2026-12-10 사용자 결정: 기본은 허가와 효과 부족 중단만 체크
    checkboxGroupInput("f_result", "임상 결과", choices = res_order, selected = c("허가", "효과 부족 중단")),
    # 2026-12-11 사용자 결정: 체크한 결과 그룹 두 곳 이상에 걸친 약의 모든 줄을 숨김, 기본으로 켬
    checkboxInput("f_noappr", "체크한 결과 그룹 여러 곳에 걸친 약은 제외", TRUE),
    checkboxInput("f_hasm1", "쥐 대응 유전자가 있는 것만", FALSE),
    # 2026-12-12 사용자 결정: 질병 범위가 너무 넓은 쌍 (neoplasm, cancer, adenocarcinoma 등) 은 기본으로 숨긴다
    checkboxInput("f_broad", "질병 범위 넓은 쌍도 보기", FALSE),
    actionButton("reset", "필터 지우기", class = "btn-sm")),
    hr(),
    div(class = "real", if (weighted_m2) "M1은 단백질 전체, M2는 화합물 결합 자리 아미노산의 Grantham 거리(화학적 차이)."
        else "M1은 전체 서열, M2는 화합물 결합 자리의 서열 차이."),
    div(style = "color:#777; font-size:12px;", "M2를 계산할 수 없는 쌍과 아직 분석 전인 M3·M4는 NA(값 없음)."),
    ag_notice_short()
  ),
  navset_underline(
    nav_panel(
      "순위",
      # 휴대폰 (좁은 화면) 에서는 숫자 상자 네 개를 2×2 로, 높이도 낮게 (2026-12-11 사용자 요청). 넓은 화면은 그대로 한 줄 4 개
      layout_columns(
        col_widths = breakpoints(xs = c(6, 6, 6, 6), md = c(3, 3, 3, 3)), fill = FALSE, class = "mg-counts",
        value_box(textOutput("n_rows_label"), textOutput("n_rows"), theme = "primary", height = "110px"),
        value_box("약", textOutput("n_drug"), theme = "secondary", height = "110px"),
        value_box("표적", textOutput("n_target"), theme = "secondary", height = "110px"),
        value_box("질병", textOutput("n_disease"), theme = "secondary", height = "110px")
      ),
      card(card_header("순위표 — 열 위 칸으로 거르기 (숫자는 범위, 글자는 검색). 점수 칸을 누르면 근거 팝업, 줄을 누르면 아래에 자세히"),
           card_body(DTOutput("rank_table", height = "auto"), fillable = FALSE),
           full_screen = TRUE, fill = FALSE),
      uiOutput("detail")
    ),
    nav_panel(
      "결과별 점수",
      uiOutput("col_filter_note"),
      p("고른 정렬 기준 점수를 임상 결과별로 나눠 봄 (왼쪽 필터와 순위표 열 위 칸 필터 적용). 약 종류마다 따로 봄 (항체 표적과 화합물 표적은 점수 수준이 크게 달라 섞으면 비교가 흐려짐)."),
      do.call(navset_pill, lapply(names(type_tabs), function(k) nav_panel(type_tabs[[k]]$label, div(style = "margin-top:12px;",
        tableOutput(paste0("by_result_table_", k)),
        h5(style = "margin-top:16px;", "질환군별 허가 vs 효과 부족 중단 (질환군 10개 + 기타, 키워드·질병분류표 기준)"),
        div(style = "display:flex; flex-wrap:wrap; gap:12px;", imageOutput(paste0("by_grp_", k), height = "auto", width = "auto")))))),
      hr(),
      p(style = "color:#555;", "표: 허가와 효과 부족 중단 두 그룹만. 약수 = 점수가 있는 약 수 (점 하나 = 약 하나: 그 임상 결과 안에서 약에 붙은 표적 점수의 평균). 점수없음 = 표적 점수가 하나도 없는 약 (예: 쥐 대응 유전자 없음)."),
      p(style = "color:#555;", "질환군 그림: 칸 하나 = 질환군 하나 (맨 앞 = 전체 질환). 허가와 효과 부족 중단 두 그룹만 비교함. 점 하나 = 그 질환군 안에서 약 하나 (표적 점수 평균). 별: Wilcoxon 순위합 검정. 질환군 칸들 (전체 질환 칸 제외) 끼리 Benjamini-Hochberg 로 보정한 adj. p, 전체 질환 칸은 검정 1번이라 보정 없는 p (* < 0.05, ** < 0.01, *** < 0.001). 십자가 (†): 보정 전 p < 0.05 이지만 보정 후에는 유의하지 않음 (탐색적, 우연일 수 있음). 표시가 없으면 보정 전에도 유의한 차이 없음. 한 약이 여러 질환군에 들어갈 수 있어 칸끼리 독립이 아니므로 칸 하나씩만 해석할 것. 그림은 고정 크기 PNG (2배 해상도) 라 오른쪽 클릭으로 저장해 쓸 수 있음.",
        br(), "질환군 나누는 법: 암 = 순위표 '암' 칸과 같음 (질병 분류 MONDO 의 neoplasm 아래 + 전암 병변·종양 증후군 23개, cancer_extra.tsv). 약이 종양을 겨냥하는 질병만 암으로 봄 (종양은 사람마다 변이가 달라 쥐-사람 차이와 섞이므로). 암성 통증, 전립선 비대증처럼 정상 조직을 겨냥하는 질병은 암이 아님. 나머지 = OT 질환군 (disease.therapeuticAreas) 이름의 키워드 (예: nervous system, psychiatric -> 신경·정신). 여러 묶음에 맞으면 모두에 넣음. 단 암이면 암에만 넣음. 어디에도 안 맞으면 기타."),
    ),
    nav_panel(
      "점수 설명",
      tags$h5("한 줄 = 약 + 표적 + 질병"),
      tags$ul(
        tags$li("보고서 품질 (ct-validation 논문과 같은 규칙): 중재 연구 (INTERVENTIONAL) 와 임상시험이 아닌 기록 (허가 기관, DailyMed 등) 만. OT 품질 표시 INDIRECT_PRIMARY_PURPOSE, PHASE_IV_NOT_APPROVED 와 WITHDRAWN (환자 등록 전 취소) 임상은 뺌."),
        tags$li("약-질병: Open Targets 26.12 clinical_report 중 약 이름이 1개인 보고서 (위약은 빼고 셈, 복합제 이름은 뺌), 질병 id 가 있는 것. OT 가 질병 id 를 못 붙인 임상시험은 ClinicalTrials.gov 의 MeSH 질병 주제어로 보충. 염 (salt) 형태의 약 id 는 부모 약 id 로 합침."),
        tags$li("약-표적: Open Targets clinical_target. Ensembl 유전자 id 가 있는 표적은 종류와 상관없이 모두 (단백질 유전자 외에 항체 유전자 조각, miRNA 포함. miRNA 표적은 M1·M2 가 NA 일 수 있음)."),
        tags$li(sprintf("보고서 %s → 품질 거르기 %s → 약 이름 1개 %s → 약-질병 %s 쌍 → 약-표적-질병 %s 줄.",
                        format(R$funnel[["reports"]], big.mark = ","), format(R$funnel[["quality"]], big.mark = ","),
                        format(R$funnel[["one_drug"]], big.mark = ","),
                        format(R$funnel[["drug_disease"]], big.mark = ","), format(R$funnel[["triples"]], big.mark = ",")))
      ),
      tags$h5("점수 (0~100, 클수록 사람-쥐가 다름)"),
      tags$table(class = "table table-sm",
        tags$tr(tags$th("모듈"), tags$th("무엇이 비슷한가"), tags$th("단위"), tags$th("점수"), tags$th("근거 팝업")),
        tags$tr(tags$td("M1 서열"), tags$td("단백질 전체의 Grantham 거리 (화학적 차이) 합 ÷ (215 × 사람 위치 수) × 100. M2 와 같은 규칙 (쥐에 없는 자리 215, 비표준 잔기 제외). 쥐 대응이 1:1 이 아니면 후보 중 가장 작은 값. miRNA 는 성숙 miRNA 다른 염기 %"), tags$td("표적"),
                tags$td(span(class = "real", "실제")), tags$td("M1 분포, 서열 정렬 (실제)")),
        tags$tr(tags$td("M2 결합 포켓"), tags$td(if (weighted_m2) "아미노산의 평균 Grantham 거리(화학적 차이) ÷ 215 × 100. 공백은 215, 비표준 잔기는 제외." else "사람 포켓에서 쥐와 다른 아미노산 % (공백 포함)"), tags$td("화합물 x 표적"),
                tags$td("비교 가능한 쌍만 계산"), tags$td("포켓 출처, 사람 서열 위치, 바뀐 아미노산. 입체 구조는 참고용")),
        tags$tr(tags$td("M3 문맥"), tags$td("프로모터·인핸서·ncRNA·중첩 유전자"), tags$td("표적"),
                tags$td("아직 분석 전 (NA)"), tags$td("사람·쥐 주변 유전자와 ortholog 연결 (실제). 조절 서열 보존은 ???")),
        tags$tr(tags$td("M4 GRN"), tags$td("표적 억제 후 하위 경로 (질병 조직 기준)"), tags$td("표적 x 질병"),
                tags$td("아직 분석 전 (NA)"), tags$td("같은 Reactome 경로 유전자와 쥐 대응 유무 (실제). 연결선은 ???")),
        tags$tr(tags$td(strong("통합 점수")), tags$td("M2~M4 를 모듈마다 0~1 백분위로 바꾼 뒤, 값이 있는 모듈끼리 평균 x 100 (M1 서열은 넣지 않음)"),
                tags$td("약 x 표적 x 질병"), tags$td("값이 있는 모듈만 (현재 M2)"), tags$td("모듈별 막대"))
      ),
      tags$h5("AlphaGenome 고지 (M3 문맥)"),
      tags$ul(
        tags$li(strong(ag_notice_en, tags$a(href = ag_terms_url, target = "_blank", ag_terms_url))),
        tags$li("해당하는 값: M3 문맥 점수, 그리고 M3 가 들어간 통합 점수, 순위, 그림 (지금은 M3 가 분석 전이라 NA)."),
        tags$li("가공 내용: 사람과 쥐 서열을 각각 AlphaGenome 에 넣어 나온 예측 결과의 차이로 계산함 (세부 계산 방법은 정해지면 여기에 적음)."),
        tags$li("비상업적 연구용으로만 쓸 수 있음 (상업 조직이나 상업 활동에 쓸 수 없음). AlphaGenome 결과는 이론적 예측이며 임상용이 아님.")
      ),
      tags$h5("임상 결과 (약-질병 단위, 실제 데이터를 아래 규칙으로 나눔)"),
      tags$ul(
        tags$li("허가: 어느 출처에서든 APPROVAL 기록 (ATC, TTD 포함). 허가 출처와 허가 취소 (WITHDRAWAL) 기록은 따로 보여 줌."),
        tags$li("진행 중: 모집 중·진행 중·일시 중지 (SUSPENDED) 인 임상이 있음."),
        tags$li("효과 부족 중단: 멈춘 이유가 'Negative' (효과 부족) 로 분류된 임상이 있음."),
        tags$li("기타 중단: 멈춘 (TERMINATED) 임상이 있음 (이유가 효과 부족이 아니거나 비어 있음)."),
        tags$li("판단 불가: 그 밖 (끝났지만 결과를 알 수 없음. COMPLETED, UNKNOWN 등). 위에서부터 먼저 맞는 것으로 정함."),
        tags$li("결과날짜 칸: 그 결과를 정한 보고서 중 가장 최근 날짜. 효과 부족 중단·기타 중단·진행 중 = 임상 종료일 (ClinicalTrials.gov completion_date. 아직 안 끝난 임상의 예정일이면 '(예정)'), 허가 = 허가 연도 (EMA, PMDA 기록만 연도가 있어 나머지는 빈칸). 판단 불가 = 그 약-질병 쌍의 모든 임상 중 가장 늦은 종료일."),
        tags$li("쥐 판정 칸: 효과 부족 중단 화합물 쌍만 판정함 (PubMed 생쥐 논문 요약을 최신 것부터 읽어 같은 결과가 3번 나오면 멈춤). 효과 있음/없음 = 같은 결과 3번, (약함) = 논문을 다 읽었지만 3번 미달, 엇갈림 = 있음·없음 수가 같음, 판정 불가 = 쓸 수 있는 논문이 없음 (세포·랫드·병용·약물동태 등만 있음), 읽을 논문 없음 = 검색은 됐지만 총설·랫드만 등, 생쥐 논문 없음 = 검색 0편, 판정 제외 = 질병 범위가 넓거나 증상이라 판정하지 않음, 판정 대상 아님 = 화합물로 분류되지 않은 약 (항체·단백질·미상 등) 이라 판정 범위 밖, 미판정 = 아직 판정하지 않은 쌍 (허가 등)."),
        tags$li("쥐 판정 (계획서) 칸: 효과 부족 중단 화합물 쌍에서 그 중단 임상의 ClinicalTrials.gov 계획서 (회사가 올린 PDF) 를 읽고 적힌 동물 실험을 판정함. PubMed 판정과 따로 봄. 효과 있음/없음 = 생쥐 실험이 적혀 있음, 효과 있음 (종 미기재) = 효과는 적혔지만 어떤 동물인지 안 적음, 불분명 = 약 이름이나 질병 모델이 분명하지 않음, 근거 없음 = 유전자 결손·다른 약·약물 작용·독성·랫드만 등, 읽을 수 없음 = 스캔 PDF, 계획서 없음 = 계획서가 공개되지 않음, 판정 대상 아님 = 화합물로 분류되지 않은 약 (항체·단백질·미상 등) 이라 판정 범위 밖, 미판정 = 효과 부족 중단이 아닌 쌍.")
      )
    )
  )
)

# ---- 근거 그림·표 만드는 함수 ----

# M1: 정렬을 색 띠로
plot_align_strip <- function(al) {
  ggplot(al, aes(x = col, y = 1, fill = type)) +
    geom_tile(height = 1) +
    scale_fill_manual(values = c("같음" = "#5b2bb5", "비슷함" = "#b9a3e6", "다름" = "#e0403a", "gap" = "#d9d9d9"), name = NULL) +
    labs(x = "정렬 위치", y = NULL) +
    theme_minimal(base_size = 13, base_family = kr_font) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(), legend.position = "top")
}

# M1: 정렬 글자 (60칸씩)
align_text <- function(al, hname, mname) {
  mid <- ifelse(al$type == "같음", "|", ifelse(al$type == "비슷함", ":", " "))
  out <- character(0)
  for (s in seq(1, nrow(al), by = 60)) {
    e <- min(s + 59, nrow(al))
    hp <- al$hpos[s:e]; mp <- al$mpos[s:e]
    hs <- if (all(is.na(hp))) "" else min(hp, na.rm = TRUE)
    ms <- if (all(is.na(mp))) "" else min(mp, na.rm = TRUE)
    out <- c(out,
             sprintf("%-8s %5s  %s", hname, hs, paste(al$h[s:e], collapse = "")),
             sprintf("%-8s %5s  %s", "", "", paste(mid[s:e], collapse = "")),
             sprintf("%-8s %5s  %s", mname, ms, paste(al$m[s:e], collapse = "")), "")
  }
  paste(out, collapse = "\n")
}

# M3: 사람·쥐 주변 유전자
neighborhood <- function(targetId, win = 5e5) {
  hp <- EV$hpos; mp <- EV$mpos
  t <- hp[hp$id == targetId, ][1, ]
  hc <- (t$start + t$end) / 2
  h <- hp[hp$chr == t$chr & hp$end >= t$start - win & hp$start <= t$end + win, ]
  h$rel <- ((h$start + h$end) / 2 - hc) / 1000
  mg <- prot$mouseGene[prot$targetId == targetId]
  if (length(mg) == 0 || is.na(mg) || !(mg %in% mp$id)) return(list(h = h, m = NULL, links = NULL, t = t))
  tm <- mp[mp$id == mg, ][1, ]
  mc <- (tm$start + tm$end) / 2
  m <- mp[mp$chr == tm$chr & mp$end >= tm$start - win & mp$start <= tm$end + win, ]
  flip <- if (!is.na(t$strand) && !is.na(tm$strand) && t$strand != tm$strand) -1 else 1
  m$rel <- flip * ((m$start + m$end) / 2 - mc) / 1000
  o <- EV$orth[EV$orth$human %in% h$id & EV$orth$mouse %in% m$id, ]
  links <- data.frame(hrel = h$rel[match(o$human, h$id)], mrel = m$rel[match(o$mouse, m$id)],
                      symbol = h$symbol[match(o$human, h$id)])
  list(h = h, m = m, links = links, t = t, tm = tm, flip = flip)
}

biotype_group <- function(b) ifelse(b == "protein_coding", "단백질 유전자",
                              ifelse(b %in% c("lncRNA", "miRNA", "misc_RNA", "snRNA", "snoRNA"), "비번역 RNA", "기타"))

plot_neighborhood <- function(nb, hsym, msym) {
  h <- nb$h; m <- nb$m
  h$sp <- 2; h$grp <- ifelse(h$id == nb$t$id, "표적", biotype_group(h$biotype))
  g <- h[, c("symbol", "rel", "sp", "grp", "start", "end")]
  if (!is.null(m)) {
    m$sp <- 1; m$grp <- ifelse(m$id == nb$tm$id, "표적", biotype_group(m$biotype))
    g <- rbind(g, m[, c("symbol", "rel", "sp", "grp", "start", "end")])
  }
  g$half <- (g$end - g$start) / 2000
  p <- ggplot()
  if (!is.null(nb$links) && nrow(nb$links)) {
    p <- p + geom_segment(data = nb$links, aes(x = hrel, xend = mrel, y = 1.9, yend = 1.1), color = "#9db7d5", alpha = 0.7)
  }
  p + geom_segment(data = g, aes(x = rel - half, xend = rel + half, y = sp, yend = sp, color = grp), linewidth = 5) +
    geom_text(data = g[g$grp %in% c("단백질 유전자", "표적"), ],
              aes(x = rel, y = sp + ifelse(sp == 2, 0.18, -0.18), label = symbol),
              size = 3, check_overlap = TRUE, family = kr_font) +
    scale_color_manual(values = c("표적" = "#e0403a", "단백질 유전자" = "#2f6db5", "비번역 RNA" = "#e0a030", "기타" = "#b0b0b0"), name = NULL) +
    scale_y_continuous(breaks = c(1, 2), labels = c(paste("쥐", msym), paste("사람", hsym)), limits = c(0.6, 2.4)) +
    labs(x = "표적에서의 거리 (kb, 쥐는 표적 방향을 사람에 맞춤)", y = NULL) +
    theme_minimal(base_size = 13, base_family = kr_font) +
    theme(legend.position = "top", panel.grid.minor = element_blank())
}

# M4: 같은 Reactome 경로 유전자 (실제)
grn_nodes <- function(targetId, n = 12) {
  pw <- EV$pathways
  tp <- pw$pathwayId[pw$gene == targetId]
  if (!length(tp)) return(NULL)
  o <- pw[pw$pathwayId %in% tp & pw$gene != targetId, ]
  if (!nrow(o)) return(NULL)
  cnt <- sort(table(o$gene), decreasing = TRUE)
  genes <- head(names(cnt), n)
  data.frame(
    gene = genes, symbol = o$symbol[match(genes, o$gene)], shared = as.integer(cnt[genes]),
    pathways = vapply(genes, function(g) paste(unique(o$pathway[o$gene == g]), collapse = "; "), ""),
    mouse = genes %in% EV$orth$human, stringsAsFactors = FALSE
  )
}

# ---- 동작 ----
server <- function(input, output, session) {

  observeEvent(input$reset, {
    for (f in c("f_target", "f_drug", "f_disease")) updateTextInput(session, f, value = "")
    updateCheckboxGroupInput(session, "f_result", selected = c("허가", "효과 부족 중단"))
    updateCheckboxInput(session, "f_hasm1", value = FALSE)
    updateCheckboxInput(session, "f_noappr", value = TRUE)
    updateCheckboxInput(session, "f_broad", value = FALSE)
  })

  # 왼쪽 필터와 정렬. 약-표적-질병 표 (tri) 와 약-질병 표 (pairs_all) 에 같은 규칙을 쓴다
  #   (약-질병 표의 표적 칸은 표적을 이어 붙인 글자라, 표적 검색은 "그 약의 표적 중 하나라도 맞으면")
  apply_filters <- function(x) {
    if (!isTRUE(input$f_all)) {
    has <- function(col, q) grepl(tolower(trimws(q)), tolower(col), fixed = TRUE)
    if (input$f_target != "") x <- x[has(x$target, input$f_target) | has(x$targetId, input$f_target), ]
    if (input$f_drug != "") x <- x[has(x$drug, input$f_drug) | has(x$drugId, input$f_drug), ]
    if (input$f_disease != "") x <- x[has(x$disease, input$f_disease) | has(x$diseaseId, input$f_disease), ]
    x <- x[x$result %in% input$f_result, ]
    if (isTRUE(input$f_hasm1)) x <- x[!is.na(x$m1), ]
    # 2026-12-12 사용자 결정: 질병 범위가 넓은 쌍은 기본으로 숨긴다 (체크하면 다시 보임)
    if (!isTRUE(input$f_broad) && "broadDisease" %in% names(x)) x <- x[!(!is.na(x$broadDisease) & x$broadDisease), ]
    if (isTRUE(input$f_noappr)) {
      k <- table(res_by_drug$drugId[res_by_drug$result %in% input$f_result])
      x <- x[!x$drugId %in% names(k)[k > 1], ]
    }
    }
    v <- x[[input$sort_by]]
    x <- x[order(if (input$sort_dir == "desc") -v else v, na.last = TRUE), ]
    x$rank <- seq_len(nrow(x))
    x
  }
  filtered <- reactive(apply_filters(tri))   # 그림·결과별 표는 늘 약-표적-질병 줄에서 만든다
  # 순위표에 보일 줄: 고른 단위에 따라
  table_rows <- reactive(if (identical(input$unit, "pair")) apply_filters(pairs_all) else filtered())

  fmt <- function(n) format(n, big.mark = ",")
  output$n_rows_label <- renderText(if (identical(input$unit, "pair")) "약-질병" else "약-표적-질병")
  # 위 숫자 상자는 순위표 열 위 칸 (임상결과, 약종류 등) 으로 거른 결과까지 반영 (2026-12-11 사용자 요청).
  #   rows_all = 열 위 칸과 검색으로 거르고 남은 줄 번호 (DT 가 알려 줌)
  shown_rows <- reactive({
    x <- table_rows(); i <- input$rank_table_rows_all
    if (is.null(i)) x else x[i[i <= nrow(x)], ]
  })
  output$n_rows <- renderText(fmt(nrow(shown_rows())))
  # 결과별 점수 그림도 순위표 열 위 칸으로 거르고 남은 줄만 쓴다 (2026-12-11 사용자 결정, 늘 적용 + 안내 문구).
  #   약-질병 단위면 남은 약-질병 쌍의 표적 줄 (tri) 을 쓴다. 글자를 칠 때마다 다시 그리지 않도록 0.6초 기다림
  col_filtered <- reactive({ i <- input$rank_table_rows_all; !is.null(i) && length(i) < nrow(table_rows()) })
  plot_rows <- reactive({
    x <- filtered(); if (!col_filtered()) return(x)
    s <- shown_rows()
    if (identical(input$unit, "pair")) x[paste(x$drugId, x$diseaseId) %in% paste(s$drugId, s$diseaseId), ] else s
  })
  plot_rows_d <- debounce(plot_rows, 600)
  output$col_filter_note <- renderUI({
    if (!col_filtered()) return(NULL)
    div(style = "background:#fff4d6; border:1px solid #e8c766; border-radius:6px; padding:6px 10px; margin-bottom:8px;",
        sprintf("순위표 열 위 칸 필터 적용 중: %s줄 중 %s줄로 그림. 점수 범위로 거르면 분포가 잘려 비교가 의미 없음.",
                fmt(nrow(table_rows())), fmt(nrow(shown_rows()))))
  })
  output$n_drug <- renderText(fmt(length(unique(shown_rows()$drugId))))
  output$n_target <- renderText(fmt(length(unique(unlist(strsplit(shown_rows()$targetId, ", ", fixed = TRUE))))))
  output$n_disease <- renderText(fmt(length(unique(shown_rows()$diseaseId))))

  # 표에 보일 칸. 글자 목록 칸 (임상결과, 허가출처, 암) 은 factor 라서 열 위에서 목록으로 고른다.
  # factor 의 선택지는 전체 자료 기준으로 고정 (왼쪽 필터로 줄이 줄어도 선택지는 그대로)
  show_df <- function(x) data.frame(
    순위 = x$rank,
    약 = x$drug, 표적 = x$target, 질병 = x$disease,
    `통합` = x$total, `M1 서열` = x$m1, `M2 결합 포켓` = x$m2, `M3 문맥` = x$m3, `M4 GRN` = x$m4,
    임상결과 = factor(x$result, res_order),
    # 임상결과를 정한 보고서 중 가장 최근 날짜 (2026-12-11 사용자 요청). 중단·진행 중 = 종료일 (예정일이면 "(예정)"), 허가 = 연도 (EMA, PMDA 만)
    결과날짜 = x$resultDate,
    # 쥐 실험 판정 (2026-12-13 사용자 요청). 효과 부족 중단 화합물 쌍만 판정함. 나머지는 "미판정"
    `쥐 판정` = factor(if (is.null(x$mouseVerdict)) "미판정" else x$mouseVerdict, mouse_levels),
    # 임상 계획서 (ClinicalTrials.gov) 에 적힌 동물 실험 근거 (2026-12-13 사용자 요청). PubMed 판정과 따로 둔다
    `쥐 판정 (계획서)` = factor(if (is.null(x$protocolVerdict)) "미판정" else x$protocolVerdict, protocol_levels),
    허가출처 = factor(ifelse(x$approvalSources == "", "(없음)", x$approvalSources), source_levels),
    # 약 단위: 어느 질병에서든 허가 = 예, 허가 취소 기록 = WITHDRAWAL (2026-12-10 사용자 요청)
    `약 허가` = factor(x$drugApproval, appr_levels),
    표적수 = x$nTargets,
    # 모든 질병이 OT disease 표에 있어 암 여부를 알 수 없는 줄은 없다 (그래서 "예"/"아니오" 두 가지만)
    암 = factor(ifelse(x$isCancer %in% TRUE, "예", "아니오"), c("예", "아니오")),
    # 질환군 10개 (키워드, 질병분류표 기준. 2026-12-06 사용자 요청). 여러 묶음이면 "; " 로 이음. 열 위 칸에 글자로 검색
    질환군 = gsub("(^|; )\\d+ ", "\\1", x$group10),
    # 약 종류 (OT drug_molecule.drugType, ChEMBL. 2026-12-07 사용자 요청). 열 위 칸에서 골라 거르기
    약종류 = factor(dtype_ko[ifelse(is.na(x$drugType), "Unknown", x$drugType)], unique(dtype_ko)),
    # 같은 약의 바로 위·아래 질환과 그 결과 (표시만, 결과는 옮기지 않음). 열 위 칸에 글자로 검색 (2026-12-04 사용자 요청)
    상위질환 = x$parentDiseases, 하위질환 = x$childDiseases,
    check.names = FALSE
  )

  # 표는 처음에 한 번만 그리고, 왼쪽 필터가 바뀌면 줄만 바꾼다 (replaceData).
  # 다시 그리면 열 위 범위 막대가 겹쳐 생기고, 범위가 지금 줄에 맞춰 줄어든다.
  output$rank_table <- renderDT({
    show <- show_df(isolate(table_rows()))
    datatable(show, rownames = FALSE, selection = "single", escape = TRUE, filter = "top",
              extensions = "FixedColumns", fillContainer = FALSE,
              options = list(pageLength = 15, scrollX = TRUE, ordering = TRUE, searching = TRUE,
                             # 가로로 넘겨도 순위, 약 두 열만 왼쪽에 고정 (2026-12-08 사용자 요청. 전에는 표적, 질병까지 4 열)
                             fixedColumns = list(leftColumns = 2),
                             # 점수 칸: 소수 둘째 자리까지, 값이 없으면 "NA" 라고 보이게 (2026-12-02 사용자 요청)
                             columnDefs = list(list(className = "dt-right", targets = 4:8,
                                                    render = JS("function(d, type) {",
                                                                "  var na = (d === null || d === '' || d === 'NA');",
                                                                "  if (type !== 'display') return na ? null : d;",
                                                                "  return na ? '<span style=\"color:#999;\">NA</span>' : Number(d).toFixed(2);",
                                                                "}"))))) |>
      formatStyle("통합", background = styleColorBar(c(0, 100), "#cdbaf0"),
                  backgroundSize = "95% 70%", backgroundRepeat = "no-repeat", backgroundPosition = "center",
                  fontWeight = "bold") |>
      formatStyle("M1 서열", background = styleColorBar(c(0, 100), "#b9d3f2"),
                  backgroundSize = "95% 70%", backgroundRepeat = "no-repeat", backgroundPosition = "center") |>
      formatStyle("임상결과", color = "white", fontSize = "12px",
                  backgroundColor = styleEqual(res_order, unname(res_color[res_order])))
  }, server = TRUE)

  rank_proxy <- dataTableProxy("rank_table")
  observeEvent(table_rows(), {
    replaceData(rank_proxy, show_df(table_rows()), resetPaging = TRUE, rownames = FALSE, clearSelection = "all")
  }, ignoreInit = TRUE)

  # 표의 i 번째 줄 -> 약-표적-질병 한 줄. 약-질병 표면 그 점수 (module) 가 나온 표적의 줄
  as_triple <- function(i, module = "total") {
    r <- table_rows()[i, ]
    if (identical(input$unit, "pair")) tri[r[[paste0("rep_", module)]], ] else r
  }

  # ---- 줄 선택 -> 아래 자세히 ----
  chosen <- reactive({
    i <- input$rank_table_rows_selected
    if (length(i) == 0) return(NULL)
    as_triple(i)
  })

  bar <- function(v, col, na_text = "값 없음 (쥐 대응 없음)") {
    if (is.na(v)) return(span(class = "unk", na_text))
    div(style = "display:flex; align-items:center; gap:8px;",
        div(class = "bar-bg", div(class = "bar", style = sprintf("width:%s%%; background:%s;", v, col))),
        span(style = "min-width:40px; text-align:right;", sprintf("%.2f", v)))
  }

  fmm_table <- function(r) {
    fmm_row <- function(name, v, col, note, na_text = "값 없음 (쥐 대응 없음)")
      tags$tr(tags$td(name), tags$td(style = "width:55%;", bar(v, col, na_text)), tags$td(note))
    tags$table(class = "table table-sm",
      fmm_row(strong("통합 점수"), r$total, "#5b2bb5", "", "???"),
      fmm_row("M1 서열", r$m1, "#1f6fd1",
              if (is.na(r$m1)) "" else span(class = "real", sprintf("실제: 쥐 %s, %s", r$mouseGene, r$m1Basis))),
      fmm_row("M2 결합 포켓", r$m2, "#e0a030", "", "미산출 (M2 칸에서 사유 확인)"),
      fmm_row("M3 유전체 문맥", r$m3, "#e0a030", "", "???"),
      fmm_row("M4 GRN", r$m4, "#e0a030", "", "???")
    )
  }

  output$detail <- renderUI({
    r <- chosen()
    if (is.null(r)) return(NULL)
    tagList(
      layout_columns(
        col_widths = c(6, 6),
        card(
          card_header(sprintf("Failure Mode Matrix: %s → %s → %s", r$drug, r$target, r$disease)),
          fmm_table(r),
          p(style = "font-size:0.85rem; color:#666;",
            sprintf("약 종류 %s, 이 약의 표적 %d개. 질병 분야: %s%s.", r$drugType, r$nTargets,
                    ifelse(is.na(r$therapeuticArea), "-", r$therapeuticArea), ifelse(r$isCancer %in% TRUE, " (암)", "")))
        ),
        card(
          card_header(span("임상 결과: ", span(class = "tag", style = sprintf("background:%s;", res_color[[r$result]]), r$result))),
          tags$ul(
            tags$li(sprintf("허가 출처: %s%s", ifelse(r$approvalSources == "", "없음", r$approvalSources),
                            ifelse(is.na(r$approvalYear), "", sprintf(" (가장 이른 기록 %s년)", r$approvalYear)))),
            if (r$withdrawal) tags$li(strong("허가 취소 (WITHDRAWAL) 기록 있음")),
            tags$li(sprintf("가장 높은 임상 단계: %s", ifelse(r$bestPhase == "", "-", r$bestPhase))),
            tags$li(sprintf("효과 부족으로 중단된 임상: %s", ifelse(r$negativeTrials == "", "없음", r$negativeTrials))),
            if (!is.null(r$relatedDiseases) && r$relatedDiseases != "")
              tags$li(sprintf("같은 약의 상위·하위 질환 (결과는 따로 판정, 옮기지 않음): %s", r$relatedDiseases)),
            tags$li(sprintf("보고서 %d건 (아래 표)", r$nReports))
          )
        )
      ),
      card(card_header("원본 보고서 (약-질병)"),
           card_body(DTOutput("detail_reports", height = "auto"), fillable = FALSE))
    )
  })

  output$detail_reports <- renderDT({
    r <- chosen(); req(r)
    rp <- reports[reports$drugId == r$drugId & reports$diseaseId == r$diseaseId, ]
    link <- ifelse(is.na(rp$url) | rp$url == "", rp$reportId, sprintf('<a href="%s" target="_blank">%s</a>', rp$url, rp$reportId))
    short <- function(s) ifelse(is.na(s), "", ifelse(nchar(s) > 120, paste0(substr(s, 1, 120), "…"), s))
    datatable(data.frame(보고서 = link, 단계 = rp$stage, 출처 = rp$source,
                         trialPhase = rp$trialPhase, trialOverallStatus = rp$trialOverallStatus,
                         trialWhyStopped = rp$trialWhyStopped, trialStopReasonCategories = rp$trialStopReasonCategories,
                         연도 = rp$year, 제목 = short(rp$title), check.names = FALSE),
              rownames = FALSE, escape = FALSE, fillContainer = FALSE, filter = "top",
              options = list(pageLength = 5, scrollX = TRUE))
  })

  # ---- 점수 칸 클릭 -> 근거 팝업 ----
  pop <- reactiveVal(NULL)   # list(row = 고른 줄, module = "m1".."m4"/"total")

  observeEvent(input$rank_table_cell_clicked, {
    info <- input$rank_table_cell_clicked
    if (length(info) == 0 || is.null(info$col)) return()
    module <- c("4" = "total", "5" = "m1", "6" = "m2", "7" = "m3", "8" = "m4")[as.character(info$col)]
    if (is.na(module)) return()
    r <- as_triple(info$row, module)
    pop(list(row = r, module = module))
    showModal(modal_for(r, module))
    if (module == "m2") send_3d(r)
  })

  # 팝업에서 쓰는 정렬 (표적마다 한 번만 계산)
  aln_cache <- new.env()
  get_alignment <- function(targetId) {
    if (!is.null(aln_cache[[targetId]])) return(aln_cache[[targetId]])
    p <- prot[prot$targetId == targetId, ]
    if (nrow(p) == 0 || is.na(p$humanSeq) || is.na(p$mouseSeq)) return(NULL)
    al <- align_pair(p$humanSeq, p$mouseSeq)
    aln_cache[[targetId]] <- al
    al
  }

  # 3D 그림에 표시할 포켓 아미노산 (2026-12-08 수정: 전에는 빈 목록을 보내서 포켓이 안 보였음).
  #   사람 = M2 근거의 UniProt 위치, 쥐 = 사람-쥐 정렬로 옮긴 위치 (쥐에 대응 아미노산이 없는 공백은 표시 못 함),
  #   PDB 쌍 = 그 결정 구조 사슬의 저자 번호 (prepare_rank_data.R 에서 계산). 같음 / 다름 = 쥐와 같은 아미노산인지.
  #   목록은 as.list 로 보낸다 (길이 1 이면 JSON 배열이 아닌 숫자 하나로 가는 것을 막음).
  pocket_for_3d <- function(r) {
    out <- list(h_same = list(), h_diff = list(), m_same = list(), m_diff = list(), pdb = NULL)
    ev <- R$m2Evidence
    if (is.null(ev)) return(out)
    i <- match(paste(r$drugId, r$targetId, sep = "|"), rownames(ev))
    if (is.na(i) || is.na(ev$positions[i])) return(out)
    e <- ev[i, ]
    spl <- function(x) if (is.null(x) || is.na(x) || x == "") integer(0) else as.integer(strsplit(x, " ", fixed = TRUE)[[1]])
    pos <- spl(e$positions)
    chg <- if (is.na(e$changes)) integer(0) else
      as.integer(sub("^.([0-9]+).$", "\\1", strsplit(e$changes, " ", fixed = TRUE)[[1]]))
    hs <- setdiff(pos, chg); hd <- intersect(pos, chg)
    out$h_same <- as.list(hs); out$h_diff <- as.list(hd)
    al <- get_alignment(r$targetId)
    if (!is.null(al)) {
      to_mouse <- function(x) { m <- al$mpos[match(x, al$hpos)]; as.list(m[!is.na(m)]) }
      out$m_same <- to_mouse(hs); out$m_diff <- to_mouse(hd)
    }
    if (identical(e$pocket_source, "PDB") && !is.null(e$pdb) && !is.na(e$pdb))
      out$pdb <- list(pdb = e$pdb, chain = e$pdb_chain, ccd = e$ccd, lchain = e$ligand_chain,
                      same = as.list(spl(e$pdb_same)), diff = as.list(spl(e$pdb_diff)))
    out
  }

  send_3d <- function(r) {
    p <- prot[prot$targetId == r$targetId, ]
    if (nrow(p) == 0) return()
    pk <- pocket_for_3d(r)
    if (!is.na(p$humanUniprot))
      session$sendCustomMessage("show3d", list(div = "mol_h", acc = p$humanUniprot, base = "#c9c3e6", same = pk$h_same, diff = pk$h_diff))
    if (!is.na(p$mouseUniprot))
      session$sendCustomMessage("show3d", list(div = "mol_m", acc = p$mouseUniprot, base = "#bcd6f0", same = pk$m_same, diff = pk$m_diff))
    if (!is.null(pk$pdb))
      session$sendCustomMessage("show3d_pdb", c(list(div = "mol_pdb"), pk$pdb))
  }

  unk <- function() span(class = "unk", "???")

  m2_details <- function(r) {
    ev <- R$m2Evidence
    if (is.null(ev)) return(p("결합 자리 근거가 없는 이전 순위 자료."))
    i <- match(paste(r$drugId, r$targetId, sep = "|"), rownames(ev))
    if (is.na(i)) return(p(if (isTRUE(r$drugType == "Small molecule"))
      "이 화합물·표적 쌍에는 M2 자료가 없음." else "M2 계산 대상이 아님. 현재는 저분자 화합물만 비교함."))
    e <- ev[i, ]
    source_label <- if (is.na(e$pocket_source)) "없음" else switch(e$pocket_source,
      PDB = "PDB (같은 약물이 결합한 사람 실험 구조)",
      predicted = "P2Rank (사람 단백질에서 예측한 1순위 자리)", e$pocket_source)
    reason <- switch(e$status, ok = NULL, no_mouse = "자료에서 대응하는 쥐 단백질을 확인하지 못함.",
      no_pocket = "사람 결합 자리를 찾지 못함.", no_sequence = "비교할 단백질 서열이 없음.",
      low_plddt = "예측 포켓의 절반 이상이 AlphaFold 신뢰도가 낮은 (pLDDT 50 미만) 아미노산이거나, 빼고 남은 아미노산이 5개 미만이라 점수를 내지 않음.",
      too_long = "서열 정렬의 길이 한도를 넘음.", pdb_not_mapped = "실험 자리의 사람 서열 위치를 대응시키지 못함.",
      no_standard_residues = "비표준 아미노산을 제외하면 거리 계산에 쓸 자리가 없음.",
      "점수를 계산할 수 없음.")
    compared <- e$status %in% c("ok", "no_standard_residues")
    changed <- if (compared && !is.na(e$changes)) {
      x <- strsplit(e$changes, " ", fixed = TRUE)[[1]]
      if (weighted_m2) {
        distances <- strsplit(as.character(e$change_distances), " ", fixed = TRUE)[[1]]
        distances[distances == "excluded"] <- "제외 (비표준)"
      }
      tags$table(class = "table table-sm", tags$thead(tags$tr(tags$th("사람 위치"), tags$th("사람"), tags$th("쥐"),
        if (weighted_m2) tags$th("Grantham 거리"))),
        tags$tbody(lapply(seq_along(x), function(j) {
          a <- x[j]
          tags$tr(tags$td(substr(a, 2, nchar(a) - 1)), tags$td(substr(a, 1, 1)), tags$td(substring(a, nchar(a))),
                  if (weighted_m2) tags$td(distances[j]))
        })))
    } else if (e$status == "ok") p("바뀐 아미노산이 없음.") else p("비교 결과 없음")
    tagList(
      p(strong("포켓 출처: "), source_label),
      if (e$status == "ok" && weighted_m2) p(strong(sprintf("M2 점수 (Grantham): %.2f / 100", r$m2)),
        sprintf(" = 거리 합 %d ÷ (215 × 사용한 위치 %d개) × 100", e$grantham_sum, e$n_used))
      else if (e$status == "ok") p(strong(sprintf("M2 점수 (기존 차이율): %.2f%%", r$m2)))
      else p(strong("M2 점수: NA (미산출). "), reason),
      if (weighted_m2 && compared) p(sprintf("기존 차이율: %.2f%% (전체 %d개 중 %d개 다름). 비표준 잔기 제외: %d개.",
        e$m2_pct, e$n_pocket, e$n_pocket - e$n_same, e$n_excluded)),
      p(strong("사람 포켓 위치 (UniProt 서열 번호): "),
        if (is.na(e$positions)) "확인된 위치 없음" else e$positions),
      h6("바뀐 아미노산 (사람 → 쥐)"), changed,
      p(class = "text-muted", if (weighted_m2) "Grantham 거리는 두 아미노산의 화학적 차이. 같은 잔기는 0. 쥐 서열의 - 는 공백이며 215로 셈. 비표준 잔기는 거리 합과 분모에서 모두 제외함."
        else "쥐 서열의 - 는 대응 아미노산이 없는 공백. 점수에는 차이로 포함함.")
    )
  }

  modal_for <- function(r, module) {
    head_line <- sprintf("%s → %s → %s", r$drug, r$target, r$disease)
    p <- prot[prot$targetId == r$targetId, ]
    body <- switch(module,
      total = tagList(fmm_table(r), p("모듈 이름의 점수 칸을 누르면 그 모듈의 근거를 볼 수 있음.")),
      m1 = if (r$targetId %in% MIR$targetId) {
        m <- MIR[MIR$targetId == r$targetId, ][1, ]
        tagList(
          p(span(class = "real", "실제 데이터. "),
            sprintf("%s 는 miRNA 라 단백질 대신 기능을 하는 성숙 miRNA (miRBase) 서열로 비교함. 5' 끝에 맞춰 짧은 쪽 길이만큼 글자별로 비교: 동일성 %.2f%% (M1 점수 = 100 - 동일성). Ensembl 전구체 (헤어핀) 기준 값은 %.2f%%.",
                    r$target, m$identity, m$ensemblIdentity)),
          p(strong("seed region (2~8번째 염기): "),
            sprintf("사람 %s / 쥐 %s → %s", m$seedHuman, m$seedMouse, ifelse(m$seedSame, "같음 (붙는 표적 mRNA 가 거의 같을 것)", "다름 (붙는 표적 mRNA 가 달라질 수 있음)"))),
          mirna_html(m),
          p(style = "font-size:0.85rem; color:#555;", "노란 칸 = seed region, 빨간 글자 = 사람과 쥐가 다른 염기, | = 같은 염기. 3' 끝 길이 차이는 miRBase 주석 차이라 세지 않음.")
        )
      } else tagList(
        p(span(class = "real", "실제 데이터. "),
          if (is.na(r$m1)) "이 표적은 Ensembl 에 쥐 대응 유전자가 없거나 (또는 단백질이 너무 길어) 점수가 없음." else {
            g <- M1G[M1G$targetId == r$targetId, ][1, ]
            sprintf("M1 = 100 x Grantham 거리 합 %s / (215 x 사람 위치 %s개) = %.2f (같은 아미노산 0, 쥐에 없는 자리 215, M2 와 같은 규칙). 사람 %s 와 쥐 %s (%s%s). 다른 아미노산 %.2f%% (Ensembl 동일성 기준 예전 값 %.2f). 임상 약의 표적 %s개 중 상위 %.1f%% (클수록 다름).",
                    format(g$grantham_sum, big.mark = ","), format(g$n_used, big.mark = ","), r$m1, r$target, r$mouseGene, g$mouseSeqSource,
                    ifelse(g$orthologyType %in% "ortholog_one2one", ", 1:1 대응", sprintf(", 1:1 대응 아님: 후보 %d개 중 M1 이 가장 작은 것", g$nCandidates)),
                    g$pct_diff, r$m1_pct, format(length(target_m1), big.mark = ","), 100 * mean(target_m1 >= r$m1))
          }),
        plotOutput("m1_hist", height = "220px"),
        h6(sprintf("서열 정렬: 사람 %s vs 쥐 %s (M1 을 계산한 서열, BLOSUM62)", r$target, ifelse(r$mouseGene == "", "-", r$mouseGene))),
        uiOutput("m1_aln_summary"),
        plotOutput("m1_strip", height = "120px"),
        uiOutput("m1_aln_text")
      ),
      m2 = tagList(
        m2_details(r),
        # 약 2D 구조식 (2026-12-08 사용자 요청). ChEMBL 이 그린 그림을 보는 사람의 브라우저가 바로 받는다.
        h6(sprintf("약 구조식: %s (%s)", r$drug, r$drugId)),
        tags$img(src = sprintf("https://www.ebi.ac.uk/chembl/api/data/image/%s.svg", r$drugId),
                 alt = paste(r$drug, "2D 구조식"), style = "max-width:100%; height:220px; border:1px solid #eee; border-radius:6px;",
                 onerror = "this.outerHTML='<p style=\"color:#999;\">ChEMBL 에서 구조식을 불러오지 못함.</p>'"),
        p(style = "font-size:0.8rem; color:#777;", "그림: ChEMBL"),
        # PDB 쌍: 그 약이 실제로 붙은 결정 구조 (2026-12-08 사용자 요청)
        {
          ev <- R$m2Evidence
          ei <- if (is.null(ev)) NA else match(paste(r$drugId, r$targetId, sep = "|"), rownames(ev))
          if (!is.na(ei) && identical(ev$pocket_source[ei], "PDB") && !is.null(ev$pdb) && !is.na(ev$pdb[ei])) tagList(
            h6(sprintf("실제 결정 구조: PDB %s (사슬 %s, 약 코드 %s%s)", toupper(ev$pdb[ei]), ev$pdb_chain[ei], ev$ccd[ei],
                       ifelse(is.na(ev$pdb_resolution[ei]), "", sprintf(", 해상도 %s Å", ev$pdb_resolution[ei])))),
            p(style = "font-size:0.85rem; color:#555;",
              "초록 막대 = 약, 보라 막대 = 포켓 아미노산 중 쥐와 같은 것, 빨강 막대 = 쥐와 다른 것. 구조: RCSB PDB. ",
              tags$a(href = sprintf("https://www.rcsb.org/structure/%s", toupper(ev$pdb[ei])), target = "_blank", "RCSB 에서 보기")),
            div(id = "mol_pdb", class = "mol", "구조를 불러오는 중..."))
        },
        h6("AlphaFold 3D 구조 (사람 / 쥐)"),
        p(style = "font-size:0.85rem; color:#555;",
          "보라 막대 = 포켓 아미노산 중 쥐와 같은 것, 빨강 막대 = 쥐와 다른 것 (쥐 그림은 정렬로 옮긴 같은 자리. 쥐에 대응 아미노산이 없는 자리는 표시되지 않음). ",
          "마우스로 돌리고 확대할 수 있음. 입체 모양은 M2 점수에 사용하지 않음."),
        layout_columns(col_widths = c(6, 6),
          div(h6(sprintf("사람 %s (%s)", r$target, ifelse(is.na(p$humanUniprot), "UniProt 없음", p$humanUniprot))),
              div(id = "mol_h", class = "mol", "구조를 불러오는 중...")),
          div(h6(sprintf("쥐 %s (%s)", ifelse(is.na(p$mouseSymbol), "-", p$mouseSymbol), ifelse(is.na(p$mouseUniprot), "UniProt 없음", p$mouseUniprot))),
              if (is.na(p$mouseUniprot)) p("쥐 UniProt 서열이 없어 구조를 띄울 수 없음.")
              else div(id = "mol_m", class = "mol", "구조를 불러오는 중...")))
      ),
      m3 = tagList(
        p(span(class = "real", "주변 유전자 위치와 사람-쥐 ortholog 연결선은 실제 (Ensembl 116, Open Targets). "), "M3 점수: ", unk()),
        uiOutput("m3_text"),
        plotOutput("m3_plot", height = "330px"),
        h6("조절 서열 보존"),
        p(unk()),
        ag_notice_short()
      ),
      m4 = tagList(
        p(span(class = "real", "표적과 같은 Reactome 경로에 있는 유전자 (공유 경로가 많은 순서로 12개) 와 쥐 대응 유무는 실제. "), "M4 점수: ", unk()),
        h6("조절 네트워크 (사람 vs 쥐)"),
        p(unk()),
        h6("같은 경로 유전자"),
        tableOutput("m4_table")
      )
    )
    modalDialog(title = paste0(score_label[[module]], ": ", head_line), body, size = "xl", easyClose = TRUE,
                footer = modalButton("닫기"))
  }

  # 팝업 안 그림·표
  output$m1_hist <- renderPlot({
    s <- pop(); req(s, s$module == "m1", !is.na(s$row$m1), !(s$row$targetId %in% MIR$targetId))
    ggplot(data.frame(x = target_m1), aes(x)) +
      geom_histogram(binwidth = 1, fill = "#9db7d5", color = "white", boundary = 0) +
      geom_vline(xintercept = s$row$m1, color = "#e0403a", linewidth = 1) +
      annotate("text", x = s$row$m1, y = Inf, label = sprintf(" %s %.2f", s$row$target, s$row$m1),
               hjust = 0, vjust = 1.5, color = "#e0403a", family = kr_font) +
      labs(x = "M1 (Grantham 가중, 클수록 다름) — 임상 약의 표적", y = "표적 수") +
      theme_minimal(base_size = 13, base_family = kr_font)
  })
  # M1 정렬 그림은 M1 을 계산한 서열로 (1:1 이 아니면 고른 쥐 후보, Swiss-Prot 이 없으면 Ensembl 서열)
  m1_al <- reactive({ s <- pop(); req(s, s$module == "m1"); g <- M1G[M1G$targetId == s$row$targetId, ]
    if (!nrow(g) || is.na(g$humanSeqUsed[1]) || is.na(g$mouseSeqUsed[1])) return(NULL); align_pair(g$humanSeqUsed[1], g$mouseSeqUsed[1]) })
  output$m1_aln_summary <- renderUI({
    al <- m1_al()
    if (is.null(al)) return(p("쥐 서열이 없거나 너무 길어서 정렬을 보여 줄 수 없음."))
    hl <- sum(!is.na(al$hpos)); n <- table(factor(al$type, c("같음", "비슷함", "다름", "gap")))
    p(sprintf("정렬 길이 %d, 사람 %d / 쥐 %d 아미노산. 같음 %d (사람 길이의 %.1f%%), 비슷함 %d, 다름 %d, gap %d.",
              nrow(al), hl, sum(!is.na(al$mpos)), n[["같음"]], 100 * n[["같음"]] / hl, n[["비슷함"]], n[["다름"]], n[["gap"]]))
  })
  output$m1_strip <- renderPlot({ al <- m1_al(); req(al); plot_align_strip(al) })
  output$m1_aln_text <- renderUI({
    al <- m1_al(); req(al)
    s <- pop()$row
    div(class = "aln", align_text(al, paste0("사람 ", s$target), "쥐"))
  })

  m3_nb <- reactive({ s <- pop(); req(s, s$module == "m3"); neighborhood(s$row$targetId) })
  output$m3_text <- renderUI({
    nb <- m3_nb()
    if (is.null(nb$m)) return(p("쥐 대응 유전자의 위치가 없어 사람 쪽만 보여 줌."))
    hpc <- nb$h[nb$h$biotype == "protein_coding" & nb$h$id != nb$t$id, ]
    kept <- sum(hpc$id %in% EV$orth$human[EV$orth$mouse %in% nb$m$id])
    p(sprintf("앞뒤 500 kb: 사람 유전자 %d개 (단백질 %d), 쥐 유전자 %d개. 사람 쪽 단백질 유전자 %d개 중 %d개는 쥐에서도 같은 근처에 있음 (연결선).",
              nrow(nb$h) - 1, nrow(hpc), nrow(nb$m) - 1, nrow(hpc), kept))
  })
  output$m3_plot <- renderPlot({
    nb <- m3_nb(); s <- pop()$row
    plot_neighborhood(nb, s$target, ifelse(is.na(s$mouseGene) || s$mouseGene == "", "-", s$mouseGene))
  })
  m4_data <- reactive({
    s <- pop(); req(s, s$module == "m4")
    nodes <- grn_nodes(s$row$targetId)
    if (is.null(nodes)) return(NULL)
    list(nodes = nodes)
  })
  output$m4_table <- renderTable({
    g <- m4_data()
    validate(need(!is.null(g), "이 표적은 Reactome 경로 정보가 없음."))
    data.frame(유전자 = g$nodes$symbol, 공유경로수 = g$nodes$shared,
               쥐대응 = ifelse(g$nodes$mouse, "있음", "없음"),
               경로 = ifelse(nchar(g$nodes$pathways) > 110, paste0(substr(g$nodes$pathways, 1, 110), "…"), g$nodes$pathways),
               check.names = FALSE)
  })

  # ---- 결과별 점수 ----
  # 2026-12-05 사용자 요청: 순서 허가, 효과 부족 중단, 기타 중단, 진행 중, 판단 불가 / 유의한 차이는 p 값과 함께 표시 / 질환군별 그림 추가
  # 통계: 두 결과씩 Wilcoxon 순위합 검정 (양측), 10쌍을 BH 로 보정. 보정 p < 0.05 인 쌍만 괄호와 p 값으로 표시.
  # 점 하나 = 약 하나 (2026-12-05 사용자 결정): 임상 결과 (와 질환군) 안에서 약마다 그 약의 표적 점수 평균 하나.
  #   같은 약이 다른 임상 결과에도 있으면 그 결과 칸에도 따로 들어간다. 점수가 있는 표적만 평균한다.
  plot_order <- c("허가", "효과 부족 중단", "기타 중단", "진행 중", "판단 불가")
  # by: 칸을 나눌 열 ("; " 로 이은 값). therapeuticAreas (OT 질환군), icd10, icd11. 비어 있으면 none 칸
  score_d <- function(x, by_area = FALSE, by = if (by_area) "therapeuticAreas" else NULL, none = "(질환군 없음)") {
    d <- data.frame(result = factor(x$result, plot_order), drugId = x$drugId, targetId = x$targetId, v = x[[input$sort_by]],
                    panel = if (!is.null(by)) ifelse(is.na(x[[by]]), none, x[[by]]) else "전체")
    # 질환군별: 질병이 속한 질환군 (장) 모두에 넣는다. 한 질병이 여러 칸에 나온다 (2026-12-05 사용자 결정)
    if (!is.null(by)) { a <- strsplit(d$panel, "; ", fixed = TRUE); d <- d[rep(seq_len(nrow(d)), lengths(a)), ]; d$panel <- unlist(a) }
    d <- d[!is.na(d$v) & !is.na(d$result), ]
    if (nrow(d) == 0) return(data.frame(result = factor(character(0), plot_order), drugId = character(0), panel = character(0), v = numeric(0), x = integer(0)))
    # 약마다 표적 점수 평균 (같은 표적은 한 번만). 속도 때문에 aggregate 대신 rowsum (2026-12-06)
    d <- d[!duplicated(paste(d$result, d$drugId, d$targetId, d$panel, sep = "\r")), ]
    k <- paste(d$result, d$drugId, d$panel, sep = "\r")
    sm <- rowsum(d$v, k); cn <- rowsum(rep(1, nrow(d)), k)
    first <- !duplicated(k)
    d <- data.frame(result = d$result[first], drugId = d$drugId[first], panel = d$panel[first],
                    v = (sm / cn)[match(k[first], rownames(sm)), 1])
    d$result <- factor(d$result, plot_order)
    d$x <- as.integer(d$result)
    d
  }
  # 필터가 바뀔 때 한 번만 계산해서 그림, 높이, 표가 같이 쓴다 (2026-12-06 속도 개선)
  # 그림은 화면 폭에 따라 늘거나 줄지 않는 고정 크기 PNG (2026-12-06 사용자 요청: 오른쪽 클릭 저장 후 논문에 쓰기).
  # 화면에는 W x H px 로 보이고, 파일은 2배 해상도 (144 dpi) 로 만든다.
  fig_w <- 984
  png_out <- function(g, W, H, alt) {
    f <- tempfile(fileext = ".png")
    png(f, width = W * 2, height = H * 2, res = 144, type = "cairo", bg = "white"); print(g); dev.off()
    list(src = f, width = W, height = H, contentType = "image/png", alt = alt)
  }
  # ---- 질환군별 그림 (2026-12-10 사용자 결정: 히트맵을 없애고 허가 vs 효과 부족 중단 두 그룹만, 위 그림과 같은 모양) ----
  # 칸 하나 = 질환군 하나 (맨 앞 = 전체 질환). 칸마다 허가와 효과 부족 중단을 나란히: 점 = 약 하나 (그 결과·질환군 안 표적 점수 평균),
  #   노치 상자 (25~75 백분위, 노치 = 중앙값 95% 구간), 수염 = 최솟값~최댓값, 반쪽 바이올린 (폭은 칸 안에서 약 수에 비례), 위에 약 수 (n).
  # 검정: 칸마다 Wilcoxon 순위합 검정 1번, 질환군 칸끼리만 BH 보정한 adj. p (전체 질환 칸은 보정 없이 p). 유의한 칸만 괄호 + 별 (* < 0.05, ** < 0.01, *** < 0.001).
  # 같은 약이 여러 질환군 칸에 들어갈 수 있어 칸끼리 독립이 아니다 (칸 하나씩만 해석).
  grp_res <- c("허가", "효과 부족 중단")
  grp_plot <- function(d) {
    d <- d[as.character(d$result) %in% grp_res, ]
    d$x <- match(as.character(d$result), grp_res); d$result <- factor(as.character(d$result), grp_res)
    lev <- sort(unique(as.character(d$panel))); lev <- c(lev[!startsWith(lev, "(")], lev[startsWith(lev, "(")])
    d$panel <- factor(d$panel, lev)
    parts <- lapply(split(d, d$panel, drop = TRUE), function(e) {
      st <- do.call(rbind, lapply(split(e, e$result, drop = TRUE), function(f)
        data.frame(panel = e$panel[1], result = f$result[1], x = f$x[1], lo = min(f$v), hi = max(f$v), n = nrow(f))))
      dens <- do.call(rbind, lapply(split(e, e$result, drop = TRUE), function(f) {
        if (nrow(f) < 2 || diff(range(f$v)) == 0) return(NULL)
        k <- density(f$v, from = min(f$v), to = max(f$v), n = 256)
        data.frame(panel = e$panel[1], result = f$result[1], x = f$x[1], y = k$y * nrow(f), v = k$x)
      }))
      if (!is.null(dens)) {
        dens$w <- 0.30 * dens$y / max(dens$y)
        dens <- do.call(rbind, lapply(split(dens, dens$result, drop = TRUE), function(f)
          data.frame(panel = f$panel[1], result = f$result[1], px = c(f$x + 0.06, rev(f$x + 0.06 + f$w)), py = c(f$v, rev(f$v)))))
      }
      a <- e$v[e$x == 1]; b <- e$v[e$x == 2]
      pv <- if (length(a) >= 2 && length(b) >= 2) suppressWarnings(wilcox.test(a, b, exact = FALSE)$p.value) else NA_real_
      list(st = st, dens = dens, p = data.frame(panel = e$panel[1], p = pv))
    })
    st <- do.call(rbind, lapply(parts, `[[`, "st")); dens <- do.call(rbind, lapply(parts, `[[`, "dens"))
    pt <- do.call(rbind, lapply(parts, `[[`, "p"))
    # 전체 질환 칸은 다른 칸을 모두 포함하므로 보정 묶음에서 빼고 p 그대로 쓴다 (2026-12-11 사용자 결정)
    pt$adj <- pt$p; g <- !grepl("^00 ", pt$panel); pt$adj[g] <- p.adjust(pt$p[g], "BH")
    rg <- diff(range(d$v)); if (rg == 0) rg <- 1; top <- max(d$v)
    st$ytop <- top + 0.06 * rg
    # 2026-12-11 사용자 요청: 보정 후 p < 0.05 는 별, 보정 전 p < 0.05 이지만 보정 후 아니면 십자가 (†, 탐색적)
    br <- pt[!is.na(pt$p) & pt$p < 0.05, ]
    if (nrow(br)) {
      br$y <- top + 0.17 * rg; br$tick <- 0.025 * rg
      br$lab <- ifelse(br$adj < 0.001, "***", ifelse(br$adj < 0.01, "**", ifelse(br$adj < 0.05, "*", "†")))
      br$ty <- br$y + ifelse(br$lab == "†", 0.035 * rg, 0)   # 십자가는 아래로 내려와 괄호 선에 겹치므로 조금 올림
    }
    set.seed(1); d$xj <- d$x - 0.24 + runif(nrow(d), -0.07, 0.07)
    g <- ggplot() + {if (!is.null(dens)) geom_polygon(data = dens, aes(x = px, y = py, group = result, fill = result, color = result), alpha = 0.12, linewidth = 0.5)} +
      geom_point(data = d, aes(x = xj, y = v, fill = result, color = result), shape = 21, size = 1.3, stroke = 0.35, alpha = 0.55) +
      geom_segment(data = st, aes(x = x, xend = x, y = lo, yend = hi, color = result), linewidth = 0.7) +
      geom_segment(data = st, aes(x = x - 0.07, xend = x + 0.07, y = lo, yend = lo, color = result), linewidth = 0.8) +
      geom_segment(data = st, aes(x = x - 0.07, xend = x + 0.07, y = hi, yend = hi, color = result), linewidth = 0.8) +
      geom_boxplot(data = d, aes(x = x, y = v, group = x, fill = result, color = result), notch = TRUE, width = 0.18,
                   outlier.shape = NA, coef = 0, alpha = 0.45, linewidth = 0.7) +
      geom_text(data = st, aes(x = x, y = ytop, label = paste0("n = ", formatC(n, big.mark = ",", format = "d"))),
                size = 12.5 / .pt, color = "#333333", family = kr_font)
    if (nrow(br)) g <- g +
      geom_segment(data = br, aes(x = 1, xend = 2, y = y, yend = y), color = "#333333", linewidth = 0.4) +
      geom_segment(data = br, aes(x = 1, xend = 1, y = y, yend = y - tick), color = "#333333", linewidth = 0.4) +
      geom_segment(data = br, aes(x = 2, xend = 2, y = y, yend = y - tick), color = "#333333", linewidth = 0.4) +
      geom_text(data = br, aes(x = 1.5, y = ty, label = lab), vjust = -0.05, size = 20 / .pt, color = "#333333", family = kr_font)
    g + facet_wrap(~panel, ncol = 4) +
      scale_color_manual(values = res_color, guide = "none") +
      scale_fill_manual(values = res_color, guide = "none") +
      scale_x_continuous(breaks = 1:2, labels = c("허가", "효과 부족\n중단"), limits = c(0.5, 2.5)) +
      scale_y_continuous(expand = expansion(mult = c(0.03, 0.10))) +
      labs(x = NULL, y = score_label[[input$sort_by]]) +
      theme_minimal(base_size = 15, base_family = kr_font) +
      theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.y = element_line(color = "#e3e3e3", linetype = "dashed"),
            axis.text = element_text(size = 14, color = "#333333"), axis.title.y = element_text(size = 16),
            axis.line = element_line(color = "#444444", linewidth = 0.5),
            strip.text = element_text(face = "bold", size = 15), panel.spacing = unit(1.2, "lines"),
            plot.margin = margin(12, 16, 10, 12))
  }
  grp_h <- function(n_panel) 60 + 168 * ceiling(n_panel / 4)   # 칸 높이 300 -> 210 (2026-12-10) -> 168 (2026-12-11, 80%)
  # 그림 칸 폭 (브라우저가 알려 줌). 700px 미만이면 좁은 화면. 그림 폭은 최소 560 (좁은 화면) / 900px, 넘치면 좌우로 밀어서 본다
  out_w <- function(id) { w <- session$clientData[[paste0("output_", id, "_width")]]; if (is.null(w) || w == 0) 1000 else w }
  is_compact <- function(id) out_w(id) < 700
  plot_w <- function(id) max(out_w(id), if (is_compact(id)) 560 else 900)
  # ---- ICD 장별 (결과별 점수 탭, ICD-10 과 ICD-11 을 한 줄에 나란히. 2026-12-06 사용자 요청) ----
  # 약 종류 탭마다 표 하나와 질환군별 허가 vs 효과 부족 중단 그림 (2026-12-10: 위 바이올린 그림은 지움). 숨은 탭은 열 때 그린다 (2026-12-07)
  main_types <- unlist(lapply(type_tabs, `[[`, "types"))
  for (k in names(type_tabs)) local({
    k <- k; ty <- type_tabs[[k]]$types
    fx <- reactive({ x <- plot_rows_d(); if (is.null(ty)) x else if (identical(ty, "OTHER")) x[!(x$drugType %in% setdiff(main_types, "OTHER")), ] else x[x$drugType %in% ty, ] })
    sd_all <- reactive(score_d(fx()))
    sd_grp <- reactive(score_d(fx(), by = "group10", none = "11 기타"))
    output[[paste0("by_grp_", k)]] <- renderImage({
      d <- sd_grp()
      a <- sd_all(); if (nrow(a) > 0) { a$panel <- "00 전체 질환"; d <- rbind(d, a[, names(d)]) }   # 맨 윗줄 = 전체 질환 (2026-12-07 사용자 요청)
      validate(need(nrow(d) > 0, "이 약 종류에는 점수가 있는 약이 없음."))
      d <- d[as.character(d$result) %in% grp_res, ]
      validate(need(nrow(d) > 0, "이 약 종류에는 허가·효과 부족 중단 약 중 점수가 있는 약이 없음."))
      png_out(grp_plot(d), fig_w, grp_h(length(unique(d$panel))), paste("질환군별 허가 vs 효과 부족 중단", type_tabs[[k]]$label))
    }, deleteFile = TRUE)
    # 표도 그림과 같은 단위 (약 하나 = 표적 점수 평균 하나). 약수 = 그림의 n. 점수없음 = 표적 점수가 하나도 없는 약 (예: 쥐 대응 유전자 없음)
    output[[paste0("by_result_table_", k)]] <- renderTable({
      x <- fx(); d <- sd_all()
      # 2026-12-10 사용자 결정: 허가와 효과 부족 중단 두 그룹만
      all_drugs <- split(x$drugId, factor(x$result, grp_res))
      s <- split(d$v, factor(as.character(d$result), grp_res))
      data.frame(임상결과 = grp_res, 약수 = vapply(s, length, 0L),
                 점수없음 = vapply(grp_res, function(r) length(setdiff(unique(all_drugs[[r]]), d$drugId[d$result == r])), 0L),
                 중앙값 = vapply(s, function(a) if (length(a)) round(median(a), 2) else NA_real_, 0),
                 평균 = vapply(s, function(a) if (length(a)) round(mean(a), 2) else NA_real_, 0), check.names = FALSE)
    })
  })
}

shinyApp(ui, server)
