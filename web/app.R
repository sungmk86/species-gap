# MINDGap (Model-organism INterspecies Divergence Gap) browser v1: drug-target-disease ranking table + evidence pop-ups per module
#
# Run (in the scripts/03_shiny_species-gap_v1 folder):
#   mamba run -n species-gap Rscript download_extra.R      # UniProt sequences, mouse gene positions (first time only)
#   mamba run -n species-gap Rscript prepare_rank_data.R   # data/rank.rds (1-2 min)
#   mamba run -n species-gap Rscript prepare_evidence.R    # data/evidence.rds
#   mamba run -n species-gap Rscript -e 'shiny::runApp(".", port = 3839)'
#
# One row = (drug, target, disease). Scores are 0-100; higher = human and mouse differ more (decided 2026-12-06: most different = 100). M1 = 100 - % identity.
#   M1 sequence (real data): human-mouse protein sequence identity % (Ensembl 116)
#   M2 binding pocket: Grantham distances of the human-to-mouse substitutions, scaled to 0-100 (gap = 215, non-standard residues excluded)
#   M3 context, M4 GRN: not analyzed yet, so the scores are NA
#   Combined score: M2-M4 are turned into percentiles per module, then averaged over the modules that have a value (decided 2026-12-10: M1 left out)
# Clicking an M1-M4 score cell in the ranking table opens a pop-up with the evidence for that module.
# AlphaGenome notice (2026-12-08): sidebar, M3 pop-up and the "About the scores" tab (ag_notice_short, ag_notice_en)
# Logo: www/logo_hex2.png (picture provided 2026-12-01). www/logo_mindgap_banner.png was tried on 2026-12-03 (the earlier one was preferred; not used)

library(shiny)
library(bslib)
library(DT)
library(ggplot2)

app_dir <- getwd()
if (!file.exists(file.path(app_dir, "data", "rank.rds")))
  stop("Cannot find data/rank.rds. Run the app from the app folder: ", app_dir)
R <- readRDS(file.path(app_dir, "data", "rank.rds"))
weighted_m2 <- "change_distances" %in% names(R$m2Evidence)
EV <- readRDS(file.path(app_dir, "data", "evidence.rds"))
MIR <- readRDS(file.path(app_dir, "data", "mirna.rds"))
M1G <- readRDS(file.path(app_dir, "data", "m1_grantham.rds"))   # Sequences and mouse genes used for the Grantham-weighted M1 (prepare_m1_grantham.R, 2026-12-11)   # MIR: mature miRNA comparison for miRNA targets (prepare_mirna.R)
source(file.path(app_dir, "align.R"))   # Sequence alignment (Rcpp, compiled on first start)

tri <- R$triples
# Mouse verdict "Not eligible" (requested 2026-12-17). The mouse-paper verdicts (pubmed_mouse_v2.R) and the protocol verdicts
#   (protocol_tool.py) were made only for small molecules among the pairs stopped for lack of efficacy.
#   The 228 lack-of-efficacy pairs whose drug is not classed as a small molecule (antibody, protein, unknown, ...) were never eligible,
#   so they are shown separately from "Not judged", which reads as "not done yet".
not_sm <- tri$result == "Stopped for lack of efficacy" & (is.na(tri$drugType) | tri$drugType != "Small molecule")
tri$mouseVerdict[not_sm & tri$mouseVerdict == "Not judged"] <- "Not eligible"
tri$protocolVerdict[not_sm & tri$protocolVerdict == "Not judged"] <- "Not eligible"
# ICD-10 and ICD-11 chapters (prepare_icd.R). Used in the "Disease groups (ICD)" tab (requested 2026-12-05)
icd_f <- file.path(app_dir, "data", "icd.rds")
# 10 disease groups (decided 2026-12-06: the keyword method of the Google Sheet "disease classification table", applied to the app's OT diseases).
#   Cancer = same rule as the "Cancer" column of the ranking table (isCancer below). Others = keywords in the OT therapeutic area names (disease.therapeuticAreas).
#   A disease that matches several groups goes into all of them. One that matches none goes into "11 Other".
#   Exception: a cancer goes only into Cancer (decided 2026-12-11: otherwise small cell lung cancer or ovarian cancer also landed in Metabolic/endocrine, etc.)
grp_kw <- list("01 Cancer" = NULL,
               "02 Neuro/psychiatric" = "nervous system|psychiatric",
               "03 Infection" = "infectious",
               "04 Metabolic/endocrine" = "endocrine|metabolic|nutritional",
               "05 Cardiovascular" = "cardiovascular",
               "06 Immune/inflammatory" = "immune",
               "07 Urinary/reproductive" = "urinary|reproductive|pregnancy",
               "08 Musculoskeletal/skin" = "musculoskeletal|integumentary",
               "09 Digestive/liver" = "gastrointestinal|hepatobiliary",
               "10 Respiratory" = "respiratory")
# Cancer rule (decided 2026-12-11): is the thing the drug aims at a tumor (cells that have accumulated somatic mutations)?
#   Tumors carry different mutations in each person, which mixes with the mouse-human difference, so they are kept apart.
#   = under MONDO neoplasm (isCancer from prepare_rank_data.R) + cancer_extra.tsv (23 precancers, tumor syndromes, etc.).
#   The old keyword rule (tumor etc. in the name, OT area "cancer or benign tumor") was dropped: it also caught prostatic hyperplasia, cancer pain and pseudotumor cerebri.
cx <- read.delim(file.path(app_dir, "cancer_extra.tsv"), comment.char = "#", colClasses = "character")
tri$isCancer <- tri$isCancer %in% TRUE | tri$diseaseId %in% cx$diseaseId
grp_of <- function(dis, areas, cancer) {
  areas <- tolower(ifelse(is.na(areas), "", areas))
  g <- vapply(names(grp_kw), function(nm) if (nm == "01 Cancer") cancer
                                          else grepl(grp_kw[[nm]], areas), logical(length(dis)))
  if (is.null(dim(g))) g <- matrix(g, nrow = 1, dimnames = list(NULL, names(grp_kw)))
  g[g[, "01 Cancer"], names(grp_kw) != "01 Cancer"] <- FALSE
  out <- apply(g, 1, function(r) paste(names(grp_kw)[r], collapse = "; "))
  ifelse(out == "", "11 Other", out)
}
# Drug type tabs (decided 2026-12-07: compare within each drug type). OT drug_molecule.drugType (ChEMBL)
dtype_label <- c("Small molecule" = "Small molecule", "Antibody" = "Antibody", "Protein" = "Protein", "Antibody drug conjugate" = "Antibody-drug conjugate",
              "Oligonucleotide" = "Oligonucleotide", "Gene" = "Gene", "Enzyme" = "Enzyme", "Oligosaccharide" = "Oligosaccharide", "Cell" = "Cell",
              "Vaccine component" = "Vaccine component", "Unknown" = "Unknown")
type_tabs <- list(all = list(label = "All", types = NULL),
                  sm  = list(label = "Small molecule", types = "Small molecule"),
                  ab  = list(label = "Antibody", types = "Antibody"),
                  pr  = list(label = "Protein", types = "Protein"),
                  etc = list(label = "Other", types = "OTHER"))   # antibody-drug conjugate, oligonucleotide, gene, enzyme, oligosaccharide, cell, vaccine, unknown type
ug <- unique(tri[, c("diseaseId", "disease", "therapeuticAreas", "isCancer")])
ug$group10 <- grp_of(ug$disease, ug$therapeuticAreas, ug$isCancer)
tri$group10 <- ug$group10[match(tri$diseaseId, ug$diseaseId)]
if (file.exists(icd_f)) { ICD <- readRDS(icd_f); k <- match(tri$diseaseId, ICD$diseaseId); tri$icd10 <- ICD$icd10[k]; tri$icd11 <- ICD$icd11[k] } else { tri$icd10 <- NA_character_; tri$icd11 <- NA_character_ }

# Drug approved (per drug, decided 2026-12-10): "Yes" if there is an APPROVAL record for any disease, otherwise "No" (widened 2026-12-11, see below).
#   WITHDRAWAL records do not change the answer; they are only shown in parentheses. They give no reason
#   (business, safety and efficacy reasons are mixed) and most are EMA records for one product (brand).
#   Example: ATALUREN has no approval record, only an EMA withdrawal (2025-03-28, conditional approval not renewed because efficacy was not confirmed) -> "No (WITHDRAWAL)".
# Checkbox on the left (changed 2026-12-11): a drug that falls into two or more of the checked clinical outcome groups
#   loses all of its rows. So with any combination, a drug appears in one group only. With the default (approved + lack of efficacy) this removes 210 drugs.
#   This uses the whole data set, not the search filters. (Before: an approved drug was removed only from the other outcomes and its approved rows stayed)
# Decided 2026-12-11: approval reports without a disease id and approval reports of combination products also count as "approved somewhere" (R$approvalAny,
#   prepare_rank_data.R). They add no approved rows to the ranking table; they are used only for the parentheses in "Drug approved" and for the filter below.
#   Yes = this app has an approved row (disease id present, single drug) / Yes (disease not given) = only approval reports without a disease id (e.g. FDA labels)
#   / Yes (combination) = approved only in a product together with other drugs (e.g. SACUBITRIL)
aa <- R$approvalAny
has_row <- unique(tri$drugId[tri$result == "Approved"])
appr_base <- ifelse(tri$drugId %in% has_row, "Yes",
             ifelse(tri$drugId %in% aa$drugId[aa$noDisease], "Yes (disease not given)",
             ifelse(tri$drugId %in% aa$drugId[aa$combo], "Yes (combination)", "No")))
wd <- tri$drugId %in% tri$drugId[tri$withdrawal %in% TRUE]
tri$drugApproval <- ifelse(!wd, appr_base, ifelse(grepl("\\)$", appr_base), sub("\\)$", ", WITHDRAWAL)", appr_base), paste0(appr_base, " (WITHDRAWAL)")))
appr_levels <- c("Yes", "Yes (WITHDRAWAL)", "Yes (disease not given)", "Yes (disease not given, WITHDRAWAL)", "Yes (combination)", "Yes (combination, WITHDRAWAL)",
                 "No", "No (WITHDRAWAL)")
stopifnot(all(tri$drugApproval %in% appr_levels))
# When the filter counts groups, a drug approved somewhere gets one extra "Approved" entry (no rows are added to the ranking table)
res_by_drug <- unique(rbind(tri[, c("drugId", "result")],
                            data.frame(drugId = unique(tri$drugId[startsWith(tri$drugApproval, "Yes")]), result = "Approved")))

# Drug-disease table (decided 2026-12-10): one row = drug + disease. Targets are joined into one cell,
#   M1-M4 are the highest score among the targets of that drug (higher = more different). The combined score is recomputed within this table in the same way (mean of percentiles).
#   rep_* = row number (in tri) of the drug-target-disease row that gave that score. Score pop-ups and the details below use that row.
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
  d$total <- round(100 * rowMeans(cbind(pct(d$m2), pct(d$m3), pct(d$m4)), na.rm = TRUE), 2)   # M2-M4, without M1
  d$total[is.nan(d$total)] <- NA_real_
  rownames(d) <- NULL
  d
}
pairs_all <- make_pair_table(tri)
# Order of the choices in the mouse verdict column (mouseVerdict from prepare_rank_data.R)
mouse_levels <- c("Effective", "Effective (weak)", "Mixed (tie)", "Not effective (weak)", "Not effective",
                  "Cannot be judged", "No readable papers", "No mouse papers", "Excluded", "Not eligible", "Not judged")
# Order of the choices in the mouse verdict (protocol) column (protocolVerdict from prepare_rank_data.R)
protocol_levels <- c("Effective", "Not effective", "Effective (species not stated)", "Unclear", "No evidence", "Unreadable",
                     "No protocol", "Not eligible", "Not judged")
reports <- R$reports
prot <- EV$prot
kr_font <- "Noto Sans CJK KR"

res_order <- c("Approved", "Ongoing", "Stopped for lack of efficacy", "Stopped for other reasons", "Undetermined")
res_color <- c("Approved" = "#1f7a4d", "Ongoing" = "#2f6db5", "Stopped for lack of efficacy" = "#b23b3b",
               "Stopped for other reasons" = "#8a6d1f", "Undetermined" = "#6b6b6b")

score_cols <- c("Combined score" = "total", "M1 Sequence" = "m1", "M2 Binding pocket" = "m2",
                "M3 Context" = "m3", "M4 GRN" = "m4")
score_label <- setNames(names(score_cols), score_cols)

# AlphaGenome notice (requested 2026-12-08). The M3 context score is planned to come from AlphaGenome predictions, so
#   the app carries the notices required by the terms (AlphaGenome Output Terms of Use, Additional Terms of Service):
#   the Output Terms sentence, how the output was modified, non-commercial research use, not for clinical use.
#   M3, and every combined score, rank and plot that includes M3, are AlphaGenome Derivatives and need the same notice.
#   Shown in: the left sidebar (all tabs), the M3 evidence pop-up, the "About the scores" tab (full notice)
ag_terms_url <- "https://deepmind.google.com/science/alphagenome/output-terms"
ag_notice_en <- "By using this information, you agree to AlphaGenome Output Terms of Use found at"
ag_notice_short <- function() div(style = "font-size:12px; color:#555; margin-top:6px;",
  "The M3 context score, and any combined score, rank or plot that includes M3, are derived from AlphaGenome predictions. For non-commercial research use only; not for clinical use. ",
  tags$a(href = ag_terms_url, target = "_blank", "AlphaGenome Output Terms of Use"))

# List of approval sources (choices of the column filter)
source_levels <- c("(none)", sort(setdiff(unique(tri$approvalSources), "")))

# M1 per target (for the distribution plot). Protein targets only: miRNA uses mature miRNA sequences and is not mixed in
target_m1 <- tri$m1[!duplicated(tri$targetId) & !(tri$targetId %in% MIR$targetId)]
target_m1 <- target_m1[!is.na(target_m1)]

# miRNA: show the human and mouse mature sequences side by side, aligned at the 5' end. The seed region (positions 2-8) is shaded; differing letters are red.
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
  lab <- c("", paste("Human", m$humanMature), "", paste("Mouse", m$mouseMature))
  w <- max(nchar(lab, type = "width")) + 1                         # pad by display width
  lab <- paste0(lab, strrep(" ", w - nchar(lab, type = "width")))
  HTML(sprintf("<div class='aln' style='max-height:none;'>%s%s\n%s%s\n%s%s\n%s%s</div>",
               lab[1], num, lab[2], row(hs, ms), lab[3], mid, lab[4], row(ms, hs)))
}

theme <- bs_theme(version = 5, primary = "#5b2bb5", secondary = "#1f6fd1",
                  base_font = font_collection("Noto Sans CJK KR", "Noto Sans KR", "sans-serif"))

# 3D structure drawing (3Dmol.js). The viewer's browser fetches the structure file directly from AlphaFold DB.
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
        // Zoom toward the pocket (2026-12-08: at 0.45 the whole protein was in view and the pocket sticks looked too small)
        if (pocket.length) { v.zoomTo({resi: pocket}); v.zoom(0.8); } else { v.zoomTo(); }
        v.render();
        el.setAttribute('data-loaded', '1');
      })
      .catch(function(e) { el.innerHTML = '<p style=\"color:#b23b3b; padding:10px;\">Could not load the structure from AlphaFold DB (' + msg.acc + ').</p>'; });
  }
  setTimeout(function(){ draw(0); }, 300);
});
// PDB crystal structure (requested 2026-12-08): the structure in which this drug is actually bound. The viewer's browser fetches it from RCSB.
// target chain = gray ribbon, pocket residues = sticks (purple = same as mouse, red = different), drug = green sticks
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
      .catch(function(e) { el.innerHTML = '<p style=\"color:#b23b3b; padding:10px;\">Could not load the structure from RCSB PDB (' + id + ').</p>'; });
  }
  setTimeout(function(){ draw(0); }, 300);
});
"

# ---- User interface ----
ui <- page_sidebar(
  theme = theme,
  window_title = "MINDGap",
  fillable = FALSE,
  # Logo (picture provided 2026-12-03, only the white margin was trimmed). The picture already holds the name and its meaning, so no extra text.
  title = div(style = "display:flex; align-items:center; gap:16px;",
              img(src = "logo_hex2.png", height = "94px"),
              # Platform name (decided 2026-12-01)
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
      /* While the score and disease group (ICD) plots are drawn: a DNA double helix spins, without text (chosen 2026-12-05, option F) */
      [id^=by_result_].recalculating, [id^=by_grp_].recalculating { opacity: 1 !important; position: relative; min-height: 160px; }
      [id^=by_result_].recalculating > img, [id^=by_grp_].recalculating > img { opacity: 0.25; transition: opacity .2s; }
      [id^=by_result_].recalculating::after, [id^=by_result_].recalculating::before { content: none !important; display: none !important; }
      /* Fit the plot cell to the plot size so that the helix sits in the middle of the plot (2026-12-06) */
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
      /* Phone (narrower than 768px): lower and smaller number boxes (2x2) */
      @media (max-width: 767.98px) {
        .mg-counts.bslib-grid { grid-template-columns: 1fr 1fr !important; gap: 8px !important; }
        .mg-counts.bslib-grid > * { grid-column: auto / span 1 !important; }
        .mg-counts .bslib-value-box { height: 72px !important; min-height: 0 !important; margin-bottom: 0 !important; }
        .mg-counts .bslib-value-box .value-box-area { padding: 6px 12px !important; }
        .mg-counts .bslib-value-box .value-box-title { font-size: 0.8rem !important; margin-bottom: 0 !important; }
        .mg-counts .bslib-value-box .value-box-value { font-size: 1.4rem !important; }
        /* Phone: unpin the Rank and Drug columns (requested 2026-12-17). On a narrow screen the pinned columns covered most of the table.
           FixedColumns 4.x sets position: sticky on each cell, so it is overridden with static. Still pinned on a computer screen */
        #rank_table table.dataTable thead tr > .dtfc-fixed-left,
        #rank_table table.dataTable tbody tr > .dtfc-fixed-left,
        #rank_table table.dataTable tfoot tr > .dtfc-fixed-left { position: static !important; }
        #rank_table div.dtfc-left-top-blocker, #rank_table div.dtfc-right-top-blocker { display: none !important; }
      }
      /* Phone: the word 'Filters' on the button that opens and closes the filters */
      @media (max-width: 575.98px) {
        .bslib-sidebar-layout > .collapse-toggle { width: auto !important; min-width: 84px; white-space: nowrap; padding: 4px 12px !important; border: 1px solid #ccc !important; border-radius: 6px; background: #fff; display: flex; align-items: center; gap: 6px; }
        .bslib-sidebar-layout > .collapse-toggle::after { content: 'Filters'; font-size: 0.95rem; }
      }
      /* Leave one blank line below the tabs (Ranking / Scores by outcome / About the scores) */
      .nav-underline { margin-bottom: 1.5rem; }
      /* Range sliders above the columns: the theme CSS stacked the left and right handles in two rows; put them in one row */
      #rank_table .noUi-base { position: relative !important; }
      #rank_table .noUi-origin { position: absolute !important; top: 0 !important; bottom: 0 !important; }
      /* With scrollX, DT keeps a second hidden header inside the table for sizing, and its slider panel opened as well,
         so two slider panels overlapped (seen 2026-12-02). Always hide the panels of the hidden header. */
      #rank_table .dataTables_scrollBody thead td[data-type] > div:not(.form-group) { display: none !important; }
      #detail_reports .dataTables_scrollBody thead td[data-type] > div:not(.form-group) { display: none !important; }
    "))
  ),
  # On a phone the filters start collapsed and open with the "Filters" button at the top (chosen 2026-12-11). On a computer screen they stay open on the left
  sidebar = sidebar(
    width = 300, open = list(desktop = "open", mobile = "closed"),
    selectInput("sort_by", "Sort by", choices = score_cols, selected = "total"),
    radioButtons("sort_dir", NULL, c("Highest first (most different from mouse)" = "desc", "Lowest first (most similar to mouse)" = "asc"), selected = "desc"),
    # Decided 2026-12-10: drug-disease comes first and is the default
    radioButtons("unit", "One table row", c("Drug-disease (score = highest among targets)" = "pair", "Drug-target-disease" = "tri"), selected = "pair"),
    # Requested 2026-12-11: when checked, all filters below are off and the full list is shown (unchecked by default). The filters are hidden while it is checked
    checkboxInput("f_all", "Show everything (all filters off)", FALSE),
    conditionalPanel("!input.f_all",
    textInput("f_target", "Target (e.g. IL17A)", ""),
    textInput("f_drug", "Drug (e.g. secukinumab)", ""),
    textInput("f_disease", "Disease (e.g. psoriasis)", ""),
    # Decided 2026-12-10: only Approved and Stopped for lack of efficacy are checked by default
    checkboxGroupInput("f_result", "Clinical outcome", choices = res_order, selected = c("Approved", "Stopped for lack of efficacy")),
    # Decided 2026-12-11: hide all rows of drugs that fall into two or more checked outcome groups; on by default
    checkboxInput("f_noappr", "Exclude drugs that fall into more than one checked outcome", TRUE),
    checkboxInput("f_hasm1", "Only targets with a mouse counterpart gene", FALSE),
    # Decided 2026-12-12: pairs whose disease is too broad (neoplasm, cancer, adenocarcinoma, etc.) are hidden by default
    checkboxInput("f_broad", "Also show pairs with a broad disease term", FALSE),
    actionButton("reset", "Clear filters", class = "btn-sm")),
    hr(),
    div(class = "real", if (weighted_m2) "M1 uses the whole protein and M2 the residues of the compound binding site; both are Grantham distances (chemical difference)."
        else "M1 is the difference over the whole sequence, M2 the difference at the compound binding site."),
    div(style = "color:#777; font-size:12px;", "NA (no value) = pairs for which M2 cannot be computed, and M3 and M4, which are not analyzed yet."),
    ag_notice_short()
  ),
  navset_underline(
    nav_panel(
      "Ranking",
      # On a phone (narrow screen) the four number boxes are 2x2 and lower (requested 2026-12-11). On a wide screen they stay four in a row
      layout_columns(
        col_widths = breakpoints(xs = c(6, 6, 6, 6), md = c(3, 3, 3, 3)), fill = FALSE, class = "mg-counts",
        value_box(textOutput("n_rows_label"), textOutput("n_rows"), theme = "primary", height = "110px"),
        value_box("Drugs", textOutput("n_drug"), theme = "secondary", height = "110px"),
        value_box("Targets", textOutput("n_target"), theme = "secondary", height = "110px"),
        value_box("Diseases", textOutput("n_disease"), theme = "secondary", height = "110px")
      ),
      card(card_header("Ranking table: filter with the boxes above the columns (numbers by range, text by search). Click a score for its evidence, click a row for details below"),
           card_body(DTOutput("rank_table", height = "auto"), fillable = FALSE),
           full_screen = TRUE, fill = FALSE),
      uiOutput("detail")
    ),
    nav_panel(
      "Scores by outcome",
      uiOutput("col_filter_note"),
      p("The score chosen under 'Sort by', split by clinical outcome (the filters on the left and above the table columns apply). Each drug type is shown separately (antibody targets and small-molecule targets have very different score levels, so mixing them would blur the comparison)."),
      do.call(navset_pill, lapply(names(type_tabs), function(k) nav_panel(type_tabs[[k]]$label, div(style = "margin-top:12px;",
        tableOutput(paste0("by_result_table_", k)),
        h5(style = "margin-top:16px;", "Approved vs stopped for lack of efficacy, by disease group (10 groups + Other, by keywords and the disease classification table)"),
        div(style = "display:flex; flex-wrap:wrap; gap:12px;", imageOutput(paste0("by_grp_", k), height = "auto", width = "auto")))))),
      hr(),
      p(style = "color:#555;", "Table: only the two groups Approved and Stopped for lack of efficacy. Drugs = number of drugs with a score (one point = one drug: the mean score of its targets within that clinical outcome). No score = drugs without any target score (e.g. no mouse counterpart gene)."),
      p(style = "color:#555;", "Disease group plot: one panel = one disease group (first panel = all diseases). Only the two groups Approved and Stopped for lack of efficacy are compared. One point = one drug within that disease group (mean of its target scores). Stars: Wilcoxon rank-sum test. For the disease group panels (all-diseases panel excluded) the p values are Benjamini-Hochberg adjusted; the all-diseases panel is a single test, so its p value is not adjusted (* < 0.05, ** < 0.01, *** < 0.001). Dagger (†): p < 0.05 before adjustment but not significant after it (exploratory, may be chance). No mark = no significant difference even before adjustment. A drug can appear in several disease groups, so the panels are not independent; read each panel on its own. The plot is a fixed-size PNG (2x resolution) that can be saved with a right click.",
        br(), "How the disease groups are made: Cancer = same as the 'Cancer' column of the ranking table (under neoplasm in the MONDO disease ontology + 23 precancerous lesions and tumor syndromes, cancer_extra.tsv). Only diseases in which the drug aims at a tumor count as cancer (tumors carry different mutations in each person, which mixes with the mouse-human difference). Diseases in which the drug aims at normal tissue, such as cancer pain or prostatic hyperplasia, are not cancer. Other groups = keywords in the OT therapeutic area names (disease.therapeuticAreas), e.g. nervous system, psychiatric -> Neuro/psychiatric. A disease that matches several groups goes into all of them, except that a cancer goes only into Cancer. One that matches none goes into Other."),
    ),
    nav_panel(
      "About the scores",
      tags$h5("One row = drug + target + disease"),
      tags$ul(
        tags$li("Report quality (same rules as the ct-validation paper): only interventional studies (INTERVENTIONAL) and records that are not clinical trials (approval agencies, DailyMed, etc.). Trials with the OT quality flags INDIRECT_PRIMARY_PURPOSE or PHASE_IV_NOT_APPROVED, and WITHDRAWN trials (cancelled before enrolling patients), are removed."),
        tags$li("Drug-disease: Open Targets 26.12 clinical_report, reports with exactly one drug name (placebo not counted, combination product names removed) and a disease id. Trials to which OT assigned no disease id are filled in from the MeSH disease terms of ClinicalTrials.gov. Drug ids of salt forms are merged into the parent drug id."),
        tags$li("Drug-target: Open Targets clinical_target. Every target with an Ensembl gene id is used, whatever its type (protein-coding genes, but also antibody gene segments and miRNAs; M1 and M2 can be NA for miRNA targets)."),
        tags$li(sprintf("Reports %s → after quality filter %s → exactly one drug name %s → drug-disease pairs %s → drug-target-disease rows %s.",
                        format(R$funnel[["reports"]], big.mark = ","), format(R$funnel[["quality"]], big.mark = ","),
                        format(R$funnel[["one_drug"]], big.mark = ","),
                        format(R$funnel[["drug_disease"]], big.mark = ","), format(R$funnel[["triples"]], big.mark = ",")))
      ),
      tags$h5("Scores (0-100, higher = human and mouse differ more)"),
      tags$table(class = "table table-sm",
        tags$tr(tags$th("Module"), tags$th("What is compared"), tags$th("Unit"), tags$th("Score"), tags$th("Evidence pop-up")),
        tags$tr(tags$td("M1 Sequence"), tags$td("Sum of Grantham distances (chemical difference) over the whole protein ÷ (215 × number of human positions) × 100. Same rules as M2 (position missing in mouse = 215, non-standard residues excluded). If the mouse counterpart is not one-to-one, the lowest value among the candidates. For miRNA, % of differing bases in the mature miRNA"), tags$td("Target"),
                tags$td(span(class = "real", "Real data")), tags$td("M1 distribution, sequence alignment (real data)")),
        tags$tr(tags$td("M2 Binding pocket"), tags$td(if (weighted_m2) "Mean Grantham distance (chemical difference) of the residues ÷ 215 × 100. Gap = 215, non-standard residues excluded." else "% of human pocket residues that differ in mouse (gaps included)"), tags$td("Compound x target"),
                tags$td("Only pairs that can be compared"), tags$td("Pocket source, positions in the human sequence, changed residues. The 3D structure is for reference only")),
        tags$tr(tags$td("M3 Context"), tags$td("Promoters, enhancers, ncRNAs, overlapping genes"), tags$td("Target"),
                tags$td("Not analyzed yet (NA)"), tags$td("Neighboring genes in human and mouse and their ortholog links (real data). Conservation of regulatory sequence: ???")),
        tags$tr(tags$td("M4 GRN"), tags$td("Pathways downstream of inhibiting the target (in the disease tissue)"), tags$td("Target x disease"),
                tags$td("Not analyzed yet (NA)"), tags$td("Genes in the same Reactome pathways and whether they have a mouse counterpart (real data). Network edges: ???")),
        tags$tr(tags$td(strong("Combined score")), tags$td("M2-M4 are turned into 0-1 percentiles per module, then averaged over the modules that have a value, x 100 (M1 sequence is not included)"),
                tags$td("Drug x target x disease"), tags$td("Only modules with a value (currently M2)"), tags$td("Bar per module"))
      ),
      tags$h5("AlphaGenome notice (M3 context)"),
      tags$ul(
        tags$li(strong(ag_notice_en, tags$a(href = ag_terms_url, target = "_blank", ag_terms_url))),
        tags$li("Applies to: the M3 context score, and any combined score, rank or plot that includes M3 (currently NA because M3 is not analyzed yet)."),
        tags$li("Modification: computed from the difference between the AlphaGenome predictions for the human and the mouse sequence (the exact calculation will be described here once it is fixed)."),
        tags$li("For non-commercial research use only (not for commercial organizations or commercial activities). AlphaGenome output is a theoretical prediction and is not for clinical use.")
      ),
      tags$h5("Clinical outcome (per drug-disease pair, real data sorted by the rules below)"),
      tags$ul(
        tags$li("Approved: an APPROVAL record from any source (including ATC and TTD). The approval sources and any WITHDRAWAL record are shown separately."),
        tags$li("Ongoing: there is a trial that is recruiting, active or paused (SUSPENDED)."),
        tags$li("Stopped for lack of efficacy: there is a trial whose stop reason is classed as 'Negative' (lack of efficacy)."),
        tags$li("Stopped for other reasons: there is a stopped (TERMINATED) trial (the reason is not lack of efficacy, or is empty)."),
        tags$li("Undetermined: everything else (finished, but the result is not known: COMPLETED, UNKNOWN, etc.). The first rule that applies, from the top, is used."),
        tags$li("Outcome date column: the most recent date among the reports that decided the outcome. For Stopped for lack of efficacy, Stopped for other reasons and Ongoing = trial end date (ClinicalTrials.gov completion_date; '(planned)' if the trial has not ended yet). For Approved = year of approval (only EMA and PMDA records have a year; the rest are blank). For Undetermined = the latest end date among all trials of that drug-disease pair."),
        tags$li("Mouse verdict column: only small-molecule pairs stopped for lack of efficacy were judged (abstracts of PubMed mouse papers were read from the newest on, stopping when the same result came up 3 times). Effective / Not effective = same result 3 times; (weak) = all papers read but fewer than 3; Mixed = equal numbers for and against; Cannot be judged = no usable paper (only cell, rat, combination, pharmacokinetic studies, etc.); No readable papers = papers were found, but only reviews, rat studies, etc.; No mouse papers = the search returned none; Excluded = not judged because the disease term is broad or is a symptom; Not eligible = outside the scope because the drug is not classed as a small molecule (antibody, protein, unknown, ...); Not judged = pairs not judged yet (approved, etc.)."),
        tags$li("Mouse verdict (protocol) column: for small-molecule pairs stopped for lack of efficacy, the ClinicalTrials.gov protocol of the stopped trial (PDF posted by the sponsor) was read and the animal experiments described in it were judged. Kept separate from the PubMed verdict. Effective / Not effective = a mouse experiment is described; Effective (species not stated) = an effect is described but not in which animal; Unclear = the drug name or the disease model is not clear; No evidence = only gene knockout, other drugs, drug action, toxicity, rat studies, etc.; Unreadable = scanned PDF; No protocol = no protocol was posted; Not eligible = outside the scope because the drug is not classed as a small molecule (antibody, protein, unknown, ...); Not judged = pairs not stopped for lack of efficacy.")
      )
    )
  )
)

# ---- Functions that build the evidence plots and tables ----

# M1: the alignment as a colored strip
plot_align_strip <- function(al) {
  ggplot(al, aes(x = col, y = 1, fill = type)) +
    geom_tile(height = 1) +
    scale_fill_manual(values = c("same" = "#5b2bb5", "similar" = "#b9a3e6", "different" = "#e0403a", "gap" = "#d9d9d9"), name = NULL) +
    labs(x = "Alignment position", y = NULL) +
    theme_minimal(base_size = 13, base_family = kr_font) +
    theme(axis.text.y = element_blank(), panel.grid = element_blank(), legend.position = "top")
}

# M1: the alignment as text (60 columns per line)
align_text <- function(al, hname, mname) {
  mid <- ifelse(al$type == "same", "|", ifelse(al$type == "similar", ":", " "))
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

# M3: neighboring genes in human and mouse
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

biotype_group <- function(b) ifelse(b == "protein_coding", "Protein-coding gene",
                              ifelse(b %in% c("lncRNA", "miRNA", "misc_RNA", "snRNA", "snoRNA"), "Non-coding RNA", "Other"))

plot_neighborhood <- function(nb, hsym, msym) {
  h <- nb$h; m <- nb$m
  h$sp <- 2; h$grp <- ifelse(h$id == nb$t$id, "Target", biotype_group(h$biotype))
  g <- h[, c("symbol", "rel", "sp", "grp", "start", "end")]
  if (!is.null(m)) {
    m$sp <- 1; m$grp <- ifelse(m$id == nb$tm$id, "Target", biotype_group(m$biotype))
    g <- rbind(g, m[, c("symbol", "rel", "sp", "grp", "start", "end")])
  }
  g$half <- (g$end - g$start) / 2000
  p <- ggplot()
  if (!is.null(nb$links) && nrow(nb$links)) {
    p <- p + geom_segment(data = nb$links, aes(x = hrel, xend = mrel, y = 1.9, yend = 1.1), color = "#9db7d5", alpha = 0.7)
  }
  p + geom_segment(data = g, aes(x = rel - half, xend = rel + half, y = sp, yend = sp, color = grp), linewidth = 5) +
    geom_text(data = g[g$grp %in% c("Protein-coding gene", "Target"), ],
              aes(x = rel, y = sp + ifelse(sp == 2, 0.18, -0.18), label = symbol),
              size = 3, check_overlap = TRUE, family = kr_font) +
    scale_color_manual(values = c("Target" = "#e0403a", "Protein-coding gene" = "#2f6db5", "Non-coding RNA" = "#e0a030", "Other" = "#b0b0b0"), name = NULL) +
    scale_y_continuous(breaks = c(1, 2), labels = c(paste("Mouse", msym), paste("Human", hsym)), limits = c(0.6, 2.4)) +
    labs(x = "Distance from the target (kb; mouse is flipped so that the target has the same direction as in human)", y = NULL) +
    theme_minimal(base_size = 13, base_family = kr_font) +
    theme(legend.position = "top", panel.grid.minor = element_blank())
}

# M4: genes in the same Reactome pathways (real data)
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

# ---- Server ----
server <- function(input, output, session) {

  observeEvent(input$reset, {
    for (f in c("f_target", "f_drug", "f_disease")) updateTextInput(session, f, value = "")
    updateCheckboxGroupInput(session, "f_result", selected = c("Approved", "Stopped for lack of efficacy"))
    updateCheckboxInput(session, "f_hasm1", value = FALSE)
    updateCheckboxInput(session, "f_noappr", value = TRUE)
    updateCheckboxInput(session, "f_broad", value = FALSE)
  })

  # Filters on the left and sorting. The same rules apply to the drug-target-disease table (tri) and the drug-disease table (pairs_all)
  #   (in the drug-disease table the target cell is a joined list, so a target search means "any target of that drug matches")
  apply_filters <- function(x) {
    if (!isTRUE(input$f_all)) {
    has <- function(col, q) grepl(tolower(trimws(q)), tolower(col), fixed = TRUE)
    if (input$f_target != "") x <- x[has(x$target, input$f_target) | has(x$targetId, input$f_target), ]
    if (input$f_drug != "") x <- x[has(x$drug, input$f_drug) | has(x$drugId, input$f_drug), ]
    if (input$f_disease != "") x <- x[has(x$disease, input$f_disease) | has(x$diseaseId, input$f_disease), ]
    x <- x[x$result %in% input$f_result, ]
    if (isTRUE(input$f_hasm1)) x <- x[!is.na(x$m1), ]
    # Decided 2026-12-12: pairs with a broad disease term are hidden by default (shown again when checked)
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
  filtered <- reactive(apply_filters(tri))   # plots and outcome tables are always built from the drug-target-disease rows
  # Rows shown in the ranking table, depending on the chosen unit
  table_rows <- reactive(if (identical(input$unit, "pair")) apply_filters(pairs_all) else filtered())

  fmt <- function(n) format(n, big.mark = ",")
  output$n_rows_label <- renderText(if (identical(input$unit, "pair")) "Drug-disease" else "Drug-target-disease")
  # The number boxes at the top also reflect the filters above the table columns (Clinical outcome, Drug type, ...) (requested 2026-12-11).
  #   rows_all = row numbers left after the column filters and the search (reported by DT)
  shown_rows <- reactive({
    x <- table_rows(); i <- input$rank_table_rows_all
    if (is.null(i)) x else x[i[i <= nrow(x)], ]
  })
  output$n_rows <- renderText(fmt(nrow(shown_rows())))
  # The outcome plots also use only the rows left by the column filters (decided 2026-12-11, always applied + a note on the screen).
  #   In the drug-disease unit, the target rows (tri) of the remaining drug-disease pairs are used. Waits 0.6 s so that it does not redraw at every keystroke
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
        sprintf("Column filters of the ranking table are on: of %s rows, %s are plotted. Filtering by a score range cuts the distribution, so the comparison is then meaningless.",
                fmt(nrow(table_rows())), fmt(nrow(shown_rows()))))
  })
  output$n_drug <- renderText(fmt(length(unique(shown_rows()$drugId))))
  output$n_target <- renderText(fmt(length(unique(unlist(strsplit(shown_rows()$targetId, ", ", fixed = TRUE))))))
  output$n_disease <- renderText(fmt(length(unique(shown_rows()$diseaseId))))

  # Columns shown in the table. Columns with a fixed list of values (Clinical outcome, Approval source, Cancer) are factors, so they are filtered from a list.
  # The factor levels are fixed from the whole data set (the choices stay the same when the left filters remove rows)
  show_df <- function(x) data.frame(
    Rank = x$rank,
    Drug = x$drug, Target = x$target, Disease = x$disease,
    `Combined` = x$total, `M1 Sequence` = x$m1, `M2 Binding pocket` = x$m2, `M3 Context` = x$m3, `M4 GRN` = x$m4,
    `Clinical outcome` = factor(x$result, res_order),
    # most recent date among the reports that decided the outcome (requested 2026-12-11). Stopped / Ongoing = end date ("(planned)" if in the future), Approved = year (EMA and PMDA only)
    `Outcome date` = x$resultDate,
    # verdict from mouse experiments (requested 2026-12-13). Only small-molecule pairs stopped for lack of efficacy were judged. The rest are "Not judged"
    `Mouse verdict` = factor(if (is.null(x$mouseVerdict)) "Not judged" else x$mouseVerdict, mouse_levels),
    # animal evidence described in the trial protocol (ClinicalTrials.gov) (requested 2026-12-13). Kept separate from the PubMed verdict
    `Mouse verdict (protocol)` = factor(if (is.null(x$protocolVerdict)) "Not judged" else x$protocolVerdict, protocol_levels),
    `Approval source` = factor(ifelse(x$approvalSources == "", "(none)", x$approvalSources), source_levels),
    # per drug: approved for any disease = Yes, withdrawal record = WITHDRAWAL (requested 2026-12-10)
    `Drug approved` = factor(x$drugApproval, appr_levels),
    `Number of targets` = x$nTargets,
    # every disease is in the OT disease table, so no row has an unknown cancer status (hence only "Yes" and "No")
    Cancer = factor(ifelse(x$isCancer %in% TRUE, "Yes", "No"), c("Yes", "No")),
    # 10 disease groups (by keywords and the disease classification table; requested 2026-12-06). Several groups are joined with "; ". Text search above the column
    `Disease group` = gsub("(^|; )\\d+ ", "\\1", x$group10),
    # drug type (OT drug_molecule.drugType, ChEMBL; requested 2026-12-07). Chosen from a list above the column
    `Drug type` = factor(dtype_label[ifelse(is.na(x$drugType), "Unknown", x$drugType)], unique(dtype_label)),
    # the next broader and narrower diseases of the same drug, with their outcomes (shown only; outcomes are not transferred). Text search above the column (requested 2026-12-04)
    `Broader disease` = x$parentDiseases, `Narrower disease` = x$childDiseases,
    check.names = FALSE
  )

  # The table is drawn once; when the left filters change, only the rows are replaced (replaceData).
  # Redrawing would stack a second set of range sliders and shrink their ranges to the current rows.
  output$rank_table <- renderDT({
    show <- show_df(isolate(table_rows()))
    datatable(show, rownames = FALSE, selection = "single", escape = TRUE, filter = "top",
              extensions = "FixedColumns", fillContainer = FALSE,
              options = list(pageLength = 15, scrollX = TRUE, ordering = TRUE, searching = TRUE,
                             # when scrolling sideways, only the Rank and Drug columns stay pinned on the left (requested 2026-12-08; before: 4 columns, up to Target and Disease)
                             fixedColumns = list(leftColumns = 2),
                             # score cells: two decimals, and "NA" when there is no value (requested 2026-12-02)
                             columnDefs = list(list(className = "dt-right", targets = 4:8,
                                                    render = JS("function(d, type) {",
                                                                "  var na = (d === null || d === '' || d === 'NA');",
                                                                "  if (type !== 'display') return na ? null : d;",
                                                                "  return na ? '<span style=\"color:#999;\">NA</span>' : Number(d).toFixed(2);",
                                                                "}"))))) |>
      formatStyle("Combined", background = styleColorBar(c(0, 100), "#cdbaf0"),
                  backgroundSize = "95% 70%", backgroundRepeat = "no-repeat", backgroundPosition = "center",
                  fontWeight = "bold") |>
      formatStyle("M1 Sequence", background = styleColorBar(c(0, 100), "#b9d3f2"),
                  backgroundSize = "95% 70%", backgroundRepeat = "no-repeat", backgroundPosition = "center") |>
      formatStyle("Clinical outcome", color = "white", fontSize = "12px",
                  backgroundColor = styleEqual(res_order, unname(res_color[res_order])))
  }, server = TRUE)

  rank_proxy <- dataTableProxy("rank_table")
  observeEvent(table_rows(), {
    replaceData(rank_proxy, show_df(table_rows()), resetPaging = TRUE, rownames = FALSE, clearSelection = "all")
  }, ignoreInit = TRUE)

  # i-th table row -> one drug-target-disease row. For the drug-disease table, the row of the target that gave the score (module)
  as_triple <- function(i, module = "total") {
    r <- table_rows()[i, ]
    if (identical(input$unit, "pair")) tri[r[[paste0("rep_", module)]], ] else r
  }

  # ---- Row selected -> details below ----
  chosen <- reactive({
    i <- input$rank_table_rows_selected
    if (length(i) == 0) return(NULL)
    as_triple(i)
  })

  bar <- function(v, col, na_text = "No value (no mouse counterpart)") {
    if (is.na(v)) return(span(class = "unk", na_text))
    div(style = "display:flex; align-items:center; gap:8px;",
        div(class = "bar-bg", div(class = "bar", style = sprintf("width:%s%%; background:%s;", v, col))),
        span(style = "min-width:40px; text-align:right;", sprintf("%.2f", v)))
  }

  fmm_table <- function(r) {
    fmm_row <- function(name, v, col, note, na_text = "No value (no mouse counterpart)")
      tags$tr(tags$td(name), tags$td(style = "width:55%;", bar(v, col, na_text)), tags$td(note))
    tags$table(class = "table table-sm",
      fmm_row(strong("Combined score"), r$total, "#5b2bb5", "", "???"),
      fmm_row("M1 Sequence", r$m1, "#1f6fd1",
              if (is.na(r$m1)) "" else span(class = "real", sprintf("Real data: mouse %s, %s", r$mouseGene, r$m1Basis))),
      fmm_row("M2 Binding pocket", r$m2, "#e0a030", "", "Not computed (click the M2 cell for the reason)"),
      fmm_row("M3 Genomic context", r$m3, "#e0a030", "", "???"),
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
            sprintf("Drug type: %s; targets of this drug: %d. Therapeutic area: %s%s.", r$drugType, r$nTargets,
                    ifelse(is.na(r$therapeuticArea), "-", r$therapeuticArea), ifelse(r$isCancer %in% TRUE, " (cancer)", "")))
        ),
        card(
          card_header(span("Clinical outcome: ", span(class = "tag", style = sprintf("background:%s;", res_color[[r$result]]), r$result))),
          tags$ul(
            tags$li(sprintf("Approval source: %s%s", ifelse(r$approvalSources == "", "none", r$approvalSources),
                            ifelse(is.na(r$approvalYear), "", sprintf(" (earliest record: %s)", r$approvalYear)))),
            if (r$withdrawal) tags$li(strong("Has a WITHDRAWAL record")),
            tags$li(sprintf("Highest clinical phase: %s", ifelse(r$bestPhase == "", "-", r$bestPhase))),
            tags$li(sprintf("Trials stopped for lack of efficacy: %s", ifelse(r$negativeTrials == "", "none", r$negativeTrials))),
            if (!is.null(r$relatedDiseases) && r$relatedDiseases != "")
              tags$li(sprintf("Broader and narrower diseases of the same drug (each has its own outcome; outcomes are not transferred): %s", r$relatedDiseases)),
            tags$li(sprintf("Reports: %d (table below)", r$nReports))
          )
        )
      ),
      card(card_header("Source reports (drug-disease)"),
           card_body(DTOutput("detail_reports", height = "auto"), fillable = FALSE))
    )
  })

  output$detail_reports <- renderDT({
    r <- chosen(); req(r)
    rp <- reports[reports$drugId == r$drugId & reports$diseaseId == r$diseaseId, ]
    link <- ifelse(is.na(rp$url) | rp$url == "", rp$reportId, sprintf('<a href="%s" target="_blank">%s</a>', rp$url, rp$reportId))
    short <- function(s) ifelse(is.na(s), "", ifelse(nchar(s) > 120, paste0(substr(s, 1, 120), "…"), s))
    datatable(data.frame(Report = link, Stage = rp$stage, Source = rp$source,
                         trialPhase = rp$trialPhase, trialOverallStatus = rp$trialOverallStatus,
                         trialWhyStopped = rp$trialWhyStopped, trialStopReasonCategories = rp$trialStopReasonCategories,
                         Year = rp$year, Title = short(rp$title), check.names = FALSE),
              rownames = FALSE, escape = FALSE, fillContainer = FALSE, filter = "top",
              options = list(pageLength = 5, scrollX = TRUE))
  })

  # ---- Score cell clicked -> evidence pop-up ----
  pop <- reactiveVal(NULL)   # list(row = chosen row, module = "m1".."m4"/"total")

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

  # Alignment used in the pop-ups (computed once per target)
  aln_cache <- new.env()
  get_alignment <- function(targetId) {
    if (!is.null(aln_cache[[targetId]])) return(aln_cache[[targetId]])
    p <- prot[prot$targetId == targetId, ]
    if (nrow(p) == 0 || is.na(p$humanSeq) || is.na(p$mouseSeq)) return(NULL)
    al <- align_pair(p$humanSeq, p$mouseSeq)
    aln_cache[[targetId]] <- al
    al
  }

  # Pocket residues to mark in the 3D view (fixed 2026-12-08: an empty list was sent before, so the pocket did not show).
  #   Human = UniProt positions from the M2 evidence, mouse = the same positions moved through the human-mouse alignment (gaps without a mouse residue cannot be marked),
  #   PDB pairs = author numbering of that crystal structure chain (computed in prepare_rank_data.R). same / diff = whether the residue is the same in mouse.
  #   Lists are sent with as.list (a vector of length 1 would otherwise become a single number instead of a JSON array).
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
    if (is.null(ev)) return(p("This is an older ranking data set without binding-site evidence."))
    i <- match(paste(r$drugId, r$targetId, sep = "|"), rownames(ev))
    if (is.na(i)) return(p(if (isTRUE(r$drugType == "Small molecule"))
      "There are no M2 data for this compound-target pair." else "M2 is not computed for this drug. Only small molecules are compared at present."))
    e <- ev[i, ]
    source_label <- if (is.na(e$pocket_source)) "none" else switch(e$pocket_source,
      PDB = "PDB (experimental human structure with the same drug bound)",
      predicted = "P2Rank (top-ranked predicted site on the human protein)", e$pocket_source)
    reason <- switch(e$status, ok = NULL, no_mouse = "No matching mouse protein was found in the data.",
      no_pocket = "No binding site was found on the human protein.", no_sequence = "There is no protein sequence to compare.",
      low_plddt = "No score: at least half of the predicted pocket consists of residues with low AlphaFold confidence (pLDDT below 50), or fewer than 5 residues are left after removing them.",
      too_long = "The sequences are longer than the alignment limit.", pdb_not_mapped = "The experimental site could not be mapped to positions in the human sequence.",
      no_standard_residues = "No position is left for the distance calculation after excluding non-standard residues.",
      "The score cannot be computed.")
    compared <- e$status %in% c("ok", "no_standard_residues")
    changed <- if (compared && !is.na(e$changes)) {
      x <- strsplit(e$changes, " ", fixed = TRUE)[[1]]
      if (weighted_m2) {
        distances <- strsplit(as.character(e$change_distances), " ", fixed = TRUE)[[1]]
        distances[distances == "excluded"] <- "excluded (non-standard)"
      }
      tags$table(class = "table table-sm", tags$thead(tags$tr(tags$th("Human position"), tags$th("Human"), tags$th("Mouse"),
        if (weighted_m2) tags$th("Grantham distance"))),
        tags$tbody(lapply(seq_along(x), function(j) {
          a <- x[j]
          tags$tr(tags$td(substr(a, 2, nchar(a) - 1)), tags$td(substr(a, 1, 1)), tags$td(substring(a, nchar(a))),
                  if (weighted_m2) tags$td(distances[j]))
        })))
    } else if (e$status == "ok") p("No residue differs.") else p("No comparison available")
    tagList(
      p(strong("Pocket source: "), source_label),
      if (e$status == "ok" && weighted_m2) p(strong(sprintf("M2 score (Grantham): %.2f / 100", r$m2)),
        sprintf(" = distance sum %d ÷ (215 × %d positions used) × 100", e$grantham_sum, e$n_used))
      else if (e$status == "ok") p(strong(sprintf("M2 score (previous %% difference): %.2f%%", r$m2)))
      else p(strong("M2 score: NA (not computed). "), reason),
      if (weighted_m2 && compared) p(sprintf("Previous %% difference: %.2f%% (of %d residues, %d differ). Non-standard residues excluded: %d.",
        e$m2_pct, e$n_pocket, e$n_pocket - e$n_same, e$n_excluded)),
      p(strong("Human pocket positions (UniProt numbering): "),
        if (is.na(e$positions)) "No confirmed positions" else e$positions),
      h6("Changed residues (human → mouse)"), changed,
      p(class = "text-muted", if (weighted_m2) "The Grantham distance is the chemical difference between two amino acids. Identical residues count as 0. A - in the mouse sequence is a gap and counts as 215. Non-standard residues are left out of both the distance sum and the denominator."
        else "A - in the mouse sequence is a gap (no matching residue). It counts as a difference in the score.")
    )
  }

  modal_for <- function(r, module) {
    head_line <- sprintf("%s → %s → %s", r$drug, r$target, r$disease)
    p <- prot[prot$targetId == r$targetId, ]
    body <- switch(module,
      total = tagList(fmm_table(r), p("Click the score cell of a module to see the evidence for that module.")),
      m1 = if (r$targetId %in% MIR$targetId) {
        m <- MIR[MIR$targetId == r$targetId, ][1, ]
        tagList(
          p(span(class = "real", "Real data. "),
            sprintf("%s is a miRNA, so the functional product, the mature miRNA (miRBase), is compared instead of a protein. Aligned at the 5' end and compared letter by letter over the length of the shorter sequence: identity %.2f%% (M1 score = 100 - identity). The value based on the Ensembl precursor (hairpin) is %.2f%%.",
                    r$target, m$identity, m$ensemblIdentity)),
          p(strong("seed region (bases 2-8): "),
            sprintf("Human %s / mouse %s → %s", m$seedHuman, m$seedMouse, ifelse(m$seedSame, "same (the target mRNAs are probably almost the same)", "different (the target mRNAs may differ)"))),
          mirna_html(m),
          p(style = "font-size:0.85rem; color:#555;", "Yellow = seed region, red letter = base that differs between human and mouse, | = same base. Length differences at the 3' end come from miRBase annotation and are not counted.")
        )
      } else tagList(
        p(span(class = "real", "Real data. "),
          if (is.na(r$m1)) "No score: this target has no mouse counterpart gene in Ensembl (or the protein is too long)." else {
            g <- M1G[M1G$targetId == r$targetId, ][1, ]
            sprintf("M1 = 100 x sum of Grantham distances %s / (215 x %s human positions) = %.2f (identical residue 0, position missing in mouse 215, same rules as M2). Human %s and mouse %s (%s%s). Differing residues %.2f%% (previous value from Ensembl identity %.2f). Among %s clinical drug targets this is in the top %.1f%% (higher = more different).",
                    format(g$grantham_sum, big.mark = ","), format(g$n_used, big.mark = ","), r$m1, r$target, r$mouseGene, g$mouseSeqSource,
                    ifelse(g$orthologyType %in% "ortholog_one2one", ", one-to-one counterpart", sprintf(", not one-to-one: the lowest M1 among %d candidates", g$nCandidates)),
                    g$pct_diff, r$m1_pct, format(length(target_m1), big.mark = ","), 100 * mean(target_m1 >= r$m1))
          }),
        plotOutput("m1_hist", height = "220px"),
        h6(sprintf("Sequence alignment: human %s vs mouse %s (the sequences used for M1, BLOSUM62)", r$target, ifelse(r$mouseGene == "", "-", r$mouseGene))),
        uiOutput("m1_aln_summary"),
        plotOutput("m1_strip", height = "120px"),
        uiOutput("m1_aln_text")
      ),
      m2 = tagList(
        m2_details(r),
        # 2D structure of the drug (requested 2026-12-08). The viewer's browser fetches the picture drawn by ChEMBL.
        h6(sprintf("Drug structure: %s (%s)", r$drug, r$drugId)),
        tags$img(src = sprintf("https://www.ebi.ac.uk/chembl/api/data/image/%s.svg", r$drugId),
                 alt = paste(r$drug, "2D structure"), style = "max-width:100%; height:220px; border:1px solid #eee; border-radius:6px;",
                 onerror = "this.outerHTML='<p style=\"color:#999;\">Could not load the drug structure from ChEMBL.</p>'"),
        p(style = "font-size:0.8rem; color:#777;", "Picture: ChEMBL"),
        # PDB pairs: the crystal structure in which this drug is actually bound (requested 2026-12-08)
        {
          ev <- R$m2Evidence
          ei <- if (is.null(ev)) NA else match(paste(r$drugId, r$targetId, sep = "|"), rownames(ev))
          if (!is.na(ei) && identical(ev$pocket_source[ei], "PDB") && !is.null(ev$pdb) && !is.na(ev$pdb[ei])) tagList(
            h6(sprintf("Actual crystal structure: PDB %s (chain %s, drug code %s%s)", toupper(ev$pdb[ei]), ev$pdb_chain[ei], ev$ccd[ei],
                       ifelse(is.na(ev$pdb_resolution[ei]), "", sprintf(", resolution %s Å", ev$pdb_resolution[ei])))),
            p(style = "font-size:0.85rem; color:#555;",
              "Green sticks = drug, purple sticks = pocket residues that are the same in mouse, red sticks = pocket residues that differ in mouse. Structure: RCSB PDB. ",
              tags$a(href = sprintf("https://www.rcsb.org/structure/%s", toupper(ev$pdb[ei])), target = "_blank", "View at RCSB")),
            div(id = "mol_pdb", class = "mol", "Loading structure..."))
        },
        h6("AlphaFold 3D structure (human / mouse)"),
        p(style = "font-size:0.85rem; color:#555;",
          "Purple sticks = pocket residues that are the same in mouse, red sticks = pocket residues that differ (in the mouse picture, the same positions moved through the alignment; positions without a matching mouse residue are not shown). ",
          "Rotate and zoom with the mouse. The 3D shape is not used in the M2 score."),
        layout_columns(col_widths = c(6, 6),
          div(h6(sprintf("Human %s (%s)", r$target, ifelse(is.na(p$humanUniprot), "no UniProt entry", p$humanUniprot))),
              div(id = "mol_h", class = "mol", "Loading structure...")),
          div(h6(sprintf("Mouse %s (%s)", ifelse(is.na(p$mouseSymbol), "-", p$mouseSymbol), ifelse(is.na(p$mouseUniprot), "no UniProt entry", p$mouseUniprot))),
              if (is.na(p$mouseUniprot)) p("There is no mouse UniProt sequence, so the structure cannot be shown.")
              else div(id = "mol_m", class = "mol", "Loading structure...")))
      ),
      m3 = tagList(
        p(span(class = "real", "Positions of the neighboring genes and the human-mouse ortholog links are real data (Ensembl 116, Open Targets). "), "M3 score: ", unk()),
        uiOutput("m3_text"),
        plotOutput("m3_plot", height = "330px"),
        h6("Conservation of regulatory sequence"),
        p(unk()),
        ag_notice_short()
      ),
      m4 = tagList(
        p(span(class = "real", "The genes in the same Reactome pathways as the target (12 genes, most shared pathways first) and whether they have a mouse counterpart are real data. "), "M4 score: ", unk()),
        h6("Regulatory network (human vs mouse)"),
        p(unk()),
        h6("Genes in the same pathways"),
        tableOutput("m4_table")
      )
    )
    modalDialog(title = paste0(score_label[[module]], ": ", head_line), body, size = "xl", easyClose = TRUE,
                footer = modalButton("Close"))
  }

  # Plots and tables inside the pop-ups
  output$m1_hist <- renderPlot({
    s <- pop(); req(s, s$module == "m1", !is.na(s$row$m1), !(s$row$targetId %in% MIR$targetId))
    ggplot(data.frame(x = target_m1), aes(x)) +
      geom_histogram(binwidth = 1, fill = "#9db7d5", color = "white", boundary = 0) +
      geom_vline(xintercept = s$row$m1, color = "#e0403a", linewidth = 1) +
      annotate("text", x = s$row$m1, y = Inf, label = sprintf(" %s %.2f", s$row$target, s$row$m1),
               hjust = 0, vjust = 1.5, color = "#e0403a", family = kr_font) +
      labs(x = "M1 (Grantham-weighted, higher = more different): clinical drug targets", y = "Number of targets") +
      theme_minimal(base_size = 13, base_family = kr_font)
  })
  # The M1 alignment plot uses the sequences M1 was computed from (the chosen mouse candidate if not one-to-one; the Ensembl sequence if there is no Swiss-Prot entry)
  m1_al <- reactive({ s <- pop(); req(s, s$module == "m1"); g <- M1G[M1G$targetId == s$row$targetId, ]
    if (!nrow(g) || is.na(g$humanSeqUsed[1]) || is.na(g$mouseSeqUsed[1])) return(NULL); align_pair(g$humanSeqUsed[1], g$mouseSeqUsed[1]) })
  output$m1_aln_summary <- renderUI({
    al <- m1_al()
    if (is.null(al)) return(p("The alignment cannot be shown because the mouse sequence is missing or too long."))
    hl <- sum(!is.na(al$hpos)); n <- table(factor(al$type, c("same", "similar", "different", "gap")))
    p(sprintf("Alignment length %d; %d human / %d mouse residues. Same %d (%.1f%% of the human length), similar %d, different %d, gap %d.",
              nrow(al), hl, sum(!is.na(al$mpos)), n[["same"]], 100 * n[["same"]] / hl, n[["similar"]], n[["different"]], n[["gap"]]))
  })
  output$m1_strip <- renderPlot({ al <- m1_al(); req(al); plot_align_strip(al) })
  output$m1_aln_text <- renderUI({
    al <- m1_al(); req(al)
    s <- pop()$row
    div(class = "aln", align_text(al, paste0("Human ", s$target), "Mouse"))
  })

  m3_nb <- reactive({ s <- pop(); req(s, s$module == "m3"); neighborhood(s$row$targetId) })
  output$m3_text <- renderUI({
    nb <- m3_nb()
    if (is.null(nb$m)) return(p("The position of the mouse counterpart gene is not available, so only the human side is shown."))
    hpc <- nb$h[nb$h$biotype == "protein_coding" & nb$h$id != nb$t$id, ]
    kept <- sum(hpc$id %in% EV$orth$human[EV$orth$mouse %in% nb$m$id])
    p(sprintf("Within 500 kb on each side: %d human genes (%d protein-coding) and %d mouse genes. Of the %d protein-coding genes on the human side, %d are also nearby in mouse (connecting lines).",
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
    validate(need(!is.null(g), "This target has no Reactome pathway information."))
    data.frame(Gene = g$nodes$symbol, `Shared pathways` = g$nodes$shared,
               `Mouse counterpart` = ifelse(g$nodes$mouse, "yes", "no"),
               Pathways = ifelse(nchar(g$nodes$pathways) > 110, paste0(substr(g$nodes$pathways, 1, 110), "…"), g$nodes$pathways),
               check.names = FALSE)
  })

  # ---- Scores by outcome ----
  # Requested 2026-12-05: order = approved, lack of efficacy, other reasons, ongoing, undetermined / show significant differences with p values / add plots per disease group
  # Statistics: Wilcoxon rank-sum test (two-sided) for each pair of outcomes, BH adjustment over the 10 pairs. Only pairs with adjusted p < 0.05 get a bracket and p value.
  # One point = one drug (decided 2026-12-05): within a clinical outcome (and disease group), one mean over the target scores of each drug.
  #   A drug that also has another outcome appears there separately. Only targets with a score are averaged.
  plot_order <- c("Approved", "Stopped for lack of efficacy", "Stopped for other reasons", "Ongoing", "Undetermined")
  # by: column used to split into panels (values joined with "; "): therapeuticAreas (OT areas), icd10, icd11. Empty values go to the `none` panel
  score_d <- function(x, by_area = FALSE, by = if (by_area) "therapeuticAreas" else NULL, none = "(no disease group)") {
    d <- data.frame(result = factor(x$result, plot_order), drugId = x$drugId, targetId = x$targetId, v = x[[input$sort_by]],
                    panel = if (!is.null(by)) ifelse(is.na(x[[by]]), none, x[[by]]) else "All")
    # By disease group: a disease goes into every group (chapter) it belongs to, so it can appear in several panels (decided 2026-12-05)
    if (!is.null(by)) { a <- strsplit(d$panel, "; ", fixed = TRUE); d <- d[rep(seq_len(nrow(d)), lengths(a)), ]; d$panel <- unlist(a) }
    d <- d[!is.na(d$v) & !is.na(d$result), ]
    if (nrow(d) == 0) return(data.frame(result = factor(character(0), plot_order), drugId = character(0), panel = character(0), v = numeric(0), x = integer(0)))
    # mean target score per drug (each target counted once). rowsum instead of aggregate for speed (2026-12-06)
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
  # Computed once when the filters change and shared by the plot, its height and the table (faster, 2026-12-06)
  # The plot is a fixed-size PNG that does not stretch with the screen (requested 2026-12-06: right click, save, use in a paper).
  # It is shown at W x H px; the file has 2x resolution (144 dpi).
  fig_w <- 984
  png_out <- function(g, W, H, alt) {
    f <- tempfile(fileext = ".png")
    png(f, width = W * 2, height = H * 2, res = 144, type = "cairo", bg = "white"); print(g); dev.off()
    list(src = f, width = W, height = H, contentType = "image/png", alt = alt)
  }
  # ---- Plots per disease group (decided 2026-12-10: heat map removed, only approved vs lack of efficacy, same look as the plot above) ----
  # One panel = one disease group (first = all diseases). Approved and Stopped for lack of efficacy side by side: point = one drug (mean target score within that outcome and group),
  #   notched box (25th-75th percentile, notch = 95% interval of the median), whiskers = minimum to maximum, half violin (width proportional to the number of drugs within the panel), number of drugs (n) on top.
  # Test: one Wilcoxon rank-sum test per panel; BH adjustment over the disease group panels only (all-diseases panel: unadjusted p). Only significant panels get a bracket + stars (* < 0.05, ** < 0.01, *** < 0.001).
  # A drug can be in several disease group panels, so the panels are not independent (read each one on its own).
  grp_res <- c("Approved", "Stopped for lack of efficacy")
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
    # The all-diseases panel contains all the others, so it is left out of the adjustment and keeps its own p (decided 2026-12-11)
    pt$adj <- pt$p; g <- !grepl("^00 ", pt$panel); pt$adj[g] <- p.adjust(pt$p[g], "BH")
    rg <- diff(range(d$v)); if (rg == 0) rg <- 1; top <- max(d$v)
    st$ytop <- top + 0.06 * rg
    # Requested 2026-12-11: stars if p < 0.05 after adjustment; dagger (†, exploratory) if p < 0.05 only before adjustment
    br <- pt[!is.na(pt$p) & pt$p < 0.05, ]
    if (nrow(br)) {
      br$y <- top + 0.17 * rg; br$tick <- 0.025 * rg
      br$lab <- ifelse(br$adj < 0.001, "***", ifelse(br$adj < 0.01, "**", ifelse(br$adj < 0.05, "*", "†")))
      br$ty <- br$y + ifelse(br$lab == "†", 0.035 * rg, 0)   # the dagger hangs low and would touch the bracket, so it is raised a little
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
      scale_x_continuous(breaks = 1:2, labels = c("Approved", "Stopped for\nlack of efficacy"), limits = c(0.5, 2.5)) +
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
  grp_h <- function(n_panel) 60 + 168 * ceiling(n_panel / 4)   # panel height 300 -> 210 (2026-12-10) -> 168 (2026-12-11, 80%)
  # Width of the plot area (reported by the browser). Below 700px counts as a narrow screen. The plot is at least 560 (narrow) / 900px wide; if it does not fit, scroll sideways
  out_w <- function(id) { w <- session$clientData[[paste0("output_", id, "_width")]]; if (is.null(w) || w == 0) 1000 else w }
  is_compact <- function(id) out_w(id) < 700
  plot_w <- function(id) max(out_w(id), if (is_compact(id)) 560 else 900)
  # ---- By ICD chapter (Scores by outcome tab, ICD-10 and ICD-11 side by side; requested 2026-12-06) ----
  # For each drug type tab: one table and the approved vs lack of efficacy plot per disease group (2026-12-10: violin plot above removed). Hidden tabs are drawn when opened (2026-12-07)
  main_types <- unlist(lapply(type_tabs, `[[`, "types"))
  for (k in names(type_tabs)) local({
    k <- k; ty <- type_tabs[[k]]$types
    fx <- reactive({ x <- plot_rows_d(); if (is.null(ty)) x else if (identical(ty, "OTHER")) x[!(x$drugType %in% setdiff(main_types, "OTHER")), ] else x[x$drugType %in% ty, ] })
    sd_all <- reactive(score_d(fx()))
    sd_grp <- reactive(score_d(fx(), by = "group10", none = "11 Other"))
    output[[paste0("by_grp_", k)]] <- renderImage({
      d <- sd_grp()
      a <- sd_all(); if (nrow(a) > 0) { a$panel <- "00 All diseases"; d <- rbind(d, a[, names(d)]) }   # first panel = all diseases (requested 2026-12-07)
      validate(need(nrow(d) > 0, "No drug of this type has a score."))
      d <- d[as.character(d$result) %in% grp_res, ]
      validate(need(nrow(d) > 0, "No drug of this type that was approved or stopped for lack of efficacy has a score."))
      png_out(grp_plot(d), fig_w, grp_h(length(unique(d$panel))), paste("Approved vs stopped for lack of efficacy, by disease group:", type_tabs[[k]]$label))
    }, deleteFile = TRUE)
    # The table uses the same unit as the plot (one drug = one mean target score). Drugs = n in the plot. No score = drugs without any target score (e.g. no mouse counterpart gene)
    output[[paste0("by_result_table_", k)]] <- renderTable({
      x <- fx(); d <- sd_all()
      # Decided 2026-12-10: only the two groups Approved and Stopped for lack of efficacy
      all_drugs <- split(x$drugId, factor(x$result, grp_res))
      s <- split(d$v, factor(as.character(d$result), grp_res))
      data.frame(`Clinical outcome` = grp_res, Drugs = vapply(s, length, 0L),
                 `No score` = vapply(grp_res, function(r) length(setdiff(unique(all_drugs[[r]]), d$drugId[d$result == r])), 0L),
                 Median = vapply(s, function(a) if (length(a)) round(median(a), 2) else NA_real_, 0),
                 Mean = vapply(s, function(a) if (length(a)) round(mean(a), 2) else NA_real_, 0), check.names = FALSE)
    })
  })
}

shinyApp(ui, server)
