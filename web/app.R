# MINDGap (Model-organism INterspecies Divergence Gap) browser: drug-target-disease ranking table
#
# The app only reads data/rank.rds and shows it (decided 2026-12-24). Everything in that file is computed beforehand by
#   analysis/app_data/prepare_rank_data.R: clinical outcomes, M0-M3 scores, disease groups, the cancer column, the drug-approved column and the drug-disease table.
# Run:
#   mamba run -n species-gap Rscript analysis/app_data/prepare_rank_data.R           # in the repository root: writes web/data/rank.rds
#   cd web && mamba run -n species-gap Rscript -e 'shiny::runApp(".", port = 3839)'  # then start the app in this folder
#
# One row = (drug, target, disease). Scores are 0-100; higher = human and mouse differ more (decided 2026-12-06: most different = 100).
#   M0 sequence, M1 binding pocket, M2 context, M3 GRN. Combined score: M1-M3 are turned into percentiles per module, then averaged over the modules
#   that have a value (decided 2026-12-10: M0 left out). A score without a value is shown as NA; the app shows whatever rank.rds holds.
# Renamed 2026-12-28: the sequence score became M0 because it is not part of the combined score, and the other three moved up
#   (old M1 -> M0, old M2 -> M1, old M3 -> M2, old M4 -> M3). Only the names changed; no score is computed differently.
# Removed on 2026-12-24 because they computed in the app (see the git history of this file): the evidence pop-ups of the score cells
#   (alignment, 3D structures, neighboring genes, pathways, miRNA), the "Scores by outcome" tab and the filter "Only targets with a mouse counterpart gene".
# AlphaGenome notice (2026-12-08): sidebar and the "About the scores" tab (ag_notice_short, ag_notice_en)
# Logo: www/logo_hex2.png (picture provided 2026-12-01). www/logo_mindgap_banner.png was tried on 2026-12-03 (the earlier one was preferred; not used)

library(shiny)
library(bslib)
library(DT)

app_dir <- getwd()
if (!file.exists(file.path(app_dir, "data", "rank.rds")))
  stop("Cannot find data/rank.rds. Run the app from the app folder: ", app_dir)
R <- readRDS(file.path(app_dir, "data", "rank.rds"))
weighted_m1 <- "change_distances" %in% names(R$m1Evidence)   # wording of the M1 texts below

tri <- R$triples            # one row = drug + target + disease
pairs_all <- R$pairs        # one row = drug + disease; rep_total = the row of tri whose details are shown
# Clinical outcomes of each drug; a drug approved somewhere has an extra "Approved" entry. Used by the checkbox on the left (changed 2026-12-11):
#   a drug that falls into two or more of the checked clinical outcome groups loses all of its rows, so with any combination a drug appears in one group only.
#   This uses the whole data set, not the search filters.
res_by_drug <- R$drugResults
# Drug type labels (OT drug_molecule.drugType, ChEMBL)
dtype_label <- c("Small molecule" = "Small molecule", "Antibody" = "Antibody", "Protein" = "Protein", "Antibody drug conjugate" = "Antibody-drug conjugate",
              "Oligonucleotide" = "Oligonucleotide", "Gene" = "Gene", "Enzyme" = "Enzyme", "Oligosaccharide" = "Oligosaccharide", "Cell" = "Cell",
              "Vaccine component" = "Vaccine component", "Unknown" = "Unknown")
# Order of the choices in the "Drug approved" column (values made by prepare_rank_data.R)
appr_levels <- c("Yes", "Yes (WITHDRAWAL)", "Yes (disease not given)", "Yes (disease not given, WITHDRAWAL)", "Yes (combination)", "Yes (combination, WITHDRAWAL)",
                 "No", "No (WITHDRAWAL)")
stopifnot(all(tri$drugApproval %in% appr_levels))
# Order of the choices in the mouse verdict column (mouseVerdict from prepare_rank_data.R)
mouse_levels <- c("Effective", "Effective (weak)", "Mixed (tie)", "Not effective (weak)", "Not effective",
                  "Cannot be judged", "No readable papers", "No mouse papers", "Excluded", "Not eligible", "Not judged")
# Order of the choices in the mouse verdict (protocol) column (protocolVerdict from prepare_rank_data.R)
protocol_levels <- c("Effective", "Not effective", "Effective (species not stated)", "Unclear", "No evidence", "Unreadable",
                     "No protocol", "Not eligible", "Not judged")
reports <- R$reports

res_order <- c("Approved", "Ongoing", "Stopped for lack of efficacy", "Stopped for other reasons", "Undetermined")
res_color <- c("Approved" = "#1f7a4d", "Ongoing" = "#2f6db5", "Stopped for lack of efficacy" = "#b23b3b",
               "Stopped for other reasons" = "#8a6d1f", "Undetermined" = "#6b6b6b")

score_cols <- c("Combined score" = "total", "M0 Sequence" = "m0", "M1 Binding pocket" = "m1",
                "M2 Context" = "m2", "M3 GRN" = "m3")

# AlphaGenome notice (requested 2026-12-08). The M2 context score is planned to come from AlphaGenome predictions, so
#   the app carries the notices required by the terms (AlphaGenome Output Terms of Use, Additional Terms of Service):
#   the Output Terms sentence, how the output was modified, non-commercial research use, not for clinical use.
#   M2, and every combined score, rank and plot that includes M2, are AlphaGenome Derivatives and need the same notice.
#   Shown in: the left sidebar (all tabs) and the "About the scores" tab (full notice)
ag_terms_url <- "https://deepmind.google.com/science/alphagenome/output-terms"
ag_notice_en <- "By using this information, you agree to AlphaGenome Output Terms of Use found at"
ag_notice_short <- function() div(style = "font-size:12px; color:#555; margin-top:6px;",
  "The M2 context score, and any combined score, rank or plot that includes M2, are derived from AlphaGenome predictions. For non-commercial research use only; not for clinical use. ",
  tags$a(href = ag_terms_url, target = "_blank", "AlphaGenome Output Terms of Use"))

# List of approval sources (choices of the column filter)
source_levels <- c("(none)", sort(setdiff(unique(tri$approvalSources), "")))

theme <- bs_theme(version = 5, primary = "#5b2bb5", secondary = "#1f6fd1",
                  base_font = font_collection("Noto Sans CJK KR", "Noto Sans KR", "sans-serif"))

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
    tags$style(HTML("
      table.dataTable tbody td { vertical-align: middle; }
      table.dataTable thead th { white-space: nowrap; }
      .tag { display:inline-block; padding:1px 8px; border-radius:10px; font-size:12px; color:white; white-space:nowrap; }
      .unk { color:#999; font-weight:700; }
      .real { color:#1f7a4d; font-size:12px; }
      .bar-bg { background:#eee; border-radius:4px; height:12px; width:100%; }
      .bar { height:12px; border-radius:4px; }
      #rank_table, #detail_reports { height: auto !important; }
      /* The Drugs box opens the list of its drugs when clicked (requested 2026-12-24) */
      .mg-drug-box { cursor: pointer; }
      /* In that list, long drug names wrap; the id and the number of rows stay on one line */
      .mg-drug-list td:first-child { overflow-wrap: anywhere; }
      .mg-drug-list td:not(:first-child), .mg-drug-list th { white-space: nowrap; }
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
      /* Leave one blank line below the tabs (Ranking / About the scores) */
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
    # Decided 2026-12-12: pairs whose disease is too broad (neoplasm, cancer, adenocarcinoma, etc.) are hidden by default
    checkboxInput("f_broad", "Also show pairs with a broad disease term", FALSE),
    actionButton("reset", "Clear filters", class = "btn-sm")),
    hr(),
    div(class = "real", if (weighted_m1) "M0 uses the whole protein and M1 the residues of the compound binding site; both are Grantham distances (chemical difference)."
        else "M0 is the difference over the whole sequence, M1 the difference at the compound binding site."),
    div(style = "color:#777; font-size:12px;", "NA (no value) = pairs for which M1 cannot be computed, and M2 and M3, which are not analyzed yet."),
    ag_notice_short()
  ),
  navset_underline(
    nav_panel(
      "Ranking",
      # On a phone (narrow screen) the four number boxes are 2x2 and lower (requested 2026-12-11). On a wide screen they stay four in a row
      layout_columns(
        col_widths = breakpoints(xs = c(6, 6, 6, 6), md = c(3, 3, 3, 3)), fill = FALSE, class = "mg-counts",
        value_box(textOutput("n_rows_label"), textOutput("n_rows"), theme = "primary", height = "110px"),
        # Click = window with the list of these drugs (requested 2026-12-24)
        tagAppendAttributes(value_box("Drugs", textOutput("n_drug"), theme = "secondary", height = "110px", class = "mg-drug-box",
                                      onclick = "Shiny.setInputValue('drug_box_click', Date.now(), {priority: 'event'})"),
                            title = "Click for the list of these drugs"),
        value_box("Targets", textOutput("n_target"), theme = "secondary", height = "110px"),
        value_box("Diseases", textOutput("n_disease"), theme = "secondary", height = "110px")
      ),
      card(card_header("Ranking table: filter with the boxes above the columns (numbers by range, text by search). Click a row for details below"),
           card_body(DTOutput("rank_table", height = "auto"), fillable = FALSE),
           full_screen = TRUE, fill = FALSE),
      uiOutput("detail")
    ),
    nav_panel(
      "About the scores",
      tags$h5("One row = drug + target + disease"),
      tags$ul(
        tags$li("Report quality (same rules as the ct-validation paper): only interventional studies (INTERVENTIONAL) and records that are not clinical trials (approval agencies, DailyMed, etc.). Trials with the OT quality flags INDIRECT_PRIMARY_PURPOSE or PHASE_IV_NOT_APPROVED, and WITHDRAWN trials (cancelled before enrolling patients), are removed."),
        tags$li("Drug-disease: Open Targets 26.12 clinical_report, reports with exactly one drug name (placebo not counted, combination product names removed) and a disease id. Trials to which OT assigned no disease id are filled in from the MeSH disease terms of ClinicalTrials.gov. Drug ids of salt forms are merged into the parent drug id."),
        tags$li("Drug-target: Open Targets clinical_target. Every target with an Ensembl gene id is used, whatever its type (protein-coding genes, but also antibody gene segments and miRNAs; M0 and M1 can be NA for miRNA targets)."),
        tags$li(sprintf("Reports %s → after quality filter %s → exactly one drug name %s → drug-disease pairs %s → drug-target-disease rows %s.",
                        format(R$funnel[["reports"]], big.mark = ","), format(R$funnel[["quality"]], big.mark = ","),
                        format(R$funnel[["one_drug"]], big.mark = ","),
                        format(R$funnel[["drug_disease"]], big.mark = ","), format(R$funnel[["triples"]], big.mark = ",")))
      ),
      tags$h5("Scores (0-100, higher = human and mouse differ more)"),
      tags$table(class = "table table-sm",
        tags$tr(tags$th("Module"), tags$th("What is compared"), tags$th("Unit"), tags$th("Score")),
        tags$tr(tags$td("M0 Sequence"), tags$td("Sum of Grantham distances (chemical difference) over the whole protein ÷ (215 × number of human positions) × 100. Same rules as M1 (position missing in mouse = 215, non-standard residues excluded). If the mouse counterpart is not one-to-one, the lowest value among the candidates. For miRNA, % of differing bases in the mature miRNA"), tags$td("Target"),
                tags$td(span(class = "real", "Real data"))),
        tags$tr(tags$td("M1 Binding pocket"), tags$td(if (weighted_m1) "Mean Grantham distance (chemical difference) of the residues ÷ 215 × 100. Gap = 215, non-standard residues excluded." else "% of human pocket residues that differ in mouse (gaps included)"), tags$td("Compound x target"),
                tags$td("Only pairs that can be compared")),
        tags$tr(tags$td("M2 Context"), tags$td("Promoters, enhancers, ncRNAs, overlapping genes"), tags$td("Target"),
                tags$td("Not analyzed yet (NA)")),
        tags$tr(tags$td("M3 GRN"), tags$td("Pathways downstream of inhibiting the target (in the disease tissue)"), tags$td("Target x disease"),
                tags$td("Not analyzed yet (NA)")),
        tags$tr(tags$td(strong("Combined score")), tags$td("M1-M3 are turned into 0-1 percentiles per module, then averaged over the modules that have a value, x 100 (M0 sequence is not included)"),
                tags$td("Drug x target x disease"), tags$td("Only modules with a value (currently M1)"))
      ),
      tags$h5("AlphaGenome notice (M2 context)"),
      tags$ul(
        tags$li(strong(ag_notice_en, tags$a(href = ag_terms_url, target = "_blank", ag_terms_url))),
        tags$li("Applies to: the M2 context score, and any combined score, rank or plot that includes M2 (currently NA because M2 is not analyzed yet)."),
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

# ---- Server ----
server <- function(input, output, session) {

  observeEvent(input$reset, {
    for (f in c("f_target", "f_drug", "f_disease")) updateTextInput(session, f, value = "")
    updateCheckboxGroupInput(session, "f_result", selected = c("Approved", "Stopped for lack of efficacy"))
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
  # Rows shown in the ranking table, depending on the chosen unit
  table_rows <- reactive(apply_filters(if (identical(input$unit, "pair")) pairs_all else tri))

  fmt <- function(n) format(n, big.mark = ",")
  output$n_rows_label <- renderText(if (identical(input$unit, "pair")) "Drug-disease" else "Drug-target-disease")
  # The number boxes at the top also reflect the filters above the table columns (Clinical outcome, Drug type, ...) (requested 2026-12-11).
  #   rows_all = row numbers left after the column filters and the search (reported by DT)
  #   DT gives no rows_all (NULL) both before the table is drawn and when no row is left. So with a search or a column filter set,
  #   NULL means 0 rows (fixed 2026-12-24: the boxes showed all rows when the filters left none)
  shown_rows <- reactive({
    x <- table_rows(); i <- input$rank_table_rows_all
    searching <- any(nzchar(c(input$rank_table_search, input$rank_table_search_columns)))
    if (is.null(i)) { if (searching) x[0, ] else x } else x[i[i <= nrow(x)], ]
  })
  output$n_rows <- renderText(fmt(nrow(shown_rows())))
  output$n_drug <- renderText(fmt(length(unique(shown_rows()$drugId))))
  output$n_target <- renderText(fmt(length(unique(unlist(strsplit(shown_rows()$targetId, ", ", fixed = TRUE))))))
  output$n_disease <- renderText(fmt(length(unique(shown_rows()$diseaseId))))
  # Click on the Drugs box: window with the drugs counted in that box (requested 2026-12-24), i.e. of the rows left after the filters
  #   on the left, the filters above the columns and the search. One line per drug id (two ids can share a name), most rows first
  observeEvent(input$drug_box_click, {
    x <- shown_rows()
    ids <- unique(x$drugId)
    d <- data.frame(id = ids, drug = x$drug[match(ids, x$drugId)], rows = tabulate(match(x$drugId, ids), length(ids)))
    d <- d[order(-d$rows, d$drug, d$id), ]
    lines <- if (nrow(d) == 0) "" else
      paste0("<tr><td>", htmltools::htmlEscape(d$drug), "</td><td>", htmltools::htmlEscape(d$id), "</td><td class=\"text-end\">",
             formatC(d$rows, format = "d", big.mark = ","), "</td></tr>", collapse = "")
    unit <- if (identical(input$unit, "pair")) "Drug-disease" else "Drug-target-disease"
    showModal(modalDialog(
      title = paste0("Drugs in the current table (", fmt(nrow(d)), ")"),
      div(style = "color:#777; font-size:12px; margin-bottom:6px;", paste0("Rows = number of ", tolower(unit), " rows of each drug in the table.")),
      div(style = "max-height: 60vh; overflow-y: auto;",
          tags$table(class = "table table-sm table-striped mg-drug-list",
                     tags$thead(tags$tr(tags$th("Drug"), tags$th("ChEMBL ID"), tags$th(class = "text-end", "Rows"))),
                     tags$tbody(HTML(lines)))),
      footer = modalButton("Close"), easyClose = TRUE))
  })

  # Columns shown in the table. Columns with a fixed list of values (Clinical outcome, Approval source, Cancer) are factors, so they are filtered from a list.
  # The factor levels are fixed from the whole data set (the choices stay the same when the left filters remove rows)
  show_df <- function(x) data.frame(
    Rank = x$rank,
    Drug = x$drug, Target = x$target, Disease = x$disease,
    `Combined` = x$total, `M0 Sequence` = x$m0, `M1 Binding pocket` = x$m1, `M2 Context` = x$m2, `M3 GRN` = x$m3,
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
      formatStyle("M0 Sequence", background = styleColorBar(c(0, 100), "#b9d3f2"),
                  backgroundSize = "95% 70%", backgroundRepeat = "no-repeat", backgroundPosition = "center") |>
      formatStyle("Clinical outcome", color = "white", fontSize = "12px",
                  backgroundColor = styleEqual(res_order, unname(res_color[res_order])))
  }, server = TRUE)

  rank_proxy <- dataTableProxy("rank_table")
  observeEvent(table_rows(), {
    replaceData(rank_proxy, show_df(table_rows()), resetPaging = TRUE, rownames = FALSE, clearSelection = "all")
  }, ignoreInit = TRUE)

  # i-th table row -> one drug-target-disease row. For the drug-disease table, the row of the target that gave the combined score (rep_total)
  as_triple <- function(i) {
    r <- table_rows()[i, ]
    if (identical(input$unit, "pair")) tri[r$rep_total, ] else r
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
      fmm_row("M0 Sequence", r$m0, "#1f6fd1",
              if (is.na(r$m0)) "" else span(class = "real", sprintf("Real data: mouse %s, %s", r$mouseGene, r$m0Basis))),
      fmm_row("M1 Binding pocket", r$m1, "#e0a030", "", "Not computed"),
      fmm_row("M2 Genomic context", r$m2, "#e0a030", "", "???"),
      fmm_row("M3 GRN", r$m3, "#e0a030", "", "???")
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
}

shinyApp(ui, server)
