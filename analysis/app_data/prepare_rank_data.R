# 03_shiny_species-gap_v1: build the ranking table data (one score per drug-target-disease row)
#
# Run (in the repository root):
#   mamba run -n species-gap Rscript analysis/app_data/prepare_rank_data.R
# Output: web/data/rank.rds (the file the app reads)
#   The app (web/app.R) only reads this file and shows it (decided 2026-12-24). Every column it shows is made here, including
#   the disease groups, the cancer column, the drug-approved column and the drug-disease table, which the app computed itself before.
#
# One row = one (drug, target, disease).
#   drug-disease: OT clinical_report, reports with exactly one drug name (placebo not counted) and a disease id
#   drug-target: OT clinical_target (every target with an Ensembl gene id)
#   drug id: only ids of salt, hydrate and solvate forms are merged into the parent id (decided 2026-12-02, salt_to_parent.R).
#          Isotope-labeled drugs, such as deuterated drugs and radiotherapeutics, are different drugs and are not merged.
#          Example: MIROGABALIN BESYLATE (CHEMBL3545257) -> MIROGABALIN (CHEMBL3545125). The molecule that binds the target is the same.
# Scores (0-100, higher = human and mouse differ more. Decided 2026-12-06: most different = 100. This reversed the decision of 2026-12-01 (most similar = 100))
#   (decided 2026-12-01: M1 sequence, M2 structure, M3 context, M4 GRN)
#   M1 sequence (target)                  : real value, human-mouse protein sequence identity % (Ensembl 116)
#   M2 binding pocket (compound x target) : mean Grantham distance between the human and mouse pocket residues, scaled to 0-100
#   M3 genomic context (target)           : not analyzed yet, so NA (plan: AlphaGenome)
#   M4 GRN (target x disease)             : not analyzed yet, so NA
#   Combined score = M2-M4 turned into 0-1 percentiles per module, then averaged over the modules that have a value (2026-12-10: M1 left out)
#   For now M1-M4, the combined score and the M2 evidence are left empty (NA) (decided 2026-12-24): this script builds the
#   human clinical outcomes only (see section 4).
# Clinical outcome (decided 2026-12-01): approved anywhere = approved. Approval sources and withdrawal records are kept separately.
# Downloaded source files are never modified.

suppressMessages(library(arrow))

# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
# Open Targets 26.12 (upgraded 2026-12-17). 26.09 counted every ATC classification code as an approval, so
#   drugs that are not approved yet looked approved (bermekimab etc., 20% of the approved pairs). 26.12 fixed this:
#   "ATC references no longer set a drug as approved on their own". The previous release is in raw/opentargets/20261125
ot <- file.path(species_data, "raw", "opentargets", "20261217")
read_ot <- function(name) as_arrow_table(open_dataset(file.path(ot, name)))

# Drug id of a salt form -> parent drug id. Different drugs, such as isotope-labeled ones, are not merged (rules in salt_to_parent.R)
source("analysis/app_data/salt_to_parent.R")
to_parent <- make_to_parent(ot)

# ---- 1. Reports: one drug name + a disease id ----
cr <- as.data.frame(read_ot("clinical_report")[, c(
  "id", "clinicalStage", "source", "drugs", "diseases", "trialOverallStatus",
  "trialStopReasonCategories", "year", "trialStudyType", "qualityControls", "trialStartDate")])
n_all <- nrow(cr)

# Report quality filter (decided 2026-12-03, same rules as the ct-validation paper)
#   - trialStudyType: only interventional studies (INTERVENTIONAL) or empty (records that are not trials: approval agencies, DailyMed, etc.)
#   - qualityControls: drop reports flagged INDIRECT_PRIMARY_PURPOSE or PHASE_IV_NOT_APPROVED
#   - trialOverallStatus = WITHDRAWN (cancelled before enrolling patients): dropped
cr <- cr[is.na(cr$trialStudyType) | cr$trialStudyType == "INTERVENTIONAL", ]
bad_qc <- vapply(cr$qualityControls, function(q) any(q %in% c("INDIRECT_PRIMARY_PURPOSE", "PHASE_IV_NOT_APPROVED")), FALSE)
cr <- cr[!bad_qc, ]
cr <- cr[is.na(cr$trialOverallStatus) | cr$trialOverallStatus != "WITHDRAWN", ]
n_qc <- nrow(cr)

drug_names <- lapply(cr$drugs, function(d) {
  if (is.null(d) || nrow(d) == 0) return(character(0))
  nm <- tolower(d$drugFromSource)
  unique(nm[!grepl("placebo", nm)])
})
drug_ids <- lapply(cr$drugs, function(d) {
  if (is.null(d) || nrow(d) == 0) return(character(0))
  nm <- tolower(d$drugFromSource)
  unique(to_parent(as.character(na.omit(d$drugId[!grepl("placebo", nm)]))))
})
one_drug <- lengths(drug_names) == 1 & lengths(drug_ids) == 1

# Check for combination product names (requested 2026-12-17). OT 26.12 sometimes joins the drug names of a report into one entry and keeps
#   the id of only one ingredient (e.g. "buprenorphine and naloxone" -> only BUPRENORPHINE), so counting names and ids
#   cannot remove all combinations. They are removed with combo_names.tsv, a list judged by name.
#   ' + ' (blanks on both sides) is removed automatically because all 26 such names are combinations. A + without blanks, as in '(+)-' or 'cd34+', does not count.
#   Commas, slashes and ' and ' are not removed automatically, because they are far more often single drugs: chemical names (1,2,4-triazole), development codes (cp-751,871), bispecific antibodies (pd-l1/ctla4 bsab),
#   vaccine serotypes (hpv-16/18). New candidates that are not in the list are reported instead.
combo_tbl <- read.delim("analysis/app_data/tables/combo_names.tsv", comment.char = "#", colClasses = "character")
combo_list <- tolower(trimws(combo_tbl$name))
one_nm <- vapply(drug_names, function(n) if (length(n) == 1) n else NA_character_, "")
is_combo <- one_drug & (grepl(" \\+ ", one_nm) | one_nm %in% combo_list)
cand <- unique(one_nm[one_drug & !is_combo & grepl(" and |/|,", one_nm)])
cat("Reports removed because of a combination name:", sum(is_combo, na.rm = TRUE),
    "| candidate names not reviewed:", length(cand), "\n")
if (length(cand)) writeLines(sort(cand), "outputs/combo_candidates.txt")   # look through it if it grows with a new release
one_drug <- one_drug & !is_combo

# Approval per drug (decided 2026-12-11): approval reports without a disease id or with several drugs (combinations) also count as
#   "this drug is approved somewhere". The ranking table and the plots still use only reports with a disease id and one drug;
#   this list is used only for the "Drug approved" column and the "exclude drugs in several groups" filter of the app.
#   Example: none of the 15 approval reports of MYCOPHENOLATE MOFETIL has a disease id, so it used to remain "not approved".
k_ap <- which(cr$clinicalStage %in% "APPROVAL" & lengths(drug_ids) > 0)
no_dis <- vapply(cr$diseases, function(s) is.null(s) || nrow(s) == 0 || all(is.na(s$diseaseId)), FALSE)
nk <- lengths(drug_ids[k_ap])
aa <- data.frame(drugId = unlist(drug_ids[k_ap]), noDisease = rep(one_drug[k_ap] & no_dis[k_ap], nk),
                 combo = rep(!one_drug[k_ap], nk), source = rep(cr$source[k_ap], nk), stringsAsFactors = FALSE)
approval_any <- do.call(rbind, lapply(split(aa, aa$drugId), function(a)
  data.frame(drugId = a$drugId[1], noDisease = any(a$noDisease), combo = any(a$combo),
             sources = paste(sort(unique(a$source)), collapse = ", "), stringsAsFactors = FALSE)))
rownames(approval_any) <- NULL
cat("Drugs with an approval report (any number of drugs, with or without a disease id):", nrow(approval_any), "\n")
cr <- cr[one_drug, ]
cr$drugId <- unlist(drug_ids[one_drug])
n_one <- nrow(cr)

dis_ids <- lapply(cr$diseases, function(s) if (is.null(s) || nrow(s) == 0) character(0) else unique(na.omit(s$diseaseId)))

# Filling in disease ids (decided 2026-12-18, option A): only for trials to which OT assigned no disease id at all,
#   ids are taken from the MeSH disease terms that NLM assigned on ClinicalTrials.gov (AACT browse_conditions, mesh-list).
#   MeSH id -> OT disease id goes through dbXRefs (MESH:D......) of the OT disease table, using only MeSH ids linked to exactly one disease id.
#   Reports that already have an OT id are left alone (MeSH is a coarser classification and would add broader diseases on top).
#   Example: for NCT00940095 (CLAZOSENTAN, CONSCIOUS-2) OT kept only "cerebral vasospasm" without an id;
#   MeSH adds subarachnoid hemorrhage, intracranial vasospasm and hemorrhage.
mesh_names <- read.delim(file.path(species_data, "processed", "mesh", "mesh2026_terms.tsv"), quote = "",
                         colClasses = "character")
mesh_names <- mesh_names[mesh_names$kind == "desc", c("ui", "name")]
bc <- readRDS(file.path(species_data, "raw", "aact", "snapshot_20261101", "browse_conditions.rds"))
bc <- bc[bc$mesh_type == "mesh-list", c("nct_id", "mesh_term")]
bc$ui <- mesh_names$ui[match(bc$mesh_term, mesh_names$name)]
ot_dis <- as.data.frame(read_ot("disease")[, c("id", "dbXRefs")])
mx <- data.frame(ui = unlist(ot_dis$dbXRefs), did = rep(ot_dis$id, lengths(ot_dis$dbXRefs)), stringsAsFactors = FALSE)
mx <- unique(mx[grepl("^MESH:", mx$ui, ignore.case = TRUE), ]); mx$ui <- sub("^MESH:", "", mx$ui, ignore.case = TRUE)
mx <- mx[mx$ui %in% names(which(table(mx$ui) == 1)), ]
bc$did <- mx$did[match(bc$ui, mx$ui)]
bc <- unique(bc[!is.na(bc$did), c("nct_id", "did")])
mesh_ids <- split(bc$did, tolower(bc$nct_id))
no_id <- which(lengths(dis_ids) == 0 & cr$id %in% names(mesh_ids))
dis_ids[no_id] <- mesh_ids[cr$id[no_id]]
cat("Trials whose disease id was filled in from MeSH:", length(no_id), "\n")
k <- rep(seq_len(nrow(cr)), lengths(dis_ids))
rd <- data.frame(
  reportId = cr$id[k], drugId = cr$drugId[k], diseaseId = unlist(dis_ids),
  stage = cr$clinicalStage[k], source = cr$source[k], status = cr$trialOverallStatus[k],
  negative = vapply(cr$trialStopReasonCategories, function(x) "Negative" %in% x, FALSE)[k],
  year = cr$year[k], stringsAsFactors = FALSE
)
# Report date (requested 2026-12-11): start date for ClinicalTrials.gov (trialStartDate), year for approval reports (EMA and PMDA only). NA if neither exists
rd$date <- ifelse(!is.na(cr$trialStartDate[k]), format(cr$trialStartDate[k]), ifelse(!is.na(cr$year[k]), as.character(cr$year[k]), NA_character_))
# Stopped reports use the end date (decided 2026-12-11): ClinicalTrials.gov completion_date (AACT snapshot of 2026-11-01). OT has no end date
aact <- readRDS(file.path(species_data, "raw", "aact", "snapshot_20261101", "studies.rds"))
rd$endDate <- as.character(as.Date(aact$completion_date[match(toupper(rd$reportId), toupper(aact$nct_id))]))
rd$endType <- aact$completion_date_type[match(toupper(rd$reportId), toupper(aact$nct_id))]   # ACTUAL / ESTIMATED
cat("Reports", n_all, "-> one drug name", n_one, "-> (report x disease) with a disease id", nrow(rd), "\n")

# Fixes to single reports (decided 2026-12-11): reports for which the OT data are wrong are listed with their evidence in report_fixes.tsv and fixed before the outcome is decided.
#   remove = treat the report as if it did not exist (e.g. it is really a combination but only one drug is listed)
#   clear lack-of-efficacy flag = the stop reason is not lack of efficacy but OT assigned Negative
#   add lack-of-efficacy flag = the original stop reason is lack of efficacy (including failure of another trial of the same drug) but OT did not assign Negative (2026-12-11)
rf <- read.delim("analysis/app_data/tables/report_fixes.tsv", comment.char = "#", colClasses = "character")
if (!all(rf$reportId %in% rd$reportId)) stop("report_fixes.tsv lists reports that are not in the data: ",
                                            paste(rf$reportId[!rf$reportId %in% rd$reportId], collapse = ", "))
if (!all(rf$action %in% c("remove", "clear lack-of-efficacy flag", "add lack-of-efficacy flag"))) stop("action in report_fixes.tsv must be one of: remove / clear lack-of-efficacy flag / add lack-of-efficacy flag")
rd <- rd[!rd$reportId %in% rf$reportId[rf$action == "remove"], ]
rd$negative[rd$reportId %in% rf$reportId[rf$action == "clear lack-of-efficacy flag"]] <- FALSE
rd$negative[rd$reportId %in% rf$reportId[rf$action == "add lack-of-efficacy flag"]] <- TRUE   # added 2026-12-11
cat("Fixes to single reports:", nrow(rf), "->", nrow(rd), "rows left\n")

# ---- 2. Clinical outcome per drug-disease pair ----
stage_order <- c("UNKNOWN", "PRECLINICAL", "IND", "EARLY_PHASE_1", "PHASE_1", "PHASE_1_2",
                 "PHASE_2", "PHASE_2_3", "PHASE_3", "PREAPPROVAL", "APPROVAL", "PHASE_4", "WITHDRAWAL")
ongoing <- c("RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION", "SUSPENDED")
rd$key <- paste(rd$drugId, rd$diseaseId)
g <- split(seq_len(nrow(rd)), rd$key)

paste_u <- function(x) paste(sort(unique(x[!is.na(x) & x != ""])), collapse = ", ")
dd <- data.frame(key = names(g), stringsAsFactors = FALSE)
first <- vapply(g, `[`, 0L, 1)
dd$drugId <- rd$drugId[first]
dd$diseaseId <- rd$diseaseId[first]
dd$hasApproval <- vapply(g, function(i) any(rd$stage[i] == "APPROVAL"), FALSE)
dd$approvalSources <- vapply(g, function(i) paste_u(rd$source[i][rd$stage[i] == "APPROVAL"]), "")
dd$approvalYear <- vapply(g, function(i) {
  y <- rd$year[i][rd$stage[i] == "APPROVAL"]; y <- y[!is.na(y)]
  if (length(y)) min(y) else NA_integer_
}, 0L)
dd$withdrawal <- vapply(g, function(i) any(rd$stage[i] == "WITHDRAWAL"), FALSE)
dd$isOngoing <- vapply(g, function(i) any(rd$status[i] %in% ongoing), FALSE)
dd$negativeTrials <- vapply(g, function(i) paste_u(rd$reportId[i][rd$negative[i]]), "")
dd$hasPhase4 <- vapply(g, function(i) any(rd$stage[i] == "PHASE_4"), FALSE)
dd$hasTerminated <- vapply(g, function(i) any(rd$status[i] %in% "TERMINATED"), FALSE)
dd$bestPhase <- vapply(g, function(i) {
  s <- rd$stage[i][rd$stage[i] %in% stage_order[4:10]]
  if (length(s)) stage_order[max(match(s, stage_order))] else ""
}, "")
dd$nReports <- lengths(g)
dd$result <- ifelse(dd$hasApproval, "Approved",
              ifelse(dd$isOngoing, "Ongoing",
              ifelse(dd$negativeTrials != "", "Stopped for lack of efficacy",
              ifelse(dd$hasTerminated, "Stopped for other reasons", "Undetermined"))))

# Manual corrections (decided 2026-12-10): pairs that the OT data alone would classify wrongly are listed with their evidence in result_overrides.tsv; only the outcome is changed.
#   Example: DROTRECOGIN ALFA - sepsis. OT has only a TTD approval record, but the EU approval was withdrawn in 2011 for lack of efficacy.
ov <- read.delim("analysis/app_data/tables/result_overrides.tsv", comment.char = "#", colClasses = "character")
ov_key <- paste(ov$drugId, ov$diseaseId)
if (!all(ov_key %in% dd$key)) stop("result_overrides.tsv lists drug-disease pairs that are not in the data: ",
                                    paste(ov_key[!ov_key %in% dd$key], collapse = ", "))
io <- match(ov_key, dd$key)
dd$resultNote <- ""
dd$resultNote[io] <- sprintf("Manual correction: %s -> %s. %s (%s)", dd$result[io], ov$result, ov$reason, ov$source_url)
dd$result[io] <- ov$result
# Date of the report that decided the outcome (requested 2026-12-11). The most recent date among the reports that met the rule for that outcome (decided 2026-12-11):
#   Approved = APPROVAL reports, Ongoing = reports with a running status (recruiting, ...), Stopped for lack of efficacy = Negative reports, Stopped for other reasons = TERMINATED reports.
#   Date: Stopped for lack of efficacy, Stopped for other reasons, Ongoing = end date (completion_date, with "(planned)" if in the future); Approved = year (EMA and PMDA only; FDA etc. have no date).
#   Undetermined has no deciding report, so it uses the latest end date among all reports of the pair (decided 2026-12-11). Empty if no report has a date.
crit <- function(i, res) switch(res, "Approved" = rd$stage[i] == "APPROVAL", "Ongoing" = rd$status[i] %in% ongoing,
                                "Stopped for lack of efficacy" = rd$negative[i], "Stopped for other reasons" = rd$status[i] %in% "TERMINATED", rep(TRUE, length(i)))   # Undetermined = all reports of the pair
dd$resultDate <- unname(mapply(function(i, res) {
  j <- i[crit(i, res)]
  if (!res %in% c("Stopped for lack of efficacy", "Stopped for other reasons", "Ongoing", "Undetermined")) { d <- rd$date[j]; d <- d[!is.na(d)]; return(if (length(d)) max(d) else NA_character_) }
  j <- j[!is.na(rd$endDate[j])]; if (!length(j)) return(NA_character_)
  j <- j[which.max(as.Date(rd$endDate[j]))]; paste0(rd$endDate[j], ifelse(rd$endType[j] %in% "ESTIMATED", " (planned)", "")) },
                              g[dd$key], dd$result))
print(tapply(!is.na(dd$resultDate), dd$result, mean))   # share of pairs with a date, per outcome
cat("Manually corrected drug-disease pairs:", length(io), "\n")
cat("Drug-disease pairs", nrow(dd), "\n")

# ---- 3. Join with drug-target into drug-target-disease ----
ct <- as.data.frame(read_ot("clinical_target")[, c("drugId", "targetId")])
ct$drugId <- to_parent(ct$drugId)            # salt -> parent (same rule as above)
ct <- unique(ct)
tg <- as.data.frame(read_ot("target")[, c("id", "approvedSymbol", "biotype")])
# Targets (decided 2026-12-02): every target with an Ensembl gene id (ENSG) is used, whatever its type.
#   Besides protein-coding genes this includes antibody and T cell receptor gene segments (e.g. OMALIZUMAB -> IGHE) and miRNAs (e.g. MIRAVIRSEN -> MIR122).
#   miRNA targets are not proteins, so M1 and M2 can be NA. (All 1,548 targets of clinical_target in OT 26.09 are ENSG)
ct <- ct[ct$targetId %in% tg$id, ]
ct$nTargets <- as.integer(table(ct$drugId)[ct$drugId])

tr <- merge(dd, ct, by = "drugId")
cat("Drug-target-disease", nrow(tr), "(drugs", length(unique(tr$drugId)), "/ targets", length(unique(tr$targetId)),
    "/ diseases", length(unique(tr$diseaseId)), ")\n")

# Add names
dm <- as.data.frame(read_ot("drug_molecule")[, c("id", "name", "drugType")])
ds <- as.data.frame(read_ot("disease")[, c("id", "name", "parents", "ancestors", "therapeuticAreas")])
tr$drug <- dm$name[match(tr$drugId, dm$id)]
tr$drugType <- dm$drugType[match(tr$drugId, dm$id)]
tr$target <- tg$approvedSymbol[match(tr$targetId, tg$id)]
kd <- match(tr$diseaseId, ds$id)
tr$disease <- ds$name[kd]
cancer_id <- "MONDO_0005070"   # neoplasm (OT 26.09)
is_cancer_d <- vapply(seq_len(nrow(ds)), function(i) ds$id[i] == cancer_id || cancer_id %in% ds$ancestors[[i]], FALSE)
tr$isCancer <- is_cancer_d[kd]
# Cancer rule (decided 2026-12-11; moved here from the app on 2026-12-24): is the thing the drug aims at a tumor (cells that have accumulated somatic mutations)?
#   Tumors carry different mutations in each person, which mixes with the mouse-human difference, so they are kept apart.
#   = under MONDO neoplasm (above) + tables/cancer_extra.tsv (23 precancers, tumor syndromes, etc.).
#   The old keyword rule (tumor etc. in the name, OT area "cancer or benign tumor") was dropped: it also caught prostatic hyperplasia, cancer pain and pseudotumor cerebri.
cx <- read.delim("analysis/app_data/tables/cancer_extra.tsv", comment.char = "#", colClasses = "character")
tr$isCancer <- tr$isCancer %in% TRUE | tr$diseaseId %in% cx$diseaseId
ta_first <- vapply(ds$therapeuticAreas, function(x) if (length(x)) x[1] else NA_character_, "")
tr$therapeuticArea <- ds$name[match(ta_first[kd], ds$id)]
# All therapeutic areas (names from OT disease.therapeuticAreas, joined with "; "). One disease can appear in several panels of the per-group plots (decided 2026-12-05)
ta_all <- vapply(ds$therapeuticAreas, function(x) if (length(x)) paste(ds$name[match(x, ds$id)], collapse = "; ") else NA_character_, "")
tr$therapeuticAreas <- ta_all[kd]
# 10 disease groups (decided 2026-12-06: the keyword method of the Google Sheet "disease classification table", applied to the OT diseases; moved here from the app on 2026-12-24).
#   Cancer = the isCancer column above. Others = keywords in the OT therapeutic area names (therapeuticAreas above).
#   A disease that matches several groups goes into all of them (joined with "; "). One that matches none goes into "11 Other".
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
grp_of <- function(dis, areas, cancer) {
  areas <- tolower(ifelse(is.na(areas), "", areas))
  g <- vapply(names(grp_kw), function(nm) if (nm == "01 Cancer") cancer
                                          else grepl(grp_kw[[nm]], areas), logical(length(dis)))
  if (is.null(dim(g))) g <- matrix(g, nrow = 1, dimnames = list(NULL, names(grp_kw)))
  g[g[, "01 Cancer"], names(grp_kw) != "01 Cancer"] <- FALSE
  out <- apply(g, 1, function(r) paste(names(grp_kw)[r], collapse = "; "))
  ifelse(out == "", "11 Other", out)
}
ug <- unique(tr[, c("diseaseId", "disease", "therapeuticAreas", "isCancer")])
ug$group10 <- grp_of(ug$disease, ug$therapeuticAreas, ug$isCancer)
tr$group10 <- ug$group10[match(tr$diseaseId, ug$diseaseId)]

# ---- 4. Scores ----
# M1-M4 and their evidence are left empty (NA) for now (decided 2026-12-24), so this script needs only the human clinical data above.
#   The previous score code is in the git history of this file (commit 78d28c7).
tr$identity <- NA_real_
tr$mouseGene <- ""
tr$m1Basis <- ""
tr$m1 <- NA_real_
tr$m1_pct <- NA_real_
tr$m2 <- NA_real_
tr$m3 <- NA_real_
tr$m4 <- NA_real_
# The app looks up the M2 evidence of a pair in this table. It keeps its columns but has no rows until M2 is added back.
m2_cols <- c("drugId", "targetId", "humanUniprot", "pocket_source", "status", "m2", "m2_pct",
             "n_pocket", "n_same", "positions", "changes", "change_distances", "n_used", "n_excluded", "grantham_sum",
             "pdb", "pdb_chain", "ccd", "ligand_chain", "pdb_resolution", "pdb_same", "pdb_diff")
m2_evidence <- as.data.frame(setNames(rep(list(character(0)), length(m2_cols)), m2_cols), stringsAsFactors = FALSE)

# Combined score = M2-M4 turned into 0-1 percentiles per module, then the mean over modules that have a value (mean, na.rm = TRUE) x 100
#   (decided 2026-12-10: M1 sequence is left out and only M2-M4 are combined. M1 is only shown on its own)
#   (decided 2026-12-02: mean of percentiles). NA if no module has a value.
pct <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  r <- rank(x, na.last = "keep", ties.method = "average"); (r - 1) / (sum(!is.na(x)) - 1)
}
P <- cbind(pct(tr$m2), pct(tr$m3), pct(tr$m4))   # M1 does not go into the combined score (decided 2026-12-10)
tr$total <- round(100 * rowMeans(P, na.rm = TRUE), 2)
tr$total[is.nan(tr$total)] <- NA_real_

# Broader and narrower diseases: shown only, outcomes are not transferred (decided 2026-12-03)
#   If the direct parent or a direct child of a disease is in the ranking table for the same drug, that disease and its outcome are listed.
#   Parents that are too broad (therapeutic areas, neoplasm, cancer, carcinoma, Pain) are left out.
broad <- c(unique(unlist(ds$therapeuticAreas)), ds$id[ds$name %in% c("neoplasm", "cancer", "carcinoma", "Pain")])
par_of <- setNames(lapply(ds$parents, function(p) setdiff(p, broad)), ds$id)
dname <- setNames(ds$name, ds$id)
pr <- unique(tr[, c("drugId", "diseaseId", "result")])
pr_res <- setNames(pr$result, paste(pr$drugId, pr$diseaseId))
rel_of <- function(drug, dis_set, d) {
  up <- intersect(par_of[[d]], dis_set)
  down <- dis_set[vapply(dis_set, function(c) d %in% par_of[[c]], FALSE)]
  f <- function(ids) paste(sprintf("%s (%s)", dname[ids], pr_res[paste(drug, ids)]), collapse = ", ")
  c(up = f(up), down = f(down))
}
rel <- do.call(rbind, unname(lapply(split(seq_len(nrow(pr)), pr$drugId), function(i) {
  ds_i <- pr$diseaseId[i]
  m <- t(vapply(ds_i, function(d) rel_of(pr$drugId[i[1]], ds_i, d), c(up = "", down = "")))
  rownames(m) <- paste(pr$drugId[i], ds_i); m
})))[paste(pr$drugId, pr$diseaseId), , drop = FALSE]
pr$up <- rel[, "up"]; pr$down <- rel[, "down"]
# One line for the details view (same form as before) + two columns shown directly in the ranking table (requested 2026-12-04)
pr$related <- ifelse(pr$up != "", paste0("Broader: ", pr$up), "")
pr$related <- ifelse(pr$down != "", ifelse(pr$related != "", paste0(pr$related, " / Narrower: ", pr$down), paste0("Narrower: ", pr$down)), pr$related)
km <- match(paste(tr$drugId, tr$diseaseId), paste(pr$drugId, pr$diseaseId))
tr$relatedDiseases <- pr$related[km]
tr$parentDiseases <- pr$up[km]
tr$childDiseases <- pr$down[km]
cat("Drug-disease pairs with a broader or narrower disease:", sum(pr$related != ""),
    "(broader", sum(pr$up != ""), "/ narrower", sum(pr$down != ""), ") / drug-target-disease rows:", sum(tr$relatedDiseases != ""), "\n")

# Pairs whose disease is too broad are left out of the analysis (decided 2026-12-12).
#   List: tables/broad_disease_review.tsv (116 diseases with 100 or more narrower diseases, sorted into broad / keep; every borderline case is broad; on 2026-12-14 inflammation, MS symptom measurement and rheumatic disorder were moved to keep)
#   The app hides them by default and has a checkbox to show them again.
bd_f <- "analysis/app_data/tables/broad_disease_review.tsv"
if (file.exists(bd_f)) {
  bd <- read.delim(bd_f, sep = "\t", quote = "", stringsAsFactors = FALSE)
  tr$broadDisease <- tr$diseaseId %in% bd$diseaseId[bd$scope == "broad"]
  cat("Broad disease terms:", sum(bd$scope == "broad"), "diseases /",
      length(unique(paste(tr$drugId, tr$diseaseId)[tr$broadDisease])), "pairs /", sum(tr$broadDisease), "rows\n")
} else {
  tr$broadDisease <- FALSE
  cat("Warning:", bd_f, "not found, so no disease is marked as broad\n")
}

# Verdict from mouse experiments (requested 2026-12-13). Small-molecule pairs stopped for lack of efficacy, judged from PubMed abstracts (mouse_judge_tool.py).
#   Judged pairs = the pair verdict in pair_judgments.tsv. Pairs left out of judging (disease too broad, symptom, etc.) = "Excluded".
#   Papers were found but none can be read (reviews, rat only, no abstract, etc.) = "No readable papers". No mouse paper found = "No mouse papers".
#   The rest (pairs not judged yet, such as approved ones) = "Not judged".
rtsv <- function(f) read.delim(f, sep = "\t", quote = "", stringsAsFactors = FALSE, colClasses = "character")
# The stored verdict files still hold Korean labels. to_en() turns them into the English labels used here.
#   The Korean labels are written as Unicode escapes to keep this file in English. A label that is not listed stops the script.
stored_labels <- matrix(c(
  "\ud5c8\uac00", "Approved",
  "\uc9c4\ud589 \uc911", "Ongoing",
  "\ud6a8\uacfc \ubd80\uc871 \uc911\ub2e8", "Stopped for lack of efficacy",
  "\uae30\ud0c0 \uc911\ub2e8", "Stopped for other reasons",
  "\ud310\ub2e8 \ubd88\uac00", "Undetermined",
  "\ud6a8\uacfc \uc788\uc74c", "Effective",
  "\ud6a8\uacfc \uc788\uc74c (\uc57d\ud568)", "Effective (weak)",
  "\uc5c7\uac08\ub9bc (\uac19\uc740 \uc218)", "Mixed (tie)",
  "\ud6a8\uacfc \uc5c6\uc74c (\uc57d\ud568)", "Not effective (weak)",
  "\ud6a8\uacfc \uc5c6\uc74c", "Not effective",
  "\ud310\uc815 \ubd88\uac00", "Cannot be judged",
  "\ud6a8\uacfc \uc788\uc74c (\uc885 \ubbf8\uae30\uc7ac)", "Effective (species not stated)",
  "\ubd88\ubd84\uba85", "Unclear",
  "\uadfc\uac70 \uc5c6\uc74c", "No evidence",
  "\uc77d\uc744 \uc218 \uc5c6\uc74c", "Unreadable",
  "\uacc4\ud68d\uc11c \uc5c6\uc74c", "No protocol"), ncol = 2, byrow = TRUE)
to_en <- function(x) {
  out <- ifelse(x %in% stored_labels[, 2], x, stored_labels[match(x, stored_labels[, 1]), 2])
  if (anyNA(out)) stop("Label without an English name: ", paste(unique(x[is.na(out)]), collapse = ", "))
  out
}
# Re-attaching the verdict keys (decided 2026-12-18): verdicts of pairs whose disease id changed in OT 26.12 are moved to the new id.
#   The pairs to move are listed by hand, with reasons, in disease_rekey.tsv (only the same disease or a broader/narrower one).
#   The same rule is used for the PubMed and the protocol verdicts. No paper is read again; only the place where the verdict is attached changes.
rk <- read.delim("analysis/app_data/tables/disease_rekey.tsv", comment.char = "#", quote = "", colClasses = "character")
mv <- function(tab, col) {
  i <- match(paste(rk$drugId, rk$oldDiseaseId), paste(tab$drugId, tab$diseaseId))
  add <- tab[i[!is.na(i)], ]; add$diseaseId <- rk$newDiseaseId[!is.na(i)]
  cat("  Verdict keys moved (", col, "):", nrow(add), "rows\n")
  rbind(tab, add)
}
jd <- file.path(species_data, "processed", "pubmed_mouse", "20261212")
pj_f <- file.path(jd, "judgments", "pair_judgments.tsv")
tr$mouseVerdict <- "Not judged"
if (file.exists(pj_f)) {
  key <- paste(tr$drugId, tr$diseaseId)
  # Search results are in one folder per date (first search 2026-12-12; pairs that came in later were searched on 12-18 and 12-19).
  #   Reading only the 12-12 folder would leave the later pairs as "Not judged" instead of "No mouse papers" or "No readable papers" (fixed 2026-12-19).
  #   If a pair is in several folders, the later folder is used (the 151 overlapping pairs all have the same number of papers).
  read_days <- function(pat, cols) {
    fs <- sort(Sys.glob(pat))
    x <- do.call(rbind, lapply(fs, function(f) rtsv(f)[, cols]))
    x <- x[to_en(x$result) == "Stopped for lack of efficacy", ]
    x[!duplicated(paste(x$drugId, x$diseaseId), fromLast = TRUE), ]
  }
  sp <- read_days(file.path(species_data, "raw", "pubmed_mouse", "*", "mouse_v2_pairs.tsv"),
                  c("drugId", "diseaseId", "result", "n_mouse"))
  tr$mouseVerdict[key %in% paste(sp$drugId, sp$diseaseId)[as.integer(sp$n_mouse) == 0]] <- "No mouse papers"
  ps <- read_days(file.path(species_data, "processed", "pubmed_mouse", "*", "pair_summary.tsv"),
                  c("drugId", "diseaseId", "result", "n_to_read"))
  tr$mouseVerdict[key %in% paste(ps$drugId, ps$diseaseId)[as.integer(ps$n_to_read) == 0]] <- "No readable papers"
  q <- rtsv(file.path(jd, "judgments", "queue.tsv"))
  sk <- rtsv(file.path(jd, "judgments", "skipped_broad_disease.tsv"))
  q <- unique(q[q$pair_no %in% sk$pair_no, c("drugId", "diseaseId")])
  tr$mouseVerdict[key %in% paste(q$drugId, q$diseaseId)] <- "Excluded"
  pj <- rtsv(pj_f)
  pj <- mv(pj, "PubMed")                       # move the keys with disease_rekey.tsv (see above)
  m <- match(key, paste(pj$drugId, pj$diseaseId))
  tr$mouseVerdict[!is.na(m)] <- to_en(pj$pair_verdict[m[!is.na(m)]])
  u <- !duplicated(key)
  cat("Mouse verdicts (drug-disease pairs):\n"); print(table(tr$mouseVerdict[u & tr$mouseVerdict != "Not judged"]))
} else {
  cat("Warning:", pj_f, "not found, so every mouse verdict is set to Not judged\n")
}

# Mouse verdict (protocol): animal evidence described in the ClinicalTrials.gov protocols (AACT provided_documents) of trials stopped for lack of efficacy.
# Output of protocol_tool.py merge. Pairs not stopped for lack of efficacy are "Not judged"
pp_f <- file.path(species_data, "processed", "ctgov_protocols", "20261213", "protocol_pair_verdicts.tsv")
tr$protocolVerdict <- "Not judged"
if (file.exists(pp_f)) {
  pp <- read.delim(pp_f, sep = "\t", quote = "", stringsAsFactors = FALSE, colClasses = "character")
  pp <- mv(pp, "protocol")                       # move the keys with the same disease_rekey.tsv as above
  m <- match(paste(tr$drugId, tr$diseaseId), paste(pp$drugId, pp$diseaseId))
  tr$protocolVerdict[!is.na(m)] <- to_en(pp$protocolVerdict[m[!is.na(m)]])
  u <- !duplicated(paste(tr$drugId, tr$diseaseId))
  cat("Mouse verdicts (protocol, drug-disease pairs):\n"); print(table(tr$protocolVerdict[u & tr$protocolVerdict != "Not judged"]))
} else {
  cat("Warning:", pp_f, "not found, so every protocol verdict is set to Not judged\n")
}
# Mouse verdict "Not eligible" (requested 2026-12-17; moved here from the app on 2026-12-24). The mouse-paper verdicts (pubmed_mouse_v2.R) and the
#   protocol verdicts (protocol_tool.py) were made only for small molecules among the pairs stopped for lack of efficacy.
#   The lack-of-efficacy pairs whose drug is not classed as a small molecule (antibody, protein, unknown, ...) were never eligible,
#   so they are shown separately from "Not judged", which reads as "not done yet".
not_sm <- tr$result == "Stopped for lack of efficacy" & (is.na(tr$drugType) | tr$drugType != "Small molecule")
tr$mouseVerdict[not_sm & tr$mouseVerdict == "Not judged"] <- "Not eligible"
tr$protocolVerdict[not_sm & tr$protocolVerdict == "Not judged"] <- "Not eligible"

# Drug approved (per drug, decided 2026-12-10; moved here from the app on 2026-12-24): "Yes" if there is an APPROVAL record for any disease, otherwise "No".
#   WITHDRAWAL records do not change the answer; they are only shown in parentheses. They give no reason
#   (business, safety and efficacy reasons are mixed) and most are EMA records for one product (brand).
#   Example: ATALUREN has no approval record, only an EMA withdrawal (2025-03-28, conditional approval not renewed because efficacy was not confirmed) -> "No (WITHDRAWAL)".
# Decided 2026-12-11: approval reports without a disease id and approval reports of combination products also count as "approved somewhere" (approval_any above).
#   They add no approved rows to the ranking table; they are used only for the parentheses in "Drug approved" and for the filter below (drug_results).
#   Yes = this table has an approved row (disease id present, single drug) / Yes (disease not given) = only approval reports without a disease id (e.g. FDA labels)
#   / Yes (combination) = approved only in a product together with other drugs (e.g. SACUBITRIL)
has_row <- unique(tr$drugId[tr$result == "Approved"])
appr_base <- ifelse(tr$drugId %in% has_row, "Yes",
             ifelse(tr$drugId %in% approval_any$drugId[approval_any$noDisease], "Yes (disease not given)",
             ifelse(tr$drugId %in% approval_any$drugId[approval_any$combo], "Yes (combination)", "No")))
wd <- tr$drugId %in% tr$drugId[tr$withdrawal %in% TRUE]
tr$drugApproval <- ifelse(!wd, appr_base, ifelse(grepl("\\)$", appr_base), sub("\\)$", ", WITHDRAWAL)", appr_base), paste0(appr_base, " (WITHDRAWAL)")))

keep <- c("drug", "drugId", "drugType", "nTargets", "target", "targetId", "mouseGene", "identity", "m1Basis",
          "disease", "diseaseId", "therapeuticArea", "therapeuticAreas", "isCancer", "group10", "broadDisease", "mouseVerdict", "protocolVerdict",
          "m1", "m1_pct", "m2", "m3", "m4", "total",
          "result", "resultDate", "resultNote", "approvalSources", "approvalYear", "withdrawal", "drugApproval", "bestPhase", "negativeTrials", "nReports", "relatedDiseases",
          "parentDiseases", "childDiseases")
tr <- tr[order(-tr$total, na.last = TRUE), keep]
rownames(tr) <- NULL

# Drug-disease table (decided 2026-12-10; moved here from the app on 2026-12-24): one row = drug + disease. Targets are joined into one cell,
#   M1-M4 are the highest score among the targets of that drug (higher = more different). The combined score is recomputed within this table
#   in the same way (mean of percentiles, pct() above). rep_* = row number (in triples) of the drug-target-disease row that gave that score;
#   the details view of the app shows that row.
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
pair_table <- make_pair_table(tr)
# Clinical outcomes of each drug, for the app filter that hides every row of a drug that falls into two or more of the checked outcomes (decided 2026-12-11).
#   A drug approved somewhere (Drug approved = Yes ...) gets one extra "Approved" entry (no rows are added to the ranking table).
drug_results <- unique(rbind(tr[, c("drugId", "result")],
                             data.frame(drugId = unique(tr$drugId[startsWith(tr$drugApproval, "Yes")]), result = "Approved")))
rownames(drug_results) <- NULL
cat("Drug-disease table:", nrow(pair_table), "rows\n")

# Source reports (shown when a row is clicked in the app): looked up by the drug-disease key
rep <- rd[, c("drugId", "diseaseId", "reportId", "stage", "source", "status", "negative", "year")]
# Four original OT columns are shown unchanged (trialStopReasonCategories is a list, so it is joined with "; ")
urls <- as.data.frame(read_ot("clinical_report")[, c("id", "url", "title", "trialPhase", "trialOverallStatus",
                                                     "trialWhyStopped", "trialStopReasonCategories")])
urls$trialStopReasonCategories <- vapply(urls$trialStopReasonCategories,
  function(x) if (is.null(x) || length(x) == 0) NA_character_ else paste(x, collapse = "; "), "")
rep <- cbind(rep, urls[match(rep$reportId, urls$id), c("url", "title", "trialPhase", "trialOverallStatus",
                                                       "trialWhyStopped", "trialStopReasonCategories")])

dir.create("web/data", showWarnings = FALSE)
saveRDS(list(made = Sys.time(), triples = tr, pairs = pair_table, drugResults = drug_results, reports = rep,
             m2Evidence = m2_evidence, approvalAny = approval_any,
             funnel = c(reports = n_all, quality = n_qc, one_drug = n_one, report_disease = nrow(rd),
                        drug_disease = nrow(dd), triples = nrow(tr))),
        "web/data/rank.rds")
cat("Saved: web/data/rank.rds\n")
print(table(tr$result))
