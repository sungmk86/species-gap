# MINDGap step by step: from the downloaded files to the ranking table of the app
#
# How to use: open R in the repository root (the species-gap folder) and run this file one line at a time, from the top.
# Nothing is saved or changed. Everything stays in the memory of your R session.
#
# We follow one drug, LADARIXIN, all the way through.
# The number after "->" is what you should see.
#
# This is the short, easy version of prepare_rank_data.R. It makes the same rows, clinical outcomes and scores.
# Left out: text shown only in the app (dates, source reports, broader/narrower diseases, pocket pictures) and the mouse verdicts.


# ==== 0. Get ready ====

library(arrow)                                          # reads the Open Targets files (Parquet)

data_dir <- "/srv/lab/data/species-gap/data"            # the only path to change on another computer
ot_dir   <- file.path(data_dir, "raw/opentargets/20261217")   # Open Targets 26.12
list.files(ot_dir)                                      # one folder = one table

# A small helper: read some columns of one Open Targets table
read_ot <- function(table, columns) {
  as.data.frame(as_arrow_table(open_dataset(file.path(ot_dir, table)))[, columns])
}


# ==== 1. Read the clinical reports ====
# One row = one report: a clinical trial, or an approval record from FDA, EMA, ...

reports <- read_ot("clinical_report", c("id", "clinicalStage", "source", "drugs", "diseases",
                                        "trialOverallStatus", "trialStopReasonCategories",
                                        "trialStudyType", "qualityControls"))
nrow(reports)                                           # -> 237073
head(reports[, c("id", "clinicalStage", "source", "trialOverallStatus")])
table(reports$clinicalStage)


# ==== 2. Keep only good reports ====

# 2a. Interventional studies, or records that are not trials (empty study type)
keep    <- is.na(reports$trialStudyType) | reports$trialStudyType == "INTERVENTIONAL"
table(keep)
reports <- reports[keep, ]

# 2b. Drop reports that Open Targets flagged as unreliable
bad_flags <- c("INDIRECT_PRIMARY_PURPOSE", "PHASE_IV_NOT_APPROVED")
is_bad    <- sapply(reports$qualityControls, function(flags) any(flags %in% bad_flags))
table(is_bad)
reports   <- reports[!is_bad, ]

# 2c. Drop trials cancelled before the first patient (WITHDRAWN)
reports <- reports[!reports$trialOverallStatus %in% "WITHDRAWN", ]
nrow(reports)                                           # -> 198536


# ==== 3. Keep reports with exactly one drug ====
# With two drugs we could not tell which one worked or failed.

# 3a. "drugs" is a small table inside each row. Unfold it: one row = one report + one drug
reports$drugs[[1]]                                      # the small table of the first report
n_drugs <- sapply(reports$drugs, NROW)
drugs <- data.frame(row    = rep(seq_len(nrow(reports)), n_drugs),
                    name   = tolower(unlist(lapply(reports$drugs, function(d) d$drugFromSource))),
                    drugId = unlist(lapply(reports$drugs, function(d) d$drugId)))
head(drugs)

# 3b. Placebo is not a drug
drugs <- drugs[!grepl("placebo", drugs$name), ]

# 3c. A salt form is the same drug, so it gets the id of its parent (e.g. MIROGABALIN BESYLATE -> MIROGABALIN)
source("analysis/app_data/salt_to_parent.R")
to_parent    <- make_to_parent(ot_dir)
drugs$drugId <- to_parent(drugs$drugId)

# 3d. Count the different names and the different ids in each report
names_per_report <- table(unique(drugs[, c("row", "name")])$row)
ids_per_report   <- table(unique(drugs[!is.na(drugs$drugId), c("row", "drugId")])$row)
one_name <- names(names_per_report)[names_per_report == 1]
one_id   <- names(ids_per_report)[ids_per_report == 1]
one_drug <- drugs[drugs$row %in% one_name & drugs$row %in% one_id & !is.na(drugs$drugId), ]
one_drug <- one_drug[!duplicated(one_drug$row), ]       # one row per report

# 3e. Some names hide two drugs, e.g. "buprenorphine and naloxone". Drop them
combos   <- read.delim("analysis/app_data/tables/combo_names.tsv", comment.char = "#", colClasses = "character")
is_combo <- grepl(" + ", one_drug$name, fixed = TRUE) | one_drug$name %in% tolower(trimws(combos$name))
sum(is_combo)                                           # -> 144
one_drug <- one_drug[!is_combo, ]

# 3f. Put the drug id next to its report
reports        <- reports[one_drug$row, ]
reports$drugId <- one_drug$drugId
nrow(reports)                                           # -> 124123

# Our example drug
molecules <- read_ot("drug_molecule", c("id", "name", "drugType"))
my_drug   <- molecules$id[molecules$name %in% "LADARIXIN"]
my_drug
reports[reports$drugId == my_drug, c("id", "clinicalStage", "trialOverallStatus")]


# ==== 4. Which disease was each report about? ====

# 4a. Unfold "diseases" in the same way: one row = one report + one disease
n_diseases <- sapply(reports$diseases, NROW)
report_disease <- data.frame(reportId  = rep(reports$id, n_diseases),
                             diseaseId = unlist(lapply(reports$diseases, function(d) d$diseaseId)))
report_disease <- unique(report_disease[!is.na(report_disease$diseaseId), ])
nrow(report_disease)

# 4b. Trials without any disease id: take the MeSH disease terms from ClinicalTrials.gov instead
no_disease <- setdiff(reports$id, report_disease$reportId)
length(no_disease)

mesh_terms <- readRDS(file.path(data_dir, "raw/aact/snapshot_20261101/browse_conditions.rds"))
mesh_terms <- mesh_terms[mesh_terms$mesh_type == "mesh-list", ]
head(mesh_terms[, c("nct_id", "mesh_term")])            # trial number + disease name

# disease name -> MeSH id
mesh_ids <- read.delim(file.path(data_dir, "processed/mesh/mesh2026_terms.tsv"), quote = "", colClasses = "character")
mesh_ids <- mesh_ids[mesh_ids$kind == "desc", ]
mesh_terms$meshId <- mesh_ids$ui[match(mesh_terms$mesh_term, mesh_ids$name)]

# MeSH id -> Open Targets disease id (only MeSH ids that point to exactly one disease)
diseases <- read_ot("disease", c("id", "name", "dbXRefs"))
links <- data.frame(meshId    = toupper(unlist(diseases$dbXRefs)),
                    diseaseId = rep(diseases$id, lengths(diseases$dbXRefs)))
links <- unique(links[startsWith(links$meshId, "MESH:"), ])
links$meshId <- sub("MESH:", "", links$meshId)
links <- links[!links$meshId %in% links$meshId[duplicated(links$meshId)], ]
mesh_terms$diseaseId <- links$diseaseId[match(mesh_terms$meshId, links$meshId)]

filled <- data.frame(reportId = tolower(mesh_terms$nct_id), diseaseId = mesh_terms$diseaseId)
filled <- unique(filled[filled$reportId %in% no_disease & !is.na(filled$diseaseId), ])
length(unique(filled$reportId))                         # -> 2075 trials got a disease this way

report_disease <- rbind(report_disease, filled)
nrow(report_disease)                                    # -> 137881

# 4c. Add what we need to know about each report
r <- match(report_disease$reportId, reports$id)
report_disease$drugId   <- reports$drugId[r]
report_disease$stage    <- reports$clinicalStage[r]
report_disease$status   <- reports$trialOverallStatus[r]
report_disease$negative <- sapply(reports$trialStopReasonCategories[r], function(x) "Negative" %in% x)   # stopped for lack of efficacy

# 4d. A few reports are wrong in Open Targets. They are corrected by hand, with the reason in the table
fixes <- read.delim("analysis/app_data/tables/report_fixes.tsv", comment.char = "#", colClasses = "character")
fixes[, c("reportId", "action")]
report_disease <- report_disease[!report_disease$reportId %in% fixes$reportId[fixes$action == "remove"], ]
report_disease$negative[report_disease$reportId %in% fixes$reportId[fixes$action == "clear lack-of-efficacy flag"]] <- FALSE
report_disease$negative[report_disease$reportId %in% fixes$reportId[fixes$action == "add lack-of-efficacy flag"]]   <- TRUE


# ==== 5. One clinical outcome for each drug-disease pair ====

report_disease$pair <- paste(report_disease$drugId, report_disease$diseaseId)
pairs <- unique(report_disease[, c("pair", "drugId", "diseaseId")])
nrow(pairs)                                             # -> 51996

# Which pairs have at least one report of each kind?
running    <- c("RECRUITING", "ACTIVE_NOT_RECRUITING", "NOT_YET_RECRUITING", "ENROLLING_BY_INVITATION", "SUSPENDED")
terminated <- report_disease$pair[report_disease$status %in% "TERMINATED"]
negative   <- report_disease$pair[report_disease$negative]
ongoing    <- report_disease$pair[report_disease$status %in% running]
approved   <- report_disease$pair[report_disease$stage %in% "APPROVAL"]

# Start with "Undetermined", then overwrite. A later line wins over an earlier one, so "Approved" is the strongest
pairs$result <- "Undetermined"
pairs$result[pairs$pair %in% terminated] <- "Stopped for other reasons"
pairs$result[pairs$pair %in% negative]   <- "Stopped for lack of efficacy"
pairs$result[pairs$pair %in% ongoing]    <- "Ongoing"
pairs$result[pairs$pair %in% approved]   <- "Approved"

# Two pairs are corrected by hand, with the reason in the table
overrides <- read.delim("analysis/app_data/tables/result_overrides.tsv", comment.char = "#", colClasses = "character")
overrides[, c("drugId", "diseaseId", "result")]
pairs$result[match(paste(overrides$drugId, overrides$diseaseId), pairs$pair)] <- overrides$result
table(pairs$result)

# Our example drug: one row per disease
pairs$disease <- diseases$name[match(pairs$diseaseId, diseases$id)]
pairs[pairs$drugId == my_drug, c("disease", "result")]


# ==== 6. Add the targets of each drug ====
# A drug with two targets gets two rows: drug-target-disease

drug_target        <- read_ot("clinical_target", c("drugId", "targetId"))
drug_target$drugId <- to_parent(drug_target$drugId)
drug_target        <- unique(drug_target)
genes              <- read_ot("target", c("id", "approvedSymbol"))
drug_target        <- drug_target[drug_target$targetId %in% genes$id, ]

ranking        <- merge(pairs, drug_target, by = "drugId")   # drugs without a known target drop out here
ranking$drug   <- molecules$name[match(ranking$drugId, molecules$id)]
ranking$target <- genes$approvedSymbol[match(ranking$targetId, genes$id)]
nrow(ranking)                                           # -> 121321

ranking[ranking$drugId == my_drug, c("drug", "target", "disease", "result")]


# ==== 7. Add the scores ====
# All scores go from 0 (human = mouse) to 100 (very different)

# 7a. M2 = how different is the drug binding pocket? One score for each drug + target
m2 <- read.delim(file.path(data_dir, "processed/structural_gap/m2_scores.tsv"), quote = "", na.strings = "")
my_m2 <- m2[m2$drugId == my_drug, ]
my_m2[, c("targetId", "n_used", "n_same", "changes", "change_distances", "grantham_sum", "m2")]

# How M2 is made: add up the chemical distance (Grantham) of every changed amino acid,
# then divide by the largest possible sum (215 for each position)
100 * my_m2$grantham_sum / (215 * my_m2$n_used)         # the same numbers as my_m2$m2

ranking$m2 <- m2$m2[match(paste(ranking$drugId, ranking$targetId), paste(m2$drugId, m2$targetId))]
sum(!is.na(ranking$m2))                                 # -> 70620 rows have an M2 score

# 7b. M1 = the same idea for the whole protein. One score for each target (made by prepare_m1_grantham.R)
m1 <- readRDS("web/data/m1_grantham.rds")
ranking$m1 <- m1$m1[match(ranking$targetId, m1$targetId)]

# A few targets are microRNAs, not proteins. For them M1 = % of different bases (made by prepare_mirna.R)
mirna    <- readRDS("web/data/mirna.rds")
k        <- match(ranking$targetId, mirna$targetId)
is_mirna <- !is.na(mirna$identity[k])
ranking$m1[is_mirna] <- round(100 - mirna$identity[k][is_mirna], 2)

# 7c. Combined score = the position of M2 among all rows (0 = lowest, 100 = highest)
#     M3 and M4 will be added here later. M1 is shown in the app but is not part of the combined score
position <- rank(ranking$m2, na.last = "keep")          # rows without M2 stay empty (NA)
ranking$total <- round(100 * (position - 1) / (sum(!is.na(ranking$m2)) - 1), 2)


# ==== 8. The finished ranking table ====

ranking <- ranking[order(-ranking$total), ]             # most different first
head(ranking[, c("drug", "target", "disease", "result", "m1", "m2", "total")], 10)
ranking[ranking$drugId == my_drug, c("drug", "target", "disease", "result", "m1", "m2", "total")]
table(ranking$result)

# Note: the first screen of the app shows one row per drug-disease (the highest score among the targets) and ranks those rows again,
# so its combined scores are slightly different (LADARIXIN: 98.99 there, 99.69 here). Choose "Drug-target-disease" on the left to see the numbers of this table.


# ==== 9. Is it the same as the data of the app? ====

app  <- readRDS("web/data/rank.rds")$triples
same <- match(paste(app$drugId, app$targetId, app$diseaseId),
              paste(ranking$drugId, ranking$targetId, ranking$diseaseId))   # find the same row in both tables
nrow(app) == nrow(ranking)                              # -> TRUE
anyNA(same)                                             # -> FALSE (every row of the app was found)
all(app$result == ranking$result[same])                 # -> TRUE
all.equal(app$m1,    ranking$m1[same])                  # -> TRUE
all.equal(app$m2,    ranking$m2[same])                  # -> TRUE
all.equal(app$total, ranking$total[same])               # -> TRUE
