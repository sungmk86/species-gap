# Input list: small-molecule drug-target pairs of the MINDGap app.
#
# M2 (binding pocket) is scored per drug x target. The pairs come from the
# MINDGap app ranking table (drug-target-disease rows built from Open Targets
# 26.09). Until the app pipeline is in this repository, this script reads the
# app data folder:
#   data/rank.rds      $triples: one row per drug x target x disease
#   data/evidence.rds  $prot:    human and mouse UniProt ID and sequence per target
# Set MINDGAP_APP_DATA to that folder if it is not the default below.
#
# Output: data/processed/structural_gap/pairs_small_molecule.tsv
#   drugId, drug, targetId, target, humanUniprot, mouseUniprot
#
# Run from the repository root:
#   mamba run -n species-gap Rscript analysis/structural_gap/00_pairs.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))
repo <- find_repo_root(here)

app_data <- Sys.getenv("MINDGAP_APP_DATA",
                       unset = path.expand("~/work/sungmk/scripts/03_shiny_species-gap_v1/data"))
tri <- readRDS(file.path(app_data, "rank.rds"))$triples
prot <- readRDS(file.path(app_data, "evidence.rds"))$prot

sm <- tri[tri$drugType == "Small molecule", ]
pairs <- unique(sm[, c("drugId", "drug", "targetId", "target")])
k <- match(pairs$targetId, prot$targetId)
pairs$humanUniprot <- prot$humanUniprot[k]
pairs$mouseUniprot <- prot$mouseUniprot[k]
pairs <- pairs[order(pairs$drugId, pairs$targetId), ]

out_dir <- file.path(repo, "data", "processed", "structural_gap")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.table(pairs, file.path(out_dir, "pairs_small_molecule.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

cat("Small-molecule rows (drug x target x disease):", nrow(sm), "\n")
cat("Drug-target pairs:", nrow(pairs), "\n")
cat("Drugs:", length(unique(pairs$drugId)), " Targets:", length(unique(pairs$targetId)), "\n")
cat("Pairs with a human UniProt ID:", sum(!is.na(pairs$humanUniprot)), "\n")
