# Step 2 (pocket source b): predicted pockets for pairs without a PDB pocket.
#
# Runs P2Rank on the AlphaFold model of every human target protein, then gives
# each drug-target pair one pocket:
#   pocket_source = "PDB"        the same drug bound to the human target in PDB
#                                (02_pdb_pockets.R; residues in pdb_pockets.tsv)
#   pocket_source = "predicted"  otherwise, the top-ranked P2Rank pocket
#                                (rank 1 = highest P2Rank score) of the target
#                                without residues of pLDDT < 50 (MIN_PLDDT)
#   pocket_source empty          no AlphaFold model or no predicted pocket, or
#                                every rank-1 pocket residue has pLDDT < 50
# All predicted pockets of every protein are kept in predicted_pockets.tsv, so
# another rule (e.g. a probability cut-off) can be applied later.
#
# P2Rank uses its AlphaFold profile (-c alphafold), made for predicted models.
# Residue numbers of AlphaFold models are UniProt positions.
#
# Inputs
#   data/processed/structural_gap/pocket_source.tsv     (02_pdb_pockets.R)
#   data/processed/structural_gap/alphafold_models/     (04_download_alphafold.R)
#   data/processed/structural_gap/alphafold_models.tsv  (04_download_alphafold.R)
#   P2Rank (03_install_p2rank.R) and the p2rank conda env (Java)
# Settings
#   P2RANK_HOME (default ~/tools), P2RANK_THREADS (default 4)
#   MAMBA_EXE   mamba executable (set by mamba itself; default "mamba")
#
# Outputs (data/processed/structural_gap/)
#   p2rank/                    raw P2Rank output (*_predictions.csv per protein)
#   predicted_pockets.tsv      one row per protein x predicted pocket:
#                              uniprot, rank, score, probability, n_residues,
#                              residues (UniProt positions, space-separated)
#   pockets_by_pair.tsv        one row per drug x target: pocket_source and the
#                              predicted pocket used (rank 1) when there is no PDB pocket
#
# Run from the repository root:
#   mamba run -n species-gap Rscript analysis/structural_gap/05_predicted_pockets.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))
repo <- find_repo_root(here)
out_dir <- file.path(repo, "data", "processed", "structural_gap")

prank <- file.path(path.expand(Sys.getenv("P2RANK_HOME", unset = "~/tools")), "p2rank_2.5.1", "prank")
mamba <- Sys.getenv("MAMBA_EXE", unset = "mamba")
threads <- Sys.getenv("P2RANK_THREADS", unset = "4")

af_dir <- file.path(out_dir, "alphafold_models")
man <- read.delim(file.path(out_dir, "alphafold_models.tsv"), colClasses = "character", na.strings = "")
models <- man[man$status == "ok", ]

# 1. P2Rank on every model that has no prediction yet.
work <- file.path(out_dir, "p2rank")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
pred_file <- function(f) file.path(work, paste0(f, "_predictions.csv"))
todo <- models$file[!file.exists(pred_file(models$file))]
if (length(todo) > 0) {
  if (!file.exists(prank)) stop("P2Rank not found at ", prank, ". Run 03_install_p2rank.R first.")
  ds <- file.path(work, "todo.ds")
  writeLines(file.path(af_dir, todo), ds)
  message("P2Rank on ", length(todo), " models")
  rc <- system2(mamba, c("run", "-n", "p2rank", shQuote(prank), "predict", shQuote(ds),
                         "-c", "alphafold", "-o", shQuote(work), "-threads", threads, "-visualizations", "0"))
  if (rc != 0) stop("P2Rank failed (exit ", rc, ")")
}

# 2. Collect predicted pockets.
read_pred <- function(i) {
  f <- pred_file(models$file[i])
  if (!file.exists(f)) stop("Missing P2Rank prediction: ", f)
  p <- read.csv(f, strip.white = TRUE, colClasses = "character")
  if (!all(c("rank", "score", "probability", "residue_ids") %in% names(p)))
    stop("Incomplete P2Rank prediction header: ", f)
  if (nrow(p) == 0) return(NULL)
  res <- gsub("[A-Za-z]+_", "", p$residue_ids)   # "A_33 A_34" -> "33 34"
  data.frame(uniprot = models$uniprot[i], rank = as.integer(p$rank),
             score = as.numeric(p$score), probability = as.numeric(p$probability),
             n_residues = lengths(strsplit(res, " +")), residues = res)
}
pp <- do.call(rbind, lapply(seq_len(nrow(models)), read_pred))
write.table(pp, file.path(out_dir, "predicted_pockets.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

# 3. One pocket per pair.
# Residues of the rank-1 pocket with AlphaFold confidence pLDDT < MIN_PLDDT (default 50)
# are dropped (decided 2026-12-08). Below 50 AlphaFold usually has no fixed shape
# (disordered tails and loops), and P2Rank sometimes puts such residues in a
# pocket. pLDDT is the B-factor column of the CA atom in the AlphaFold model.
# A pocket with no residue left gives no pocket for the pair.
min_plddt <- as.numeric(Sys.getenv("MIN_PLDDT", unset = "50"))
plddt_of <- function(file) {
  x <- readLines(file.path(af_dir, file))
  ca <- x[startsWith(x, "ATOM") & substr(x, 13, 16) == " CA "]
  setNames(as.numeric(substr(ca, 61, 66)), as.integer(substr(ca, 23, 26)))
}
top <- pp[pp$rank == 1, ]
top$residues_all <- top$residues
top$n_low_plddt <- 0L
for (i in seq_len(nrow(top))) {
  pl <- plddt_of(models$file[match(top$uniprot[i], models$uniprot)])
  r <- strsplit(top$residues[i], " +")[[1]]
  keep <- !is.na(pl[r]) & pl[r] >= min_plddt
  top$n_low_plddt[i] <- sum(!keep)
  top$residues[i] <- if (any(keep)) paste(r[keep], collapse = " ") else NA_character_
}

src <- read.delim(file.path(out_dir, "pocket_source.tsv"), colClasses = "character", na.strings = "")
k <- match(src$humanUniprot, top$uniprot)
use_pred <- is.na(src$pocket_source) & !is.na(k) & !is.na(top$residues[k])
src$pocket_source[use_pred] <- "predicted"
src$predicted_rank <- ifelse(use_pred, 1L, NA)
src$predicted_score <- ifelse(use_pred, top$score[k], NA)
src$predicted_probability <- ifelse(use_pred, top$probability[k], NA)
src$predicted_residues <- ifelse(use_pred, top$residues[k], NA)
src$predicted_residues_all <- ifelse(is.na(src$pocket_source) | use_pred, top$residues_all[k], NA)
src$predicted_n_low_plddt <- ifelse(is.na(src$pocket_source) | use_pred, top$n_low_plddt[k], NA)
# Too little of the pocket left to trust (decided 2026-12-08): half or more of the
# rank-1 pocket dropped for low pLDDT, or fewer than 5 residues left. The pocket
# stays "predicted" but predicted_residues is emptied, so 06 gives M2 = NA
# (status low_plddt) instead of a score from a few residues.
n_all <- lengths(strsplit(src$predicted_residues_all, " +"))
n_kept <- ifelse(is.na(src$predicted_residues), 0L, lengths(strsplit(src$predicted_residues, " +")))
src$predicted_low_confidence <- use_pred & (src$predicted_n_low_plddt / n_all >= 0.5 | n_kept < 5)
src$predicted_residues[src$predicted_low_confidence] <- NA
write.table(src, file.path(out_dir, "pockets_by_pair.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

prot <- unique(src$humanUniprot)
cat("Human target proteins:", length(prot), "\n")
cat("  AlphaFold model:", sum(prot %in% models$uniprot), "\n")
cat("  at least one predicted pocket:", sum(prot %in% pp$uniprot), "\n")
cat("Predicted pockets (all ranks):", nrow(pp), "\n")
cat("Drug-target pairs:", nrow(src), "\n")
print(table(pocket_source = src$pocket_source, useNA = "ifany"))
cat(sprintf("Rank-1 pockets: %d proteins, residues %d, dropped for pLDDT < %g: %d (%.1f%%) in %d proteins; pockets left empty: %d\n",
            nrow(top), sum(lengths(strsplit(top$residues_all, " +"))), min_plddt, sum(top$n_low_plddt),
            100 * sum(top$n_low_plddt) / sum(lengths(strsplit(top$residues_all, " +"))),
            sum(top$n_low_plddt > 0), sum(is.na(top$residues))))
cat("Pairs with too little pocket left (>= half dropped or < 5 residues; M2 = NA):",
    sum(src$predicted_low_confidence), "\n")
