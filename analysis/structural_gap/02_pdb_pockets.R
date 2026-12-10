# Step 1 (pocket source a): binding pockets from experimental structures (PDB).
#
# For each drug-target pair, find PDB entries in which the same drug is bound to
# the human target protein, and keep the binding-site residues listed by BioLiP.
#   drug   -> PDB ligand code (CCD)   UniChem src1src3 (ChEMBL ID -> CCD)
#   target -> human UniProt ID        pairs_small_molecule.tsv (00_pairs.R)
#   match  BioLiP rows with the same ligand code and the same UniProt ID
# Only the parent drug ID is used (salt forms were merged into the parent before).
# Pairs with no match get their pocket from AlphaFold + P2Rank in a later step
# (pocket source b).
#
# Inputs
#   data/processed/structural_gap/pairs_small_molecule.tsv  (00_pairs.R)
#   data/raw/biolip/YYYYMMDD/BioLiP.txt.gz                   (01_download.R)
#   data/raw/unichem/YYYYMMDD/src1src3.txt.gz                (01_download.R)
#   The newest dated folder is used. BIOLIP_DATE / UNICHEM_DATE pick another one.
#
# Outputs (data/processed/structural_gap/)
#   pdb_pockets.tsv   one row per pair x PDB binding site: PDB ID, chain,
#                     resolution, binding residues (PDB numbering and numbered
#                     from 1 along receptor_seq), receptor sequence
#   pocket_source.tsv one row per pair: ligand codes, number of PDB sites,
#                     best resolution, pocket_source ("PDB" or empty)
#
# Run from the repository root:
#   mamba run -n species-gap Rscript analysis/structural_gap/02_pdb_pockets.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))
repo <- find_repo_root(here)
out_dir <- file.path(repo, "data", "processed", "structural_gap")

pairs <- read.delim(file.path(out_dir, "pairs_small_molecule.tsv"),
                    colClasses = "character", na.strings = "")

# Drug -> PDB ligand code. The first line of the file is a header
# ("From src:'1'  To src:'3'").
unichem_file <- file.path(raw_folder(repo, "unichem", "UNICHEM_DATE"), "src1src3.txt.gz")
uc <- read.delim(gzfile(unichem_file), header = FALSE, skip = 1,
                 col.names = c("drugId", "ccd"), colClasses = "character")
uc <- uc[uc$drugId %in% pairs$drugId, ]

# BioLiP columns (see readme.txt in the same folder). Unused columns are skipped.
biolip_file <- file.path(raw_folder(repo, "biolip", "BIOLIP_DATE"), "BioLiP.txt.gz")
cols <- c(pdb = "character", chain = "character", resolution = "character",
          site = "character", ccd = "character", ligand_chain = "character",
          ligand_serial = "character", res_pdb = "character", res_renum = "character",
          cat_pdb = "NULL", cat_renum = "NULL", ec = "NULL", go = "NULL",
          aff_manual = "NULL", aff_moad = "NULL", aff_pdbbind = "NULL",
          aff_bindingdb = "NULL", uniprot = "character", pubmed = "NULL",
          ligand_resnum = "NULL", receptor_seq = "character")
message("Reading ", biolip_file)
bl <- read.delim(gzfile(biolip_file), header = FALSE, col.names = names(cols),
                 colClasses = unname(cols), quote = "", comment.char = "",
                 na.strings = character())
n_biolip <- nrow(bl)
bl <- bl[bl$ccd %in% uc$ccd, ]

# A chain can carry more than one UniProt ID (e.g. fusion proteins): one row each.
ids <- strsplit(bl$uniprot, "[,; ]+")
bl <- bl[rep(seq_len(nrow(bl)), lengths(ids)), ]
bl$uniprot <- unlist(ids)

# Pair x ligand code, then the same ligand bound to the same human protein.
pc <- merge(pairs, uc, by = "drugId")
hits <- merge(pc, bl, by.x = c("ccd", "humanUniprot"), by.y = c("ccd", "uniprot"))
hits$resolution <- suppressWarnings(as.numeric(hits$resolution))
hits$resolution[hits$resolution < 0] <- NA   # -1.00 = no resolution (e.g. NMR)
hits <- hits[order(hits$drugId, hits$targetId, hits$resolution, hits$pdb, hits$chain, hits$site), ]
keep <- c("drugId", "drug", "targetId", "target", "humanUniprot", "ccd", "pdb", "chain",
          "resolution", "site", "ligand_chain", "ligand_serial", "res_pdb", "res_renum",
          "receptor_seq")
write.table(hits[, keep], file.path(out_dir, "pdb_pockets.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

# One row per pair.
key <- paste(pairs$drugId, pairs$targetId)
hkey <- paste(hits$drugId, hits$targetId)
src <- pairs[, c("drugId", "drug", "targetId", "target", "humanUniprot")]
src$ccd <- vapply(split(uc$ccd, uc$drugId)[src$drugId], function(x) paste(sort(unique(x)), collapse = ";"), "")
src$ccd[src$ccd == ""] <- NA
src$n_pdb_sites <- as.integer(table(factor(hkey, levels = key)))
src$n_pdb_entries <- vapply(key, function(k) length(unique(hits$pdb[hkey == k])), 0L, USE.NAMES = FALSE)
best <- tapply(hits$resolution, hkey, function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE))
src$best_resolution <- unname(best[key])
src$pocket_source <- ifelse(src$n_pdb_sites > 0, "PDB", NA)
write.table(src, file.path(out_dir, "pocket_source.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, na = "")

drug_in_biolip <- unique(uc$drugId[uc$ccd %in% bl$ccd])
cat("BioLiP binding sites (all):", n_biolip, "\n")
cat("Drug-target pairs:", nrow(src), " drugs:", length(unique(src$drugId)), "\n")
cat("  drug has a PDB ligand code:", sum(!is.na(src$ccd)), "\n")
cat("  drug is bound to any protein in BioLiP:", sum(src$drugId %in% drug_in_biolip), "\n")
cat("  drug is bound to the human target in BioLiP (pocket_source = PDB):", sum(!is.na(src$pocket_source)), "\n")
cat("  left for the predicted pocket (step b):", sum(is.na(src$pocket_source)), "\n")
cat("PDB binding sites kept:", nrow(hits), " PDB entries:", length(unique(hits$pdb)), "\n")
