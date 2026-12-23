# 002. For every human gene, find the mouse counterpart (ortholog) and the protein sequence identity (%)
#
# Data: human -> mouse ortholog table from Ensembl BioMart, release 116 (archive site jun2026.archive.ensembl.org)
#   - Downloaded once, on the first run, and saved in data/raw/ensembl/20261130/. Later runs read the saved file.
#   - The download date, the Ensembl release and the query are written to ensembl_download_info.txt in the same folder.
#   - www.ensembl.org always serves the newest release, so the archive site is used to get the same release every time.
#   (The target table of Open Targets 26.09 has no homologues column, so it is downloaded separately)
#
# Simplest version (2026-11-30)
#   - sequence identity = "% of the human protein that is identical to the mouse protein" (Ensembl perc_id_r1)
#     sequence difference = 100 - sequence identity
#   - several mouse counterparts: the one-to-one counterpart (ortholog_one2one) if there is one, otherwise the one with the highest identity
#   - no mouse counterpart: counted separately as "no mouse counterpart"
#
# Output: data/processed/ensembl_orthologs/002_human_mouse_identity.tsv  (one row per human gene)
# Run (in the repository root): mamba run -n species-gap Rscript analysis/app_data/002_mouse_orthologs.R

# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
data_dir <- file.path(species_data, "raw", "ensembl", "20261130")
out_dir <- file.path(species_data, "processed", "ensembl_orthologs")
dir.create(data_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

ensembl_release <- 116
ensembl_site <- "https://jun2026.archive.ensembl.org"   # archive site of release 116

ortho_file <- file.path(data_dir, "ensembl_human_mouse_orthologs.tsv")
info_file <- file.path(data_dir, "ensembl_download_info.txt")

# ---- 1. First run: download from Ensembl BioMart ----
if (!file.exists(ortho_file)) {
  # completionStamp="1": when the download is complete, [success] is added as the last line
  query <- paste0(
    '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>',
    '<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1">',
    '<Dataset name="hsapiens_gene_ensembl" interface="default">',
    '<Attribute name="ensembl_gene_id"/>',
    '<Attribute name="external_gene_name"/>',
    '<Attribute name="mmusculus_homolog_ensembl_gene"/>',
    '<Attribute name="mmusculus_homolog_associated_gene_name"/>',
    '<Attribute name="mmusculus_homolog_orthology_type"/>',
    '<Attribute name="mmusculus_homolog_perc_id_r1"/>',
    '<Attribute name="mmusculus_homolog_perc_id"/>',
    '<Attribute name="mmusculus_homolog_orthology_confidence"/>',
    '</Dataset></Query>'
  )
  url <- paste0(ensembl_site, "/biomart/martservice?query=", URLencode(query, reserved = TRUE))
  message("Downloading from Ensembl BioMart...")
  options(timeout = 600)
  download.file(url, ortho_file, quiet = TRUE)

  last_line <- tail(readLines(ortho_file, warn = FALSE), 1)
  if (last_line != "[success]") {
    file.remove(ortho_file)
    stop("The download is incomplete. Please run this again later.")
  }
  writeLines(c(
    paste("downloaded_at:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("ensembl_release:", ensembl_release),
    paste("query:", query)
  ), info_file)
}
message(paste(readLines(info_file)[1:2], collapse = "\n"))

# ---- 2. Read ----
o <- read.delim(ortho_file, quote = "", comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
message("   Original Ensembl column names: ", paste(names(o), collapse = " / "))
names(o) <- c("humanGeneId", "humanSymbol", "mouseGeneId", "mouseSymbol",
              "orthologyType", "identity", "identityMouseSide", "confidence")
o <- o[o$humanGeneId != "[success]", ]
message("1. Human genes: ", length(unique(o$humanGeneId)),
        " / of these, with a mouse counterpart: ", length(unique(o$humanGeneId[o$mouseGeneId != ""])))

# ---- 3. Pick one mouse counterpart per human gene ----
# Sort one-to-one counterparts first, then by highest identity, and keep the top one
o$isOne2one <- o$orthologyType == "ortholog_one2one"
o <- o[order(o$humanGeneId, !o$isOne2one, -o$identity), ]
n_mouse <- table(o$humanGeneId[o$mouseGeneId != ""])
best <- o[!duplicated(o$humanGeneId), ]
best$nMouseOrthologs <- as.integer(n_mouse[best$humanGeneId])
best$nMouseOrthologs[is.na(best$nMouseOrthologs)] <- 0
best$hasMouseOrtholog <- best$mouseGeneId != ""
best$isOne2one <- NULL

message("2. Type of mouse counterpart (of the ones picked):")
print(table(ifelse(best$orthologyType == "", "(no mouse counterpart)", best$orthologyType)))

# ---- 4. Save ----
out_file <- file.path(out_dir, "002_human_mouse_identity.tsv")
write.table(best, out_file, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
message("wrote ", out_file)
