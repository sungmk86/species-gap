# 03_shiny_species-gap_v1: download the extra data needed by the evidence pop-ups (approved 2026-12-01)
#
# Run (in the repository root):
#   mamba run -n species-gap Rscript analysis/app_data/download_extra.R
#
# Downloads (skipped if the file already exists; downloaded files are never modified)
#   data/raw/uniprot/20261201/
#     human_reviewed.fasta.gz, mouse_reviewed.fasta.gz  : UniProt Swiss-Prot protein sequences (human, mouse)
#   data/raw/ensembl/20261201/
#     mouse_genes.tsv         : mouse gene positions (Ensembl BioMart)
#     mouse_gene_uniprot.tsv  : mouse gene -> UniProt
#     human_gene_uniprot.tsv  : human gene -> UniProt
#   Size, md5, address and download time are written to manifest.tsv in each folder.

# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
raw <- file.path(species_data, "raw")
up_dir <- file.path(raw, "uniprot/20261201")
en_dir <- file.path(raw, "ensembl/20261201")
dir.create(up_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(en_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 1200)

get <- function(url, file, check_success = FALSE) {
  if (file.exists(file) && file.size(file) > 0) { message("exists: ", basename(file)); return(invisible()) }
  message("downloading: ", basename(file))
  download.file(url, file, quiet = TRUE, mode = "wb")
  if (check_success) {
    last <- tail(readLines(file, warn = FALSE), 1)
    if (last != "[success]") { unlink(file); stop("incomplete download: ", basename(file)) }
  }
}

# ---- UniProt ----
up <- c(
  human_reviewed.fasta.gz = "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:9606+AND+reviewed:true&format=fasta&compressed=true",
  mouse_reviewed.fasta.gz = "https://rest.uniprot.org/uniprotkb/stream?query=organism_id:10090+AND+reviewed:true&format=fasta&compressed=true"
)
for (f in names(up)) get(up[[f]], file.path(up_dir, f))

# ---- Ensembl BioMart ----
mart <- function(dataset, attrs) {
  q <- paste0('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>',
              '<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" completionStamp="1">',
              '<Dataset name="', dataset, '" interface="default">',
              paste0('<Attribute name="', attrs, '"/>', collapse = ""),
              '</Dataset></Query>')
  paste0("https://www.ensembl.org/biomart/martservice?query=", URLencode(q, reserved = TRUE))
}
en <- list(
  mouse_genes.tsv = mart("mmusculus_gene_ensembl", c("ensembl_gene_id", "external_gene_name", "chromosome_name",
                                                     "start_position", "end_position", "strand", "gene_biotype")),
  mouse_gene_uniprot.tsv = mart("mmusculus_gene_ensembl", c("ensembl_gene_id", "uniprotswissprot")),
  human_gene_uniprot.tsv = mart("hsapiens_gene_ensembl", c("ensembl_gene_id", "uniprotswissprot"))
)
for (f in names(en)) get(en[[f]], file.path(en_dir, f), check_success = TRUE)

# ---- Record ----
manifest <- function(dir, urls) {
  f <- names(urls)
  m <- data.frame(file = f, bytes = file.size(file.path(dir, f)),
                  md5 = unname(tools::md5sum(file.path(dir, f))),
                  url = unlist(urls), downloaded_at_utc = format(file.mtime(file.path(dir, f)), tz = "UTC", usetz = TRUE))
  write.table(m, file.path(dir, "manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  print(m[, 1:3])
}
manifest(up_dir, as.list(up))
manifest(en_dir, en)
writeLines(c("ensembl_release: 116 (rest.ensembl.org/info/data, 2026-12-01)",
             "uniprot_release: 2026_04 (X-UniProt-Release header, 2026-12-01)"), file.path(raw, "ensembl/20261201/release_info.txt"))
