# 03_shiny_species-gap_v1: download the miRBase mature miRNA sequences (approved 2026-12-02)
#
# Run (in the repository root):
#   mamba run -n species-gap Rscript analysis/app_data/download_mirbase.R
#
# Downloads (skipped if the file already exists; downloaded files are never modified)
#   data/raw/mirbase/20261202/mature.fa : mature miRNA sequences of all species (miRBase, https://www.mirbase.org/download/mature.fa)
#   Size, md5, address and download time are written to manifest.tsv.
# Used by: prepare_mirna.R (M1 of miRNA targets = human-mouse identity of the mature miRNA, and whether the seed region matches)

# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
raw <- file.path(species_data, "raw")
mb_dir <- file.path(raw, "mirbase/20261202")
dir.create(mb_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)

url <- "https://www.mirbase.org/download/mature.fa"
f <- file.path(mb_dir, "mature.fa")
if (file.exists(f) && file.size(f) > 0) message("exists: mature.fa") else {
  message("downloading: mature.fa")
  download.file(url, f, quiet = TRUE, mode = "wb")
}
m <- data.frame(file = "mature.fa", bytes = file.size(f), md5 = unname(tools::md5sum(f)), url = url,
                downloaded_at_utc = format(file.mtime(f), tz = "UTC", usetz = TRUE))
write.table(m, file.path(mb_dir, "manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(m[, 1:3])
