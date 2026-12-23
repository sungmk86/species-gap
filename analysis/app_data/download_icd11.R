# 03_shiny_species-gap_v1: download the WHO ICD-11 MMS classification (Simple Tabulation)
#
# Run (in the repository root, after getting approval for the download):
#   mamba run -n species-gap Rscript analysis/app_data/download_icd11.R
#
# Downloads (skipped if the file already exists; downloaded files are never modified)
#   data/raw/who_icd11/20261205/SimpleTabulation-ICD-11-MMS-en.zip : ICD-11 MMS release 2026-01 (WHO, about 4.2 MB, CC BY-ND 3.0 IGO)
#   Size, md5, address and download time are written to manifest.tsv.
# Used by: prepare_icd.R (icd11.foundation number in OT disease.dbXRefs -> ICD-11 chapter (ChapterNo))

# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA (for example in ~/.Renviron)
species_data <- Sys.getenv("SPECIES_GAP_DATA", unset = "data")
raw <- file.path(species_data, "raw")
d <- file.path(raw, "who_icd11/20261205")
dir.create(d, recursive = TRUE, showWarnings = FALSE)
options(timeout = 600)
url <- "https://icdcdn.who.int/static/releasefiles/2026-01/SimpleTabulation-ICD-11-MMS-en.zip"
f <- file.path(d, basename(url))
if (file.exists(f) && file.size(f) > 0) message("exists: ", basename(f)) else {
  message("downloading: ", basename(f))
  download.file(url, f, quiet = TRUE, mode = "wb")
}
m <- data.frame(file = basename(f), bytes = file.size(f), md5 = unname(tools::md5sum(f)), url = url,
                downloaded_at_utc = format(file.mtime(f), tz = "UTC", usetz = TRUE))
write.table(m, file.path(d, "manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(m[, 1:3])
