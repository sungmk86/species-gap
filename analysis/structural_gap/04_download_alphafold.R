# Step 2 inputs: AlphaFold models of the human target proteins.
#
# The AlphaFold Protein Structure Database (https://alphafold.ebi.ac.uk,
# CC BY 4.0) gives precomputed predicted structures. Single-model download
# links (alphafold.ebi.ac.uk/files/...) refuse scripted downloads (HTTP 403,
# 2026-12-08), so this script takes the whole human proteome archive from the
# EBI FTP server and unpacks only the target proteins.
#
#   download  data/raw/alphafold/YYYYMMDD/UP000005640_9606_HUMAN_v6.tar (4.8 GB)
#             UP000005640 = UniProt human reference proteome, v6 = model version
#   unpack    data/processed/structural_gap/alphafold_models/AF-<UniProt>-F1-model_v6.pdb
#             one model per human UniProt ID in pairs_small_molecule.tsv
#   list      data/processed/structural_gap/alphafold_models.tsv
#             uniprot, file, status
#               ok              one model (F1) for the whole protein
#               multi_fragment  protein longer than 2,700 amino acids, split
#                               into overlapping fragments (F1, F2, ...): not used
#               not_found       no model in the archive
# Residue numbers in the models are UniProt positions (chain A).
#
# The download uses curl when it is available, so a broken download continues
# where it stopped when the script is run again. The EBI FTP server often drops
# connections; run the script again until manifest.tsv is written.
# Do not edit files under data/raw.
#
# Settings
#   ALPHAFOLD_DATE  reuse an existing dated folder instead of today's
#   ALPHAFOLD_ARIA2  optional aria2c executable for resumable parallel ranges
#
# Run from the repository root:
#   mamba run -n species-gap Rscript analysis/structural_gap/04_download_alphafold.R

file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(file_arg) != 1) stop("Run this file with Rscript.")
here <- dirname(normalizePath(sub("^--file=", "", file_arg)))
source(file.path(here, "helpers.R"))
repo <- find_repo_root(here)
out_dir <- file.path(repo, "data", "processed", "structural_gap")

archive <- "UP000005640_9606_HUMAN_v6.tar"
url <- paste0("https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/", archive)
day <- Sys.getenv("ALPHAFOLD_DATE", unset = format(Sys.time(), "%Y%m%d", tz = "UTC"))
raw_dir <- file.path(repo, "data", "raw", "alphafold", day)
tar_file <- file.path(raw_dir, archive)

# 1. Resume the existing partial archive. Keep range state if interrupted.
if (!file.exists(tar_file)) {
  dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
  part <- paste0(tar_file, ".part")
  aria <- Sys.getenv("ALPHAFOLD_ARIA2", unset = "")
  if (!nzchar(aria) && file.exists(paste0(part, ".aria2"))) {
    aria <- Sys.which("aria2c")
    if (!nzchar(aria)) stop("Set ALPHAFOLD_ARIA2 to resume the existing range download.")
  }
  message("Downloading ", url)
  if (nzchar(aria)) {
    rc <- system2(aria, c("--continue=true", "--always-resume=true", "--auto-file-renaming=false",
                         "--file-allocation=none", "--max-connection-per-server=6", "--split=6",
                         "--connect-timeout=15", "--timeout=45", "--max-tries=10", "--retry-wait=4",
                         "--summary-interval=30", "--show-console-readout=false",
                         "--dir", shQuote(raw_dir), "--out", shQuote(basename(part)), shQuote(url)))
    if (rc != 0 || file.exists(paste0(part, ".aria2")))
      stop("Range download is incomplete. Re-run with ALPHAFOLD_ARIA2 to continue.")
  } else if (nzchar(Sys.which("curl"))) {
    rc <- system2("curl", c("-f", "-L", "-sS", "--retry", "10", "--retry-delay", "30",
                            "--retry-all-errors", "-C", "-", "-o", shQuote(part), url))
    if (rc != 0) stop("Download stopped (curl exit ", rc, "). Run the script again to continue.")
  } else {
    if (file.exists(part)) stop("Install curl or set ALPHAFOLD_ARIA2 to resume the existing partial file.")
    old <- options(timeout = 36000)
    download.file(url, part, mode = "wb")
    options(old)
  }
  source_tar <- part
} else {
  source_tar <- tar_file
}

# 2. Which target proteins have a single model in the archive.
pairs <- read.delim(file.path(out_dir, "pairs_small_molecule.tsv"),
                    colClasses = "character", na.strings = "")
ids <- sort(unique(na.omit(pairs$humanUniprot)))
message("Listing ", archive)
inside <- system2("tar", c("-tf", shQuote(source_tar)), stdout = TRUE)
if (!is.null(attr(inside, "status"))) stop("Invalid or truncated archive; not marking it complete.")
inside <- grep("-model_v6\\.pdb\\.gz$", inside, value = TRUE)
if (!length(inside)) stop("No v6 PDB models found in the archive.")
if (source_tar != tar_file && !file.rename(source_tar, tar_file)) stop("Cannot finalize archive.")
man_file <- file.path(raw_dir, "manifest.tsv")
if (!file.exists(man_file)) {
  message("SHA256 of ", archive)
  write.table(data.frame(file = archive, url = url, size_bytes = file.size(tar_file),
                         sha256 = file_sha256(tar_file),
                         downloaded_at_utc = format(file.mtime(tar_file), tz = "UTC", usetz = TRUE)),
              man_file, sep = "\t", quote = FALSE, row.names = FALSE)
}
acc <- sub("^AF-(.+)-F[0-9]+-model_v6\\.pdb\\.gz$", "\\1", inside)
n_frag <- table(acc)
status <- ifelse(!ids %in% names(n_frag), "not_found",
                 ifelse(as.integer(n_frag[ids]) > 1, "multi_fragment", "ok"))
models <- data.frame(uniprot = ids, file = sprintf("AF-%s-F1-model_v6.pdb", ids), status = status)

# 3. Unpack the single models and decompress them.
model_dir <- file.path(out_dir, "alphafold_models")
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)
need <- models$file[models$status == "ok" & !file.exists(file.path(model_dir, models$file))]
if (length(need) > 0) {
  tmp <- tempfile("alphafold_")
  dir.create(tmp)
  lst <- file.path(tmp, "files.txt")
  writeLines(paste0(need, ".gz"), lst)
  message("Unpacking ", length(need), " models")
  rc <- system2("tar", c("-xf", shQuote(tar_file), "-C", shQuote(tmp), "-T", shQuote(lst)))
  if (rc != 0) stop("tar failed (exit ", rc, ")")
  for (f in need) {
    writeLines(readLines(gzfile(file.path(tmp, paste0(f, ".gz")))), file.path(model_dir, f))
  }
  unlink(tmp, recursive = TRUE)
}
write.table(models, file.path(out_dir, "alphafold_models.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE)

cat("Human target proteins:", length(ids), "\n")
print(table(models$status))
